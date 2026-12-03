/**
 * @file euler.cpp
 * @brief Time integration.
 */
#include "integrator.h"
#include "core/mesh.h"
#include "microphysics/eos/eos.h"
#include "microphysics/composition/species.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace hd_time
{
    double advance_euler(
        hd_core::MeshBlock& mesh,
        double time,
        double dt_limit,
        hydro::SpatialScheme spatial_scheme,
        const hydro::RiemannSolver& solver,
        const hd_source::SourceList& source_list,
        const config::SimulationConfig& cfg,
        const hd_user::UserHooks& /*hooks*/,
        double cfl,
        hydro::StarPressureCache* star_pressure_cache
    )
    {
        if (!std::isfinite(time) || !std::isfinite(dt_limit) || dt_limit <= 0.0)
            throw std::invalid_argument("Euler requires finite time and a finite positive dt_limit");

        if (!std::isfinite(cfl) || cfl <= 0.0 || cfl > 0.5)
            throw std::invalid_argument("Euler requires 0 < CFL <= 0.5");
        double hydro_inverse_dt;
        double source_dt_limit;
        // Keep caller history unchanged if the RHS or state validation fails.
        hydro::StarPressureCache trial_pressure;
        std::array<hydro::FaceFlux, hd_core::NDIM> face_flux;
        bool has_stage_source = false;
        if (star_pressure_cache) trial_pressure = *star_pressure_cache;
        for(const auto& source:source_list)
        {
            if(source.stage_update)
            {
                has_stage_source = true;
                break;
            }
        }
        auto [dt_rhs, rhs] = evaluate_RHS(
            mesh,
            time,
            spatial_scheme,
            source_list,
            solver,
            cfg,
            cfl,
            hydro_inverse_dt,
            source_dt_limit,
            star_pressure_cache ? &trial_pressure : nullptr,
            has_stage_source? &face_flux : nullptr
        );

        const double dt = std::min(dt_limit,dt_rhs);
        if (!std::isfinite(dt) || dt <= 0.0 ||
            !std::isfinite(time + dt) || time + dt <= time)
            throw std::runtime_error("Euler time step cannot advance time");
        if(has_stage_source)
        {
            std::array<hd_core::FaceField<double>, hd_core::NDIM> transferred_mass;

            for (int d = 0; d < hd_core::NDIM; ++d)
            {
                const auto& field = face_flux[d];
                auto& mass = transferred_mass[d];
                mass.allocate(field.shape);

                for (std::size_t f = 0; f < field.faces.size(); ++f)
                {
                    const auto local = field.coordinates(f);    
                    const auto storage = hd_core::Index_add_offset(local, mesh.nghost);
                    const double area = mesh.face_area[d].at(storage);

                    mass.faces[f] = dt * area * field.faces[f][hd_core::RHO];
                }
            }

            auto candidate = mesh;
            for (const auto flat : candidate.active_to_storage)
                candidate.cells[flat].U += dt * rhs[flat];

            hd_source::apply_stage_sources(
                source_list, mesh, candidate,
                {&mesh}, {time}, {1.0},
                transferred_mass, dt, cfg
            );

            candidate.synchronize_dual_energy();
            for (const auto flat : candidate.active_to_storage)
                hd_microphysics::refresh_thermodynamics(candidate.cells[flat]);

            mesh.cells.swap(candidate.cells);
        }
        else
        {
            add_scaled_rhs(mesh, rhs, dt);
            mesh.synchronize_dual_energy();
        }
        if (star_pressure_cache) star_pressure_cache->swap(trial_pressure);
        return dt;
    }
}
