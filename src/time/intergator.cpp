/**
 * @file intergator.cpp
 * @brief Time integration.
 */
#include "integrator.h"
#include "implicit.h"
#include "core/mesh.h"
#include "microphysics/composition/species.h"
#include "microphysics/eos/eos.h"
#include "utils.h"
#include "limiter.h"
#include "reconstruction.h"
#include "wave_timestep.h"
#include "utils/performance.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace hd_time
{
    void add_scaled_rhs(
        hd_core::MeshBlock& mesh,
        const std::vector<hd_core::Conserved>& rhs,
        double dt
    )
    {
        performance::Scope timer(performance::Section::StateUpdate);
        if (!std::isfinite(dt))
            throw std::invalid_argument("RHS scale must be finite");
        if (rhs.size() != mesh.cells.size())
            throw std::invalid_argument("RHS size must match mesh cells");
        (void)mesh.flat_index(hd_core::Index{}, true);
        if (dt == 0.0)
            return;

        auto next_cells = performance::measure(performance::Section::MeshCopy, [&] { return mesh.cells; });
        for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        {
            const auto index = mesh.coordinates_active(flat);
            bool is_active = true;
            for (int d = 0; d < hd_core::NDIM; ++d)
            {
                if (index[d] < 0 || index[d] >= mesh.nactive[d])
                {
                    is_active = false;
                    break;
                }
            }
            if (!is_active)
                continue;

            next_cells[flat].U += dt * rhs[flat];
            // Reject thermodynamically invalid candidates before committing U.
            // Generic Conserved validation alone permits a finite negative energy.
            hd_microphysics::refresh_thermodynamics(next_cells[flat]);
        }
        mesh.cells.swap(next_cells);
    }

    std::pair<double, std::vector<hd_core::Conserved>> evaluate_RHS(
        const hd_core::MeshBlock& mesh,
        double time,
        hydro::SpatialScheme scheme,
        const hd_source::SourceList& source_list,
        const hydro::RiemannSolver& solver,
        const config::SimulationConfig& cfg,
        double cfl,
        double& hydro_inverse_dt,
        double& source_dt_limit,
        hydro::StarPressureCache* star_pressure_cache,
        std::array<hydro::FaceFlux, hd_core::NDIM>* face_flux_callback
    )
    {
        performance::Scope timer(performance::Section::RHS);
        if (!std::isfinite(cfl) || cfl <= 0.0)
            throw std::invalid_argument("RHS requires a finite positive CFL target");
        std::vector<hd_core::Conserved> rhs;
        hydro::Limiter limiter = hydro::parse_limiter(cfg.limiter);
        hydro::Reconstructor reconstructor = hydro::parse_reconstructor(cfg.reconstructor);
        hydro::compute_hydro_rhs(mesh, scheme, solver, rhs, reconstructor, limiter,
                                cfg.limiter_beta, star_pressure_cache, face_flux_callback);
        // Sum of maxima is a conservative bound on the maximum combined cell
        // rate. Keep the hydro-only record unchanged for existing diagnostics.
        const double inverse_dt = hydro::max_inverse_dt
            + hd_source::add_transport_rhs(mesh, time, cfg, source_list, rhs, face_flux_callback);
        if (!std::isfinite(inverse_dt) || inverse_dt < 0.0)
            throw std::invalid_argument("RHS requires a finite nonnegative CFL rate");
        const double hydro_limit = inverse_dt == 0.0
            ? std::numeric_limits<double>::infinity() : cfl / inverse_dt;
        double source_limit_all = std::numeric_limits<double>::infinity();
        performance::Scope source_timer(performance::Section::Sources);
        std::vector<hd_core::Conserved> contribution(source_list.empty() ? 0 : mesh.cells.size());
        for (const auto& source : source_list)
        {
            if (source.kind == hd_source::SourceKind::Transport) continue; // 已按面守恒处理。
            if (!source.func)
                throw std::invalid_argument("Missing source function");
            double source_limit = std::numeric_limits<double>::infinity();
            std::fill(contribution.begin(), contribution.end(), hd_core::Conserved{});
            source.func(mesh, time, cfg, contribution, source_limit);
            hd_source::complete_internal_source(mesh, source, contribution);
            for (std::size_t i = 0; i < rhs.size(); ++i) rhs[i] += contribution[i];
            if (std::isnan(source_limit) || source_limit <= 0.0)
                throw std::invalid_argument("Source timestep must be positive (infinity allowed)");
            source_limit_all = std::min(source_limit_all, source_limit);
        }
        source_timer.stop();
        if (rhs.size() != mesh.cells.size())
            throw std::logic_error("Source changed RHS storage size");
        hydro_inverse_dt = inverse_dt;
        source_dt_limit = source_limit_all;
        return {std::min(hydro_limit, source_limit_all), std::move(rhs)};
    }
    TimeIntegrator parse_time_integrator(const std::string& name)
    {
        if (utils::iequals(name,"euler"))
            return TimeIntegrator::Euler;
        if (utils::iequals(name,"lts_euler"))
            return TimeIntegrator::LTSEuler;
        if(utils::iequals(name,"rk2"))
            return TimeIntegrator::RK2;
        if (utils::iequals(name,"lts_rk2"))
            return TimeIntegrator::LTSRK2;
        if (utils::iequals(name,"implicit"))
            return TimeIntegrator::Implicit;
        throw std::invalid_argument("Unknown or unavailable time integrator: " + name);
    }

    double advance_one_step(
        hd_core::MeshBlock& mesh,
        double time,
        double dt_limit,
        TimeIntegrator integrator,
        hydro::SpatialScheme spatial_scheme,
        const hydro::RiemannSolver& solver,
        const hd_source::SourceList& source_list,
        const config::SimulationConfig& cfg,
        const hd_user::UserHooks& hooks,
        double cfl,
        double& dt_next,
        hydro::StarPressureCache* star_pressure_cache,
        hd_implicit::Integrator* implicit_workspace,
        bool active_thermodynamics_updated
    )
    {
        performance::Scope timer(performance::Section::Advance);
        double dt;
        switch (integrator)
        {
            case TimeIntegrator::Euler:
                dt =  advance_euler(mesh, time, dt_limit, spatial_scheme, solver, source_list, cfg, hooks,cfl,star_pressure_cache);
                dt_next = std::numeric_limits<double>::infinity(); // Euler 每步重新估计，无跨步建议。
                break;
            case TimeIntegrator::RK2:
                dt = advance_rk2(mesh,time,dt_limit,spatial_scheme,solver,source_list,cfg,hooks,cfl,dt_next,star_pressure_cache);
                break;
            case TimeIntegrator::LTSEuler:
                dt = advance_lts_euler(mesh, time, dt_limit, spatial_scheme, solver,
                                       source_list, cfg, hooks, cfl, star_pressure_cache);
                dt_next = std::numeric_limits<double>::infinity();
                break; // LTS commits only after the synchronized boundary fill.
            case TimeIntegrator::LTSRK2:
                dt = advance_lts_rk2(mesh, time, dt_limit, spatial_scheme, solver,
                                     source_list, cfg, hooks, cfl, star_pressure_cache,
                                     active_thermodynamics_updated);
                dt_next = std::numeric_limits<double>::infinity();
                break;
            case TimeIntegrator::Implicit:
                if (!implicit_workspace)
                    throw std::invalid_argument("Implicit integration requires a solver workspace");
                dt = implicit_workspace->advance(mesh, time, dt_limit, spatial_scheme,
                                                  solver, source_list, cfg, hooks);
                dt_next = implicit_workspace->suggested_dt();
                break; // The converged candidate already has new-time boundaries.
            default:
                throw std::invalid_argument("Invalid time integrator");
        }
        if (integrator == TimeIntegrator::Euler || integrator == TimeIntegrator::RK2)
            boundary::FillBoundary(mesh,time + dt,hooks);
        for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        {
            auto& cell = mesh.cells[flat];

            if constexpr (hd_core::NCOMP > 0)
            {
                // Check only active-cell composition; ghosts still need thermodynamic updates.
                if (mesh.is_active(flat))
                {
                    try
                    {
                        hd_microphysics::validate_cell_composition(cell);
                    }
                    catch (const std::invalid_argument& error)
                    {
                        throw std::invalid_argument("advance_one_step: cell "
                            + std::to_string(flat) + ": " + error.what());
                    }
                }
            }

            // LTS RK2 refreshed each accepted active state, including any final
            // gravity energy correction. Boundary callbacks may leave stale ghosts.
            if (integrator != TimeIntegrator::LTSRK2 || !mesh.is_active(flat))
                hd_microphysics::refresh_thermodynamics(cell);
        }
        return dt;
    }
}
