// Independent spherical energy audit using the production Euler update and its actual fluxes.
#include "config/config.h"
#include "core/mesh.h"
#include "hydro/riemann/factory.h"
#include "time/integrator.h"
#include "user/user_api.h"
#include "microphysics/eos/eos.h"
#include "microphysics/composition/species.h"
#include "physcon/constants.h"
#include "io/output.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>

using namespace hd_core;
static_assert(NDIM == 1);

// Three-point Gauss integration is exact for the constant-density shell polynomial.
long double potential_energy(const MeshBlock& mesh, const config::SimulationConfig& cfg)
{
    long double enclosed = cfg.spherical_central_mass, result = 0;
    for (auto flat : mesh.active_to_storage)
    {
        const auto [left, right] = mesh.cell_face_pos(0, mesh.coordinates(flat));
        const long double half = (right-left)/2;
        const long double factor = 4 * static_cast<long double>(physcon::pi) * mesh.cells[flat].U[RHO];
        for (int node = -1; node <= 1; ++node)
        {
            const long double r = left + half*(1 + node*std::sqrt(0.6L));
            const long double interior = enclosed + (cfg.spherical_self_gravity_enabled
                ? factor*(r-left)*(r*r+r*left+left*left)/3 : 0);
            result -= physcon::G * half*(node == 0 ? 8.0L : 5.0L)/9 * factor*r*interior;
        }
        if (cfg.spherical_self_gravity_enabled)
            enclosed += mesh.cells[flat].U[RHO] * static_cast<long double>(mesh.volume_cell[flat]);
    }
    return result;
}

long double gas_energy(const MeshBlock& mesh)
{
    long double result = 0;
    for (auto flat : mesh.active_to_storage)
        result += mesh.cells[flat].U[ENERGY] * static_cast<long double>(mesh.volume_cell[flat]);
    return result;
}

int main(int argc, char** argv)
{
    try
    {
        if (argc != 2) throw std::invalid_argument("Usage: audit parameters.txt");
        auto cfg = config::ReadParameters(argv[1]);
        if (hd_time::parse_time_integrator(cfg.time_integrator) != hd_time::TimeIntegrator::Euler)
            throw std::invalid_argument("Audit requires global Euler");
        hd_microphysics::eos_type = hd_microphysics::parse_equation_of_state(cfg.equation_of_state);
        hd_microphysics::initialize_species_table(cfg);
        auto hooks = hd_user::make_user_hooks();
        if (hooks.initialize_units) hooks.initialize_units(physcon::units, cfg);
        MeshBlock mesh;
        mesh.build_mesh(cfg);
        hooks.initialize(mesh, cfg);
        if (mesh.geometry != Geometry::Spherical || !cfg.spherical_gravity_enabled
            || cfg.constant_gravity_enabled || cfg.constant_heating_enabled)
            throw std::invalid_argument("Audit requires spherical gravity without other force/heating");
        boundary::FillBoundary(mesh, 0, hooks);
        for (auto& cell : mesh.cells) hd_microphysics::refresh_thermodynamics(cell);
        auto solver = hydro::make_riemann_solver(cfg.riemann_solver, cfg.riemann_tolerance, cfg.riemann_max_iterations);
        auto sources = hd_source::make_sources(cfg, mesh, hooks);
        const long double initial = gas_energy(mesh) + potential_energy(mesh, cfg);
        long double boundary_energy = 0, cumulative_sync = 0, injected_energy = 0;
        std::ofstream history(cfg.output_directory + "/energy_audit.csv");
        history << std::setprecision(21)
                << "step,time,gas_energy,potential_energy,boundary_energy_out,balance_residual,"
                   "raw_step_residual,sync_energy_added,min_internal_from_total,min_pressure,injected_energy\n";
        auto record = [&](std::size_t step, double time, long double raw) {
            double minimum = std::numeric_limits<double>::infinity(), pressure = minimum;
            for (auto flat : mesh.active_to_storage)
            {
                const auto& cell = mesh.cells[flat];
                minimum = std::min(minimum, cell.U[ENERGY]-cell.U.kinetic_energy());
                pressure = std::min(pressure, cell.Get_Primitives()[PRE]);
            }
            const auto gas = gas_energy(mesh), grav = potential_energy(mesh, cfg);
            history << step << ',' << time << ',' << gas << ',' << grav << ',' << boundary_energy
                    << ',' << gas+grav-initial+boundary_energy-injected_energy << ',' << raw << ',' << cumulative_sync
                    << ',' << minimum << ',' << pressure << ',' << injected_energy << '\n';
        };
        double time = 0, next = std::numeric_limits<double>::infinity();
        std::size_t step = 0;
        hydro::StarPressureCache cache;
        io::Output(mesh, cfg, hooks, step, time, 0);
        record(0, 0, 0);
        while (time < cfg.t_end)
        {
            if (step >= cfg.maxsteps) throw std::runtime_error("Maximum steps before t_end");
            std::array<hydro::FaceFlux, NDIM> flux;
            double hydro_limit, source_limit;
            auto diagnostic_cache = cache;
            auto [dt_rhs, rhs] = hd_time::evaluate_RHS(mesh, time, hydro::SpatialScheme::Godunov,
                sources, *solver, cfg, cfg.cfl, hydro_limit, source_limit, &diagnostic_cache, &flux);
            const double remaining = cfg.t_end-time, dt = std::min(dt_rhs, remaining);
            // Integrate the actual Euler stage heating, including case hooks.
            long double heating_step = 0;
            for (const auto& source : sources)
            {
                if (source.kind != hd_source::SourceKind::Thermal) continue;
                std::vector<Conserved> rates(mesh.cells.size());
                double limit = std::numeric_limits<double>::infinity();
                source.func(mesh, time, cfg, rates, limit);
                for (auto flat : mesh.active_to_storage)
                    heating_step += static_cast<long double>(dt) * rates[flat][ENERGY] * mesh.volume_cell[flat];
            }
            auto raw = mesh;
            for (auto flat : mesh.active_to_storage) raw.cells[flat].U += dt*rhs[flat];
            std::array<FaceField<double>, NDIM> mass;
            mass[0].allocate(flux[0].shape);
            for (std::size_t f = 0; f < flux[0].faces.size(); ++f)
            {
                const auto index = Index_add_offset(flux[0].coordinates(f), mesh.nghost);
                mass[0].faces[f] = dt * mesh.face_area[0].at(index) * flux[0].faces[f][RHO];
            }
            hd_source::apply_stage_sources(sources, mesh, raw, {&mesh}, {time}, {1.0}, mass, dt, cfg);
            long double enclosed = cfg.spherical_central_mass, outer_shell_potential = 0;
            if (cfg.spherical_self_gravity_enabled)
                for (auto flat : mesh.active_to_storage)
                {
                    const long double rho = 0.5L*(mesh.cells[flat].U[RHO]+raw.cells[flat].U[RHO]);
                    enclosed += rho*mesh.volume_cell[flat];
                    const auto [l,r] = mesh.cell_face_pos(0, mesh.coordinates(flat));
                    outer_shell_potential -= 2*physcon::pi*physcon::G*rho*(r-l)*(r+l);
                }
            const auto inner = mesh.face[0][mesh.nghost[0]];
            const auto outer = mesh.face[0][mesh.nghost[0]+mesh.nactive[0]];
            const long double phi_outer = -physcon::G*enclosed/outer;
            const long double phi_inner = outer_shell_potential
                - (cfg.spherical_central_mass == 0 ? 0 : physcon::G*cfg.spherical_central_mass/inner);
            const long double outward = dt*4*physcon::pi*(outer*outer*flux[0].faces.back()[ENERGY]
                - inner*inner*flux[0].faces.front()[ENERGY])
                + phi_outer*mass[0].faces.back() - phi_inner*mass[0].faces.front();
            const long double raw_residual = gas_energy(raw)+potential_energy(raw,cfg)
                - gas_energy(mesh)-potential_energy(mesh,cfg)+outward-heating_step;
            const double accepted_dt = hd_time::advance_one_step(mesh, time, remaining,
                hd_time::TimeIntegrator::Euler, hydro::SpatialScheme::Godunov,
                *solver, sources, cfg, hooks, cfg.cfl, next, &cache);
            if (accepted_dt != dt) throw std::runtime_error("Diagnostic and production timestep differ");
            cumulative_sync += gas_energy(mesh)-gas_energy(raw);
            boundary_energy += outward;
            injected_energy += heating_step;
            time = dt == remaining ? cfg.t_end : time+dt;
            ++step;
            record(step, time, raw_residual);
            io::Output(mesh, cfg, hooks, step, time, dt);
        }
        std::cout << std::setprecision(18) << "AUDIT_FINISHED steps=" << step << " time=" << time
                  << " unit_energy=" << physcon::units.unit_energy
                  << " residual=" << gas_energy(mesh)+potential_energy(mesh,cfg)-initial+boundary_energy-injected_energy
                  << " sync_energy_added=" << cumulative_sync << '\n';
    }
    catch (const std::exception& error)
    {
        std::cerr << "AUDIT_FAILED: " << error.what() << '\n';
        return 1;
    }
}
