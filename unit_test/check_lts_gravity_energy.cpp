// CCSN_Simple: independent shell potential energy plus actual accepted boundary
// flux integrals, recorded by read-only hooks in a copied LTS RK2 implementation.
#include "config/config.h"
#include "core/mesh.h"
#include "hydro/riemann/factory.h"
#include "time/integrator.h"
#include "user/user_api.h"
#include "microphysics/eos/eos.h"
#include "microphysics/composition/species.h"
#include "physcon/constants.h"
#include "io/output.h"
#include "lts_gravity_audit_hooks.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
using namespace hd_core;
static_assert(NDIM == 1);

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

long double sum(const MeshBlock& mesh, int component)
{
    long double result = 0;
    for (auto flat : mesh.active_to_storage)
        result += mesh.cells[flat].U[component] * static_cast<long double>(mesh.volume_cell[flat]);
    return result;
}

long double synchronization(const MeshBlock& mesh)
{
    long double result = 0;
    for (auto flat : mesh.active_to_storage)
        result += mesh.cells[flat].dual_energy_correction * static_cast<long double>(mesh.volume_cell[flat]);
    return result;
}

int main(int argc, char** argv)
{
    try
    {
        if (argc != 2) throw std::invalid_argument("Usage: lts_audit parameters.txt");
        auto cfg = config::ReadParameters(argv[1]);
        const auto method = hd_time::parse_time_integrator(cfg.time_integrator);
        if (method != hd_time::TimeIntegrator::LTSRK2)
            throw std::invalid_argument("Audit requires LTS RK2");
        hd_microphysics::eos_type = hd_microphysics::parse_equation_of_state(cfg.equation_of_state);
        hd_microphysics::initialize_species_table(cfg);
        auto hooks = hd_user::make_user_hooks();
        if (hooks.initialize_units) hooks.initialize_units(physcon::units, cfg);
        MeshBlock mesh;
        mesh.build_mesh(cfg);
        hooks.initialize(mesh, cfg);
        if (mesh.geometry != Geometry::Spherical || !cfg.spherical_gravity_enabled
            || cfg.constant_gravity_enabled || cfg.constant_heating_enabled)
            throw std::invalid_argument("Audit requires spherical gravity only");
        boundary::FillBoundary(mesh, 0, hooks);
        for (auto& cell : mesh.cells) hd_microphysics::refresh_thermodynamics(cell);
        auto solver = hydro::make_riemann_solver(cfg.riemann_solver, cfg.riemann_tolerance, cfg.riemann_max_iterations);
        auto sources = hd_source::make_sources(cfg, mesh, hooks);
        for (const auto& source : sources)
            if (source.kind == hd_source::SourceKind::Thermal || source.kind == hd_source::SourceKind::Transport)
                throw std::invalid_argument("Audit excludes continuous heating and extra transport");
        const auto initial_mesh = mesh;
        const long double initial_energy = sum(mesh, ENERGY) + potential_energy(mesh, cfg);
        const long double initial_mass = sum(mesh, RHO), initial_sync = synchronization(mesh);
        long double energy_out = 0, mass_out = 0;
        double time = 0, next = std::numeric_limits<double>::infinity();
        std::size_t step = 0;
        hydro::StarPressureCache cache;
        io::Output(mesh, cfg, hooks, step, time, 0);
        std::ofstream history(cfg.output_directory + "/energy_audit.csv");
        history << std::setprecision(21)
                << "step,time,gas_energy,potential_energy,boundary_energy_out,balance_residual,"
                   "sync_energy_added,mass_residual,min_density,min_pressure,shock_radius,level0_faces,level1_faces,level2_faces\n";
        auto record = [&] {
            double minrho = std::numeric_limits<double>::infinity(), minp = minrho, shock = 0;
            for (auto flat : mesh.active_to_storage)
            {
                const auto W = mesh.cells[flat].Get_Primitives();
                minrho = std::min(minrho, W[RHO]); minp = std::min(minp, W[PRE]);
                if (W[PRE] > 10 * initial_mesh.cells[flat].Get_Primitives()[PRE]
                    && W[VEL(0)] * physcon::units.unit_velocity > 1e7)
                    shock = mesh.cell_face_pos(0, mesh.coordinates(flat)).second;
            }
            const auto gas = sum(mesh, ENERGY), potential = potential_energy(mesh, cfg);
            history << step << ',' << time << ',' << gas << ',' << potential << ',' << energy_out
                    << ',' << gas+potential-initial_energy+energy_out
                    << ',' << synchronization(mesh)-initial_sync
                    << ',' << sum(mesh, RHO)-initial_mass+mass_out
                    << ',' << minrho << ',' << minp << ',' << shock;
            for (int d = 0; d < 3; ++d) history << ',' << lts_audit::face_integrals[d];
            history << '\n';
        };
        record();
        while (time < cfg.t_end)
        {
            if (step >= cfg.maxsteps) throw std::runtime_error("Maximum steps before t_end");
            const auto before = mesh;
            const double remaining = cfg.t_end-time;
            const double dt = hd_time::advance_one_step(mesh, time, remaining, method,
                hydro::SpatialScheme::Godunov, *solver, sources, cfg, hooks, cfg.cfl, next, &cache);
            if (!(dt > 0) || dt > remaining) throw std::runtime_error("Invalid accepted timestep");
            long double enclosed = cfg.spherical_central_mass, exterior = 0;
            if (cfg.spherical_self_gravity_enabled)
                for (auto flat : mesh.active_to_storage)
                {
                    const long double rho = 0.5L * (before.cells[flat].U[RHO]+mesh.cells[flat].U[RHO]);
                    enclosed += rho * mesh.volume_cell[flat];
                    const auto [l,r] = mesh.cell_face_pos(0, mesh.coordinates(flat));
                    exterior -= 2*physcon::pi*physcon::G*rho*(r-l)*(r+l);
                }
            const double inner = mesh.face[0][mesh.nghost[0]];
            const double outer = mesh.face[0][mesh.nghost[0]+mesh.nactive[0]];
            const long double phi_outer = -physcon::G*enclosed/outer;
            const long double phi_inner = exterior - (cfg.spherical_central_mass == 0 ? 0
                : physcon::G*cfg.spherical_central_mass/inner);
            energy_out += lts_audit::gas_out + phi_outer*lts_audit::mass_right - phi_inner*lts_audit::mass_left;
            mass_out += lts_audit::mass_right-lts_audit::mass_left;
            time = dt == remaining ? cfg.t_end : time+dt;
            ++step;
            record();
            io::Output(mesh, cfg, hooks, step, time, dt);
        }
        std::cout << "AUDIT_FINISHED steps=" << step << " time=" << time << '\n';
    }
    catch (const std::exception& error)
    {
        std::cerr << "AUDIT_FAILED: " << error.what() << '\n';
        return 1;
    }
}
