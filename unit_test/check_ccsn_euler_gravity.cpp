// CCSN Euler audit. Link with the CCSN user_problem.cpp and the NDIM=1 framework.
// No floors, repairs, or changes to production integration are applied.
#include "config/config.h"
#include "core/mesh.h"
#include "hydro/riemann/factory.h"
#include "time/integrator.h"
#include "user/user_api.h"
#include "microphysics/eos/eos.h"
#include "microphysics/eos/nuclear.h"
#include "physcon/constants.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace hd_core;

long double total_energy(const MeshBlock& mesh)
{
    long double enclosed = 0, energy = 0;
    for (const auto flat : mesh.active_to_storage)
    {
        const auto [l, r] = mesh.cell_face_pos(0, mesh.coordinates(flat));
        const long double half = (r-l)/2;
        const long double density = mesh.cells[flat].U[RHO];
        const long double factor = 4 * std::acos(-1.0L) * density;
        energy += static_cast<long double>(mesh.cells[flat].U[ENERGY]) * mesh.volume_cell[flat];
        for (int node = -1; node <= 1; ++node)
        {
            const long double x = l + half*(1 + node*std::sqrt(0.6L));
            const long double interior = enclosed + factor*(x-l)*(x*x+x*l+l*l)/3;
            energy -= physcon::G * half*(node == 0 ? 8.0L : 5.0L)/9 * factor*x*interior;
        }
        enclosed += density * mesh.volume_cell[flat];
    }
    return energy;
}

double thermal(const Cell& cell)
{
    double pc, uc;
    hd_microphysics::nuclear_cold_state(cell.U[RHO], cell.gamma, pc, uc);
    return cell.U[ENERGY] - cell.U.kinetic_energy() - uc;
}

int main(int argc, char** argv)
{
    if (argc != 3) { std::cerr << "Usage: audit parameters.txt audit_directory\n"; return 2; }
    auto cfg = config::ReadParameters(argv[1]);
    cfg.output_directory = argv[2];
    hd_microphysics::eos_type = hd_microphysics::parse_equation_of_state(cfg.equation_of_state);
    auto hooks = hd_user::make_user_hooks();
    MeshBlock mesh;
    mesh.build_mesh(cfg);
    hooks.initialize(mesh, cfg);
    boundary::FillBoundary(mesh, 0, hooks);
    for (auto& cell : mesh.cells) hd_microphysics::refresh_thermodynamics(cell);
    auto solver = hydro::make_riemann_solver(cfg.riemann_solver, cfg.riemann_tolerance, cfg.riemann_max_iterations);
    auto sources = hd_source::make_sources(cfg, mesh, hooks);
    const auto initial_energy = total_energy(mesh);
    long double boundary_energy = 0;
    std::ofstream history(cfg.output_directory + "/energy.csv");
    history << std::setprecision(18)
            << "step,time,total_energy,boundary_energy_out,balance_residual\n"
            << "0,0," << initial_energy << ",0,0\n";
    double time = 0;
    std::cout << std::setprecision(17);
    for (int step = 0; time < cfg.t_end && step < cfg.maxsteps; ++step)
    {
        std::array<hydro::FaceFlux, NDIM> flux;
        double hydro_limit, source_limit;
        auto [dt_rhs, rhs] = hd_time::evaluate_RHS(mesh, time, hydro::SpatialScheme::Godunov,
            sources, *solver, cfg, cfg.cfl, hydro_limit, source_limit, nullptr, &flux);
        const double dt = std::min(dt_rhs, cfg.t_end-time);
        auto candidate = mesh;
        for (auto flat : mesh.active_to_storage) candidate.cells[flat].U += dt*rhs[flat];
        const auto ordinary = candidate;
        std::array<FaceField<double>, NDIM> mass;
        mass[0].allocate(flux[0].shape);
        for (std::size_t f = 0; f < flux[0].faces.size(); ++f)
        {
            const auto index = Index_add_offset(flux[0].coordinates(f), mesh.nghost);
            mass[0].faces[f] = dt * mesh.face_area[0].at(index) * flux[0].faces[f][RHO];
        }
        hd_source::apply_stage_sources(sources, mesh, candidate, {&mesh}, {time}, {1.0}, mass, dt, cfg);
        long double mean_mass = 0;
        for (auto flat : mesh.active_to_storage)
            mean_mass += 0.5L*(mesh.cells[flat].U[RHO] + candidate.cells[flat].U[RHO])*mesh.volume_cell[flat];
        const double radius = mesh.face[0][mesh.nghost[0]+mesh.nactive[0]];
        const long double boundary_step = dt*4*physcon::pi*radius*radius*flux[0].faces.back()[ENERGY]
            - physcon::G*mean_mass/radius*mass[0].faces.back();
        const auto raw_residual = total_energy(candidate)-total_energy(mesh)+boundary_step;
        try
        {
            // Advance using the real production implementation, not the reconstruction above.
            const double actual_dt = hd_time::advance_euler(mesh, time, dt, hydro::SpatialScheme::Godunov,
                *solver, sources, cfg, hooks, cfg.cfl);
            time += actual_dt;
            boundary_energy += boundary_step;
            boundary::FillBoundary(mesh, time, hooks);
            history << step+1 << ',' << time << ',' << total_energy(mesh) << ',' << boundary_energy
                    << ',' << total_energy(mesh)-initial_energy+boundary_energy << '\n';
        }
        catch (const std::exception& error)
        {
            std::ofstream cells(cfg.output_directory + "/failed_cells.csv");
            cells << std::setprecision(18)
                  << "cell,radius,rho0,rho_candidate,thermal_initial,thermal_ordinary,thermal_corrected,gravity_correction,mass_left,mass_right\n";
            int negative = 0;
            for (std::size_t i=0; i<mesh.active_count; ++i)
            {
                const auto flat=mesh.active_to_storage[i];
                if (thermal(candidate.cells[flat]) < 0) ++negative;
                cells << i << ',' << mesh.cell_volume_center(0, static_cast<int>(i)+mesh.nghost[0])
                      << ',' << mesh.cells[flat].U[RHO] << ',' << candidate.cells[flat].U[RHO]
                      << ',' << thermal(mesh.cells[flat]) << ',' << thermal(ordinary.cells[flat])
                      << ',' << thermal(candidate.cells[flat])
                      << ',' << candidate.cells[flat].U[ENERGY]-ordinary.cells[flat].U[ENERGY]
                      << ',' << mass[0].faces[i] << ',' << mass[0].faces[i+1] << '\n';
            }
            std::cout << "FAILED attempted_step=" << step+1 << " time=" << time << " dt=" << dt
                      << " negative_cells=" << negative << " raw_balance_residual=" << raw_residual
                      << " raw_relative_residual=" << raw_residual/std::abs(initial_energy)
                      << " accepted_relative_residual=" << (total_energy(mesh)-initial_energy+boundary_energy)/std::abs(initial_energy)
                      << " error=" << error.what() << '\n';
            return 1;
        }
    }
    std::cout << "FINISHED time=" << time << " relative_balance="
              << (total_energy(mesh)-initial_energy+boundary_energy)/std::abs(initial_energy) << '\n';
}
