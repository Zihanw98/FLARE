// Bounded timing window from a CSV snapshot, using the original MESA mesh.
// CSV is not a restart format: momentum is recovered from rho*v, composition
// from rho*X, and thermodynamic caches are refreshed identically in both builds.
#include "config/config.h"
#include "config/read_mesa_profile.h"
#include "core/mesh.h"
#include "hydro/riemann/factory.h"
#include "io/output.h"
#include "microphysics/composition/species.h"
#include "microphysics/eos/eos.h"
#include "source/source.h"
#include "time/integrator.h"
#include "user/user_api.h"
#include "utils/performance.h"
#include "../tests/CCSN_MESA_day13/thin_shell_merge.h"
#include <filesystem>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <unordered_map>

int main(int argc, char** argv)
{
    try
    {
        bool detail = false, main_loop = false, merge_shells = false;
        if (argc < 3)
            throw std::invalid_argument("Usage: benchmark_lts_snapshot parameters.txt snapshot.csv [--performance-detail] [--main-loop] [--merge-shells]");
        for (int i = 3; i < argc; ++i)
        {
            const std::string option = argv[i];
            if (option == "--performance-detail") detail = true;
            else if (option == "--main-loop") main_loop = true;
            else if (option == "--merge-shells") merge_shells = true;
            else throw std::invalid_argument("Unknown benchmark option: " + option);
        }
        auto cfg = config::ReadParameters(argv[1]);
        hd_microphysics::eos_type = hd_microphysics::parse_equation_of_state(cfg.equation_of_state);
        hd_microphysics::saha_enabled = cfg.saha_enabled;
        hd_microphysics::initialize_species_table(cfg);
        const auto hooks = hd_user::make_user_hooks();
        if (hooks.initialize_units) hooks.initialize_units(physcon::units, cfg);
        auto profile = config::read_mesa_profile(cfg.init_mesa_profile_name,
            cfg.mesa_radius_inner, cfg.mesa_radius_outer, "linear", 100, 100);
        auto mesh = config::build_mesh_from_mesa_profile(profile, cfg, true);
        std::ifstream input(argv[2]);
        if (!input) throw std::runtime_error("Cannot open snapshot");
        std::string line;
        double time = -1;
        std::unordered_map<std::string, std::size_t> column;
        while (std::getline(input, line))
        {
            if (line.rfind("# time=", 0) == 0) time = std::stod(line.substr(7));
            if (line.empty() || line[0] == '#') continue;
            std::istringstream names(line);
            std::string name;
            while (std::getline(names, name, ',')) column.emplace(name, column.size());
            break;
        }
        std::size_t flat = 0;
        while (std::getline(input, line))
        {
            if (line.empty()) continue;
            std::vector<double> values;
            std::istringstream row(line);
            std::string value;
            while (std::getline(row, value, ','))
            {
                // stod can throw on finite subnormal ion fractions written by
                // the simulation. strtod retains them; still reject bad/inf input.
                char* end = nullptr;
                const double number = std::strtod(value.c_str(), &end);
                if (end == value.c_str() || *end != '\0' || !std::isfinite(number))
                    throw std::runtime_error("Invalid numeric snapshot field");
                values.push_back(number);
            }
            const auto get = [&](const std::string& name) { return values.at(column.at(name)); };
            auto& cell = mesh.cells.at(flat);
            const double x = mesh.cell_center(0, mesh.coordinates(flat)[0]);
            if (std::abs(x-get("x")) > 1e-13*std::max(1.0, std::abs(x)))
                throw std::runtime_error("Snapshot mesh mismatch");
            cell.U = {};
            cell.gamma = get("gamma");
            cell.U[hd_core::RHO] = get("rho");
            const char* velocity[] = {"vx", "vy", "vz"};
            for (int d = 0; d < hd_core::NDIM; ++d)
                cell.U[hd_core::MOMDEN(d)] = get("rho")*get(velocity[d]);
            cell.U[hd_core::ENERGY] = get("total_energy");
            cell.U[hd_core::INTERNAL_ENERGY] = get("internal_energy");
            for (int k = 0; k < hd_core::NCOMP; ++k)
                cell.U[hd_core::COMP(k)] = get("rho")*get("comp_"+std::to_string(k));
            for (int k = 0; k < hd_core::NUSER; ++k)
                cell.U[hd_core::CONUSR(k)] = get("rho")*get("user_"+std::to_string(k));
            cell.temperature = get("temperature");
            cell.dual_energy_correction = get("dual_energy_correction");
            hd_microphysics::refresh_thermodynamics(cell);
            ++flat;
        }
        if (flat != mesh.cells.size() || time < 0 || time >= cfg.t_end)
            throw std::runtime_error("Incomplete snapshot or invalid timing interval");
        if (merge_shells)
        {
            std::filesystem::create_directories(cfg.output_directory);
            ccsn::merge_thin_shells(mesh,
                (std::filesystem::path(cfg.output_directory)/"shell_merge.json").string());
            boundary::FillBoundary(mesh,time,hooks);
        }
        auto solver = hydro::make_riemann_solver(cfg.riemann_solver, cfg.riemann_tolerance, cfg.riemann_max_iterations);
        auto sources = hd_source::make_sources(cfg, mesh, hooks);
        hydro::StarPressureCache hints;
        performance::configure(detail ? performance::Mode::Detail : performance::Mode::Summary);
        std::size_t steps = 0;
        double dt = 0;
        double dt_next = std::numeric_limits<double>::infinity();
        {
            performance::Scope timer(performance::Section::Run);
            while (time < cfg.t_end)
            {
                if (steps >= static_cast<std::size_t>(cfg.maxsteps)) throw std::runtime_error("Too many steps");
                if (main_loop)
                {
                    // This macro lets the same driver link against a pre-reuse
                    // source snapshot for paired end-to-end measurements.
                    dt = hd_time::advance_one_step(mesh, time, cfg.t_end-time,
                        hd_time::TimeIntegrator::LTSRK2, hydro::SpatialScheme::Godunov,
                        *solver, sources, cfg, hooks, cfg.cfl, dt_next, &hints
#ifndef FLARE_BENCH_LEGACY_THERMO
                        , nullptr, !hooks.useroutput
#endif
                    );
                }
                else
                {
                    performance::Scope advance(performance::Section::Advance);
                    dt = hd_time::advance_lts_rk2(mesh, time, cfg.t_end-time,
                        hydro::SpatialScheme::Godunov, *solver, sources, cfg, hooks, cfg.cfl, &hints);
                }
                time += dt;
                ++steps;
                performance::count(performance::Counter::Steps);
                if (main_loop)
                    io::Output(mesh, cfg, hooks, steps, time, dt
#ifndef FLARE_BENCH_LEGACY_THERMO
                        , true
#endif
                    );
            }
        }
        std::filesystem::create_directories(cfg.output_directory);
        std::ofstream perf(std::filesystem::path(cfg.output_directory).parent_path()/"performance.json");
        performance::write_json(perf, true);
        performance::configure(performance::Mode::Off);
        if (!main_loop)
        {
            cfg.output_step_every = 1;
            io::Output(mesh, cfg, hooks, steps, time, dt);
        }
        std::cout << "Snapshot timing window completed in " << steps << " steps\n";
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
