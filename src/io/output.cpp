/**
 * @file output.cpp
 * @brief Simulation diagnostics and output.
 */
#include "output.h"
#include "config/config.h"
#include "core/mesh.h"
#include "user/user_api.h"
#include "physcon/unit.h"
#include "microphysics/composition/species.h"
#include "microphysics/eos/eos.h"
#include "utils/performance.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace io
{
    void Output(
        hd_core::MeshBlock& mesh,
        const config::SimulationConfig& cfg,
        const hd_user::UserHooks& hooks,
        std::size_t step,
        double time,
        double dt,
        bool thermodynamics_updated
    )
    {
        performance::Scope timer(performance::Section::Output);
        if (cfg.output_step_every == 0)
            throw std::invalid_argument("output_step_every must be positive");
        if (!std::isfinite(time) || !std::isfinite(dt) || time < 0.0 || dt < 0.0)
            throw std::invalid_argument("Output requires finite nonnegative time and dt");
        if (mesh.cells.empty())
            throw std::invalid_argument("Cannot output an unallocated mesh");
        mesh.validate_geometry();

        const bool write_snapshot = step <= 1 || step % cfg.output_step_every == 0
                                 || time >= cfg.t_end || step >= cfg.maxsteps;
        performance::Scope output_kind_timer(write_snapshot ? performance::Section::SnapshotOutput
                                                            : performance::Section::DiagnosticOutput);
        std::filesystem::path filename;
        std::ofstream csv;
        if (write_snapshot)
        {
            if (cfg.output_directory.empty())
                throw std::invalid_argument("Output directory must not be empty");
            std::filesystem::create_directories(cfg.output_directory);
            std::ostringstream name;
            name << cfg.output_suffix << '_'
                 << std::setfill('0') << std::setw(8) << step << ".csv";
            filename = std::filesystem::path(cfg.output_directory) / name.str();
            csv.open(filename);
            if (!csv)
                throw std::runtime_error("Cannot open output file: " + filename.string());
            csv.imbue(std::locale::classic());
            csv << std::setprecision(std::numeric_limits<double>::max_digits10);
            // Snapshot metadata belongs to the whole file. Python readers can
            // skip comment lines, e.g. pandas.read_csv(comment="#").
            // Base units are physical values in g, cm, s and K; table stays in code units.
            csv << "# step=" << step << '\n'
                << "# time=" << time << '\n'
                << "# dt=" << dt << '\n'
                << "# unit_mass=" << physcon::units.unit_mass << '\n'
                << "# unit_length=" << physcon::units.unit_length << '\n'
                << "# unit_time=" << physcon::units.unit_time << '\n'
                << "# unit_temperature=" << physcon::units.unit_temperature << '\n';
            // Keep comp_k columns backward compatible, but identify their physical
            // species and mass-number convention for independent post-processing.
            const auto& species = hd_microphysics::species_table.species_active;
            if (species.size() == static_cast<std::size_t>(hd_core::NCOMP))
                for (int k = 0; k < hd_core::NCOMP; ++k)
                    csv << "# comp_" << k << "_name=" << species[k].name << '\n'
                        << "# comp_" << k << "_A=" << species[k].A << '\n'
                        << "# comp_" << k << "_charge=" << species[k].charge << '\n';
            csv << "x,y,z,gamma,rho,vx,vy,vz,p";
            for (int k = 0; k < hd_core::NCOMP; ++k)
                csv << ",comp_" << k;
            for (int k = 0; k < hd_core::NUSER; ++k)
                csv << ",user_" << k;
            csv << ",is_ghost,internal_energy,total_energy,dual_energy_correction"
                << ",mean_molecular_weight,temperature\n";
        }

        double rho_min = std::numeric_limits<double>::infinity();
        double rho_max = 0.0;
        double p_min = std::numeric_limits<double>::infinity();
        double p_max = 0.0;
        long double mass = 0.0L;
        long double energy = 0.0L, internal = 0.0L, correction = 0.0L;
        std::size_t active_cells = 0;
        for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        {
            const auto index = mesh.coordinates(flat);
            bool is_ghost = false;
            for (int d = 0; d < hd_core::NDIM; ++d)
                if (index[d] < mesh.nghost[d]
                    || index[d] >= mesh.nghost[d] + mesh.nactive[d])
                    is_ghost = true;

            if (is_ghost && !write_snapshot)
                continue;
            const auto& cell = mesh.cells[flat];
            const auto volume = mesh.volume_cell[flat];
            // Recover all reported thermodynamic quantities from the same U.
            // Output must not refresh or otherwise modify the simulation cell.
            auto state = cell;
            if(!thermodynamics_updated)
            {
                hd_microphysics::refresh_thermodynamics(state);
            }
            const auto W = state.Get_Primitives_From_Updated_State();
            if (!is_ghost)
            {
                ++active_cells;
                rho_min = std::min(rho_min, W[hd_core::RHO]);
                rho_max = std::max(rho_max, W[hd_core::RHO]);
                p_min = std::min(p_min, W[hd_core::PRE]);
                p_max = std::max(p_max, W[hd_core::PRE]);
                mass += cell.U[hd_core::RHO] * volume;
                energy += cell.U[hd_core::ENERGY] * volume;
                internal += cell.U[hd_core::INTERNAL_ENERGY] * volume;
                correction += cell.dual_energy_correction * volume;
            }
            if (write_snapshot)
            {
                std::array<double, 3> position{};
                std::array<double, 3> velocity{};
                for (int d = 0; d < hd_core::NDIM; ++d)
                {
                    position[d] = mesh.cell_center(d, index);
                    velocity[d] = W[hd_core::VEL(d)];
                }
                csv << position[0] << ',' << position[1] << ',' << position[2]
                    << ',' << cell.gamma << ',' << W[hd_core::RHO]
                    << ',' << velocity[0] << ',' << velocity[1] << ',' << velocity[2]
                    << ',' << W[hd_core::PRE];
                for (int k = 0; k < hd_core::NCOMP; ++k)
                    csv << ',' << W[hd_core::COMP(k)];
                for (int k = 0; k < hd_core::NUSER; ++k)
                    csv << ',' << W[hd_core::CONUSR(k)];
                csv << ',' << (is_ghost ? 1 : 0) << ',' << cell.U[hd_core::INTERNAL_ENERGY]
                    << ',' << cell.U[hd_core::ENERGY] << ',' << cell.dual_energy_correction
                    // T and mu are undefined in vacuum; zero is an output sentinel.
                    << ',' << (W[hd_core::RHO] > 0.0 ? state.mean_molecular_weight : 0.0)
                    << ',' << (W[hd_core::RHO] > 0.0 ? state.temperature : 0.0) << '\n';
            }
        }
        if (write_snapshot)
        {
            csv.close();
            if (!csv)
                throw std::runtime_error("Failed to write output file: " + filename.string());
        }

        // 使用独立的流设置精度，避免修改调用者的 cout 格式。
        std::ostringstream message;
        message.imbue(std::locale::classic());
        message << std::setprecision(10)
                << "step = " << step << ", time = " << time << ", dt = " << dt
                << ", active_cells = " << active_cells
                << ", rho = [" << rho_min << ", " << rho_max << ']'
                << ", p = [" << p_min << ", " << p_max << ']'
                << ", mass = " << mass << ", energy = " << energy
                << ", internal_energy = " << internal << ", dual_energy_correction = " << correction;
        if (write_snapshot)
            message << ", csv = " << filename.string();
        std::cout << message.str() << '\n';

        if (write_snapshot && hooks.useroutput)
            hooks.useroutput(mesh, cfg);
        if (write_snapshot) performance::count(performance::Counter::Snapshots);
    }
}
