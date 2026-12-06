#include "test_support.h"
#include "config/config.h"
#include "core/cell.h"
#include "microphysics/composition/species.h"
#include "microphysics/ioniziation/saha.h"
#include "physcon/constants.h"
#include "physcon/unit.h"
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>

namespace
{
using namespace hd_core;
using namespace hd_microphysics;

std::string activation()
{
    if (NCOMP == 2) return "h1 0 1\n";
    if (NCOMP == 3) return "h1 -1 1\n";
    if (NCOMP == 6) return "h1 -1 1\nhe4 0 2\n";
    return "h1 -1 1\nhe3 0 2\nhe4 0 2\n";
}

Cell initial(double rho, double temperature, int mode = 0, bool pure_h = false, bool pure_he = false)
{
    Cell cell;
    cell.U[RHO] = rho;
    cell.U[ENERGY] = 123.0;
    cell.U[INTERNAL_ENERGY] = 45.0;
    cell.U[MOMDEN(0)] = 0.125 * rho;
    cell.temperature = temperature;
    for (const auto& group : build_isotope_groups(species_table))
    {
        double mass_fraction = 1.0;
        if (NCOMP >= 6)
        {
            if (pure_h) mass_fraction = group.Z == 1 ? 1.0 : 0.0;
            else if (pure_he) mass_fraction = group.A == 4 ? 1.0 : 0.0;
            else mass_fraction = group.Z == 1 ? 0.7 :
                (NCOMP == 6 ? 0.3 : (group.A == 3 ? 0.1 : 0.2));
        }
        int k = group.indices.front();
        if (mode == 0)
            for (const int index : group.indices)
                if (species_table.species_active[index].charge == 0) k = index;
        if (mode == 1) k = group.indices.back();
        cell.U[COMP(k)] = rho * mass_fraction;
    }
    return cell;
}

void check_solution(const Cell& before, const Cell& after)
{
    CHECK(after.temperature == before.temperature && after.gamma == before.gamma);
    CHECK(after.dual_energy_correction == before.dual_energy_correction);
    for (int k = 0; k < NVAR; ++k)
    {
        bool composition = false;
        for (int i = 0; i < NCOMP; ++i) if (k == COMP(i)) composition = true;
        if (!composition) CHECK(after.U[k] == before.U[k]);
    }
    CHECK(std::isfinite(after.Y_e_free) && after.Y_e_free > 0.0);
    CHECK(std::isfinite(after.n_e_free) && after.n_e_free > 0.0);
    CHECK(std::isfinite(after.mean_molecular_weight) && after.mean_molecular_weight > 0.0);
    CHECK(after.n_e_free == after.n_baryon * after.Y_e_free);
    CHECK(after.mean_molecular_weight == 1.0 / (after.Y_Ion + after.Y_e_free));

    long double positive = 0, negative = 0;
    for (const auto& group : build_isotope_groups(species_table))
    {
        long double old_mass = 0, new_mass = 0;
        for (const int k : group.indices)
        {
            CHECK(std::isfinite(after.U[COMP(k)]) && after.U[COMP(k)] >= 0.0);
            old_mass += before.U[COMP(k)];
            new_mass += after.U[COMP(k)];
            const auto& sp = species_table.species_active[k];
            const long double charge = (long double)after.U[COMP(k)] / after.U[RHO] / sp.A * sp.charge;
            if (charge > 0) positive += charge;
            else negative -= charge;
        }
        CHECK(std::abs(new_mass - old_mass) <= 5e-14L * before.U[RHO]);

        // Check the adjacent Saha ratios independently using the stored densities.
        for (std::size_t j = 1; j < group.indices.size(); ++j)
        {
            const int lo = group.indices[j - 1], hi = group.indices[j];
            const double nlo = after.U[COMP(lo)], nhi = after.U[COMP(hi)];
            if (nlo <= 100 * std::numeric_limits<double>::min() ||
                nhi <= 100 * std::numeric_limits<double>::min()) continue;
            const auto& lower = species_table.species_active[lo];
            const auto& upper = species_table.species_active[hi];
            const long double kt = (long double)physcon::k_B * after.temperature;
            const long double log_s = std::log(2.L) + 1.5L * std::log(
                2.L * physcon::pi * physcon::m_e * kt / ((long double)physcon::h * physcon::h))
                + std::log((long double)upper.ground_weight / lower.ground_weight)
                - ((long double)upper.energy_eV - lower.energy_eV) * physcon::eV / kt;
            const long double error = std::log((long double)nhi) - std::log((long double)nlo)
                - log_s + std::log((long double)after.n_e_free);
            CHECK(std::abs(error) < 2e-10L);
        }
    }
    // At low T only the TOTAL charge balance is representable in mass fractions.
    // Accuracy of the tiny free-electron abundance is checked by the Decimal oracle.
    CHECK(std::abs(positive - negative - after.Y_e_free)
        <= 2e-8L * (positive + negative + after.Y_e_free));
}

void check_failure_unchanged(Cell cell)
{
    const auto before = cell;
    bool threw = false;
    try { solve_saha(cell); }
    catch (const std::exception&) { threw = true; }
    CHECK(threw);
    CHECK(std::memcmp(cell.U.data.data(), before.U.data.data(), sizeof(cell.U.data)) == 0);
    CHECK(cell.Y_e_free == before.Y_e_free && cell.n_e_free == before.n_e_free);
    CHECK(cell.mean_molecular_weight == before.mean_molecular_weight);
    CHECK(cell.temperature == before.temperature ||
          (std::isnan(cell.temperature) && std::isnan(before.temperature)));
}
}

int main(int argc, char** argv)
{
    return run_test("Saha temperature/density grid, conservation, units and failures", [&]
    {
        CHECK(argc == 2);
        CHECK(NCOMP == 2 || NCOMP == 3 || NCOMP == 6 || NCOMP == 9);
        const auto directory = std::filesystem::absolute(argv[1]);
        std::filesystem::create_directories(directory);
        config::SimulationConfig cfg;
        cfg.composition_activate_file = (directory / "active.txt").string();
        std::ofstream(cfg.composition_activate_file) << activation();
        initialize_species_table(cfg);

        std::ofstream metadata(directory / "species.csv");
        metadata << std::setprecision(17) << "A,Z,charge,energy_eV,ground_weight\n";
        for (const auto& sp : species_table.species_active)
            metadata << sp.A << ',' << sp.Z << ',' << sp.charge << ',' << sp.energy_eV << ',' << sp.ground_weight << '\n';
        std::ofstream constants(directory / "constants.csv");
        constants << std::setprecision(17) << "m_u,m_e,k_B,h,eV,pi\n"
            << physcon::m_u << ',' << physcon::m_e << ',' << physcon::k_B << ','
            << physcon::h << ',' << physcon::eV << ',' << physcon::pi << '\n';
        std::ofstream output(directory / "states.csv");
        output << std::setprecision(17) << "rho,T,Y_e";
        for (int k = 0; k < NCOMP; ++k) output << ",initial_rho_" << k;
        for (int k = 0; k < NCOMP; ++k) output << ",rho_" << k;
        output << '\n';

        int count = 0;
        auto run_case = [&](double rho, double temperature, bool pure_h = false, bool pure_he = false)
        {
            const auto before = initial(rho, temperature, 0, pure_h, pure_he);
            auto cell = before;
            solve_saha(cell);
            check_solution(before, cell);
            output << rho << ',' << temperature << ',' << cell.Y_e_free;
            for (int k = 0; k < NCOMP; ++k) output << ',' << before.U[COMP(k)];
            for (int k = 0; k < NCOMP; ++k) output << ',' << cell.U[COMP(k)];
            output << '\n';
            for (int mode : {1, 2})
            {
                const auto alternative = initial(rho, temperature, mode, pure_h, pure_he);
                auto result = alternative;
                solve_saha(result);
                check_solution(alternative, result);
                CHECK(std::abs(std::log(result.Y_e_free / cell.Y_e_free)) < 1e-8);
            }
            auto repeated = cell;
            solve_saha(repeated);
            check_solution(cell, repeated);
            if (std::abs(std::log(repeated.Y_e_free / cell.Y_e_free)) >= 1e-8)
                std::cerr << std::setprecision(17) << "Repeated Saha: rho=" << rho
                    << " T=" << temperature << " Ye=" << cell.Y_e_free
                    << " repeated=" << repeated.Y_e_free << '\n';
            CHECK(std::abs(std::log(repeated.Y_e_free / cell.Y_e_free)) < 1e-8);
            ++count;
        };
        for (double rho : {1e-20, 1e-14, 1e-10, 1e-6, 1e-4, 1.0, 1e2})
        for (double temperature : {130., 150., 300., 500., 1000., 2000., 3000., 5000.,
                                   1e4, 3e4, 1e5, 1e6, 1e7, 1e8})
            run_case(rho, temperature);
        if (NCOMP >= 6)
        {
            for (double temperature : {300., 1000., 1e4, 1e8})
            {
                run_case(1e-10, temperature, true, false);
                run_case(1e-10, temperature, false, true);
            }
        }

        // Repeated equilibrium refreshes must not accumulate isotope mass drift.
        for (double temperature : {300., 1e4, 1e6, 1e8})
        {
            auto cell = initial(1e-10, temperature);
            const auto before = cell;
            const auto groups = build_isotope_groups(species_table);
            for (int repeat = 0; repeat < 1000; ++repeat)
            {
                solve_saha(cell);
                for (const auto& group : groups)
                {
                    long double old_mass = 0.0, new_mass = 0.0;
                    for (int k : group.indices)
                    {
                        old_mass += before.U[COMP(k)];
                        new_mass += cell.U[COMP(k)];
                    }
                    CHECK(std::abs(new_mass-old_mass) <=
                        32 * std::numeric_limits<double>::epsilon() * old_mass);
                }
            }
            check_solution(before, cell);
        }

        // Solve the same physical cell with nontrivial M,L,t,T code units.
        for (double temperature : {130., 500., 1e4, 1e8})
        {
            auto cgs = initial(1e-10, temperature);
            solve_saha(cgs);
            physcon::units.init_unitsystem_MLT(1e30, 1e10, 1e4, 1e3);
            auto scaled = initial(1e-10 / physcon::units.unit_density,
                                  temperature / physcon::units.unit_temperature);
            solve_saha(scaled);
            CHECK(std::abs(std::log(scaled.Y_e_free / cgs.Y_e_free)) < 1e-8);
            CHECK(std::abs(std::log((scaled.n_e_free / std::pow(physcon::units.unit_length, 3)) / cgs.n_e_free)) < 1e-8);
            physcon::units.init_unitsystem_MLT(1.0, 1.0, 1.0, 1.0);
        }

        for (double invalid : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN()})
        {
            auto cell = initial(1e-10, 1e4);
            cell.temperature = invalid;
            check_failure_unchanged(cell);
            cell = initial(1e-10, 1e4);
            cell.U[RHO] = invalid;
            check_failure_unchanged(cell);
        }
        auto invalid = initial(1e-10, 1e4);
        invalid.U[COMP(0)] = -invalid.U[RHO];
        check_failure_unchanged(invalid);
        check_failure_unchanged(initial(1e-10, 10.0)); // Root below positive double range.

        // H-/HI can only be neutral without a positive ion source.
        if (NCOMP == 2)
        {
            std::ofstream(cfg.composition_activate_file) << "h1 -1 0\n";
            initialize_species_table(cfg);
            auto cell = initial(1e-10, 1000., 2);
            solve_saha(cell);
            CHECK(cell.Y_e_free == 0.0 && cell.n_e_free == 0.0);
            CHECK(cell.U[COMP(0)] == 0.0 && cell.U[COMP(1)] == cell.U[RHO]);
            CHECK(cell.U[ENERGY] == 123.0 && cell.U[INTERNAL_ENERGY] == 45.0);
        }
        std::cout << "NCOMP=" << NCOMP << ": " << count
            << " grid cases; alternate ion fractions, repeat solves, units and failure rollback checked\n";
    });
}
