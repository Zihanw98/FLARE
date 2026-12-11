#include "test_support.h"
#include "config/config.h"
#include "core/cell.h"
#include "core/mesh.h"
#include "hydro/flux.h"
#include "hydro/riemann/exact.h"
#include "hydro/riemann/hll.h"
#include "microphysics/composition/species.h"
#include "microphysics/eos/eos.h"
#include "microphysics/ioniziation/saha.h"
#include "physcon/constants.h"
#include "physcon/unit.h"
#include "time/integrator.h"
#include "user/user_api.h"
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>

namespace
{
using namespace hd_core;
using namespace hd_microphysics;

void isotope_group_cache(const config::SimulationConfig& original,
                         const std::filesystem::path& directory)
{
    const auto same_groups = [](const auto& actual, const auto& expected) {
        CHECK(actual.size() == expected.size());
        for (std::size_t a = 0; a < expected.size(); ++a)
        {
            CHECK(actual[a].Z == expected[a].Z);
            CHECK(actual[a].A == expected[a].A);
            CHECK(actual[a].indices == expected[a].indices);
        }
    };
    const auto check_cache = [&] {
        const auto expected = build_isotope_groups(species_table);
        const auto& cached = active_isotope_groups();
        same_groups(cached, expected);
        const auto* storage = cached.data();
        CHECK(active_isotope_groups().data() == storage);
    };
    check_cache();

    auto cfg = original;
    cfg.composition_activate_file = (directory / "cache_active.txt").string();
    // Each selection has the same NCOMP: a size-only cache key would miss it.
    std::vector<std::string> selections;
    if constexpr (NCOMP == 2)
        selections = {"h1 -1 0\n", "he3 0 1\n", "he4 0 1\n"};
    else if constexpr (NCOMP == 3)
        selections = {"he3 0 2\n", "he4 0 2\n", "he3 0 1\nhe4 0 0\n"};
    else if constexpr (NCOMP == 6)
        selections = {"he3 0 2\nhe4 0 2\n", "he4 0 2\nhe3 0 2\n",
                      "h1 0 1\nhe3 0 1\nhe4 0 1\n"};
    for (const auto& selection : selections)
    {
        std::ofstream(cfg.composition_activate_file) << selection;
        initialize_species_table(cfg);
        check_cache();
    }

    // Invalid replacement tables must throw on every call and preserve the cache.
    const auto& previous_cache = active_isotope_groups();
    const auto previous = previous_cache;
    {
        std::ofstream out(cfg.composition_activate_file);
        for (int k = 0; k < NCOMP; ++k) out << "h1 0 0\n";
    }
    initialize_species_table(cfg);
    for (int attempt = 0; attempt < 2; ++attempt)
    {
        expect_throw<std::runtime_error>([] { active_isotope_groups(); });
        same_groups(previous_cache, previous);
    }

    // Restore the last valid table, then the original H/He fixture for EoS tests.
    std::ofstream(cfg.composition_activate_file) << selections.back();
    initialize_species_table(cfg);
    same_groups(active_isotope_groups(), previous);
    initialize_species_table(original);
    check_cache();
}

void relative(double a, double b, double tolerance)
{
    CHECK(std::isfinite(a) && std::isfinite(b));
    if (std::abs(a-b) > tolerance * std::max(std::abs(a), std::abs(b)))
        std::cerr << std::setprecision(17) << "relative mismatch: " << a << " vs " << b
                  << ", tolerance=" << tolerance << '\n';
    CHECK(std::abs(a-b) <= tolerance * std::max(std::abs(a), std::abs(b)));
}

Cell initial(double rho, double temperature, double gamma, bool ionized = false)
{
    Cell cell;
    cell.U[RHO] = rho;
    cell.U[MOMDEN(0)] = rho * 2e5 / physcon::units.unit_velocity;
    cell.temperature = temperature;
    cell.gamma = gamma;
    cell.dual_energy_correction = 7.0;
    for (const auto& group : build_isotope_groups(species_table))
    {
        int k = group.indices.back();
        if (!ionized)
            for (const int index : group.indices)
                if (species_table.species_active[index].charge == 0) k = index;
        const double fraction = NCOMP == 6 ? (group.Z == 1 ? 0.7 : 0.3) : 1.0;
        cell.U[COMP(k)] = rho * fraction;
    }
    return cell;
}

double ionization(const Cell& cell)
{
    double u = 0.0;
    for (int k = 0; k < NCOMP; ++k)
    {
        const auto& sp = species_table.species_active[k];
        u += cell.U[COMP(k)] / (sp.A * physcon::m_u) * sp.energy_eV * physcon::eV;
    }
    return u;
}

void invariants(const Cell& before, const Cell& after)
{
    CHECK(after.U[RHO] == before.U[RHO]);
    CHECK(after.gamma == before.gamma);
    CHECK(after.dual_energy_correction == before.dual_energy_correction);
    for (int d = 0; d < NDIM; ++d) CHECK(after.U[MOMDEN(d)] == before.U[MOMDEN(d)]);
    for (int k = 0; k < NUSER; ++k) CHECK(after.U[CONUSR(k)] == before.U[CONUSR(k)]);
    for (const auto& group : build_isotope_groups(species_table))
    {
        double a = 0, b = 0;
        for (const int k : group.indices)
        {
            CHECK(after.U[COMP(k)] >= 0.0);
            a += before.U[COMP(k)]; b += after.U[COMP(k)];
        }
        relative(a, b, 5e-14);
    }
    CHECK(after.temperature > 0.0 && std::isfinite(after.temperature));
    CHECK(after.mean_molecular_weight > 0.0 && std::isfinite(after.mean_molecular_weight));
    CHECK(after.Y_e_free > 0.0 && after.n_e_free > 0.0);
    CHECK(after.n_e_free == after.n_baryon * after.Y_e_free);
    CHECK(after.mean_molecular_weight == 1.0 / (after.Y_Ion + after.Y_e_free));
    auto equilibrium = after;
    solve_saha(equilibrium);
    CHECK(std::abs(std::log(equilibrium.Y_e_free / after.Y_e_free)) < 3e-8);
}

void roundtrip(double rho, double temperature, double gamma, Equation_of_State model)
{
    const auto base = initial(rho, temperature, gamma);
    auto reference = base;
    solve_saha(reference);
    // Number-density form checks that the independently solved electrons enter P/u.
    const double pg = (reference.n_Ion + reference.n_e_free) * physcon::k_B * temperature;
    const double rad = model == Equation_of_State::Ionized_Radiative
        ? physcon::a_Rad * std::pow(temperature, 4) : 0.0;
    const double expected_pressure = pg + rad / 3.0;
    const double expected_energy = pg / (gamma-1.0) + ionization(reference) + rad;

    auto from_t = base;
    double pressure = -1.0;
    evaluate_eos(from_t, EoSInput::RhoT, model, pressure);
    invariants(base, from_t);
    CHECK(from_t.temperature == temperature);
    relative(pressure, expected_pressure, 3e-14);
    relative(from_t.U[INTERNAL_ENERGY], expected_energy, 3e-14);
    CHECK(from_t.U[ENERGY] == from_t.U[INTERNAL_ENERGY] + from_t.U.kinetic_energy());

    // Initialize from pressure with deliberately unrelated T, mu and charge fractions.
    auto from_p = initial(rho, 1.0, gamma, true);
    from_p.mean_molecular_weight = std::numeric_limits<double>::quiet_NaN();
    const auto p_input = from_p;
    const double target_pressure = pressure;
    evaluate_eos(from_p, EoSInput::RhoP, model, pressure);
    invariants(p_input, from_p);
    CHECK(pressure == target_pressure);
    relative(from_p.Get_Pressure_From_Updated_State(model), target_pressure, 1.1e-6);
    relative(from_p.temperature, temperature, 3e-6);

    // Re-equilibrating an initially ionized mixture must not subtract its OLD u_ion.
    auto from_e = initial(rho, 1.0, gamma, true);
    from_e.U[ENERGY] = from_t.U[ENERGY];
    from_e.U[INTERNAL_ENERGY] = from_t.U[INTERNAL_ENERGY];
    from_e.mean_molecular_weight = std::numeric_limits<double>::quiet_NaN();
    const auto e_input = from_e;
    evaluate_eos(from_e, EoSInput::RhoE, model, pressure);
    invariants(e_input, from_e);
    CHECK(from_e.U[ENERGY] == e_input.U[ENERGY]);
    CHECK(from_e.U[INTERNAL_ENERGY] == e_input.U[INTERNAL_ENERGY]);
    relative(from_e.temperature, temperature, 3e-6);
    auto check_energy = from_e;
    double check_pressure = 0.0;
    evaluate_eos(check_energy, EoSInput::RhoT, model, check_pressure);
    relative(check_energy.U[INTERNAL_ENERGY], e_input.U.internal_energy(), 1.1e-6);
    const double final_rad = model == Equation_of_State::Ionized_Radiative
        ? physcon::a_Rad * std::pow(from_e.temperature, 4) : 0.0;
    CHECK(e_input.U.internal_energy() - ionization(from_e) - final_rad >= 0.0);
    relative(pressure, from_e.Get_Pressure_From_Updated_State(model), 3e-14);
}

void switches_and_dual_energy()
{
    for (auto model : {Equation_of_State::Ionized, Equation_of_State::Ionized_Radiative})
    {
        auto frozen = initial(1e-10, 1e4, 5.0/3.0, true);
        double p = 0.0;
        evaluate_eos(frozen, EoSInput::RhoT, model, p, false);
        for (auto input : {EoSInput::RhoT, EoSInput::RhoP, EoSInput::RhoE})
        {
            auto a = frozen, b = frozen;
            double pa = p, pb = p;
            saha_enabled = false;
            evaluate_eos(a, input, model, pa);
            saha_enabled = true;
            evaluate_eos(b, input, model, pb, false);
            CHECK(a.U.data == b.U.data && pa == pb);
            CHECK(a.temperature == b.temperature && a.mean_molecular_weight == b.mean_molecular_weight);
            CHECK(a.Y_e_free == b.Y_e_free);
        }
        auto cell = initial(1e-10, 300.0, 5.0/3.0);
        evaluate_eos(cell, EoSInput::RhoT, model, p);
        const double u = cell.U[INTERNAL_ENERGY];
        cell.U[MOMDEN(0)] = std::sqrt(2.0 * cell.U[RHO] * u * 1e8);
        cell.U[ENERGY] = cell.U.kinetic_energy() + 2.0*u;
        CHECK(!cell.U.total_energy_reliable());
        const auto before = cell;
        refresh_thermodynamics(cell, model);
        invariants(before, cell);
        CHECK(cell.U[ENERGY] == before.U[ENERGY] && cell.U[INTERNAL_ENERGY] == u);
        relative(cell.temperature, 300.0, 3e-6);
    }
    // The global switch must not enable Saha for the other gas models.
    for (auto model : {Equation_of_State::IdealGas_Default, Equation_of_State::IdealGas_Mixed})
    {
        auto a = initial(1e-10, 1.0, 1.4, true), b = a;
        double pa = 0.0, pb = 0.0;
        evaluate_eos(a, EoSInput::RhoT, model, pa);
        evaluate_eos(b, EoSInput::RhoT, model, pb, false);
        CHECK(a.U.data == b.U.data && pa == pb);
    }
}

void failures()
{
    for (auto input : {EoSInput::RhoT, EoSInput::RhoP, EoSInput::RhoE})
    {
        auto cell = initial(1e-10, 1.0, 5.0/3.0);
        const double p = cell.U[RHO] * physcon::R_g;
        cell.U[INTERNAL_ENERGY] = p / (cell.gamma-1.0);
        cell.U[ENERGY] = cell.U[INTERNAL_ENERGY] + cell.U.kinetic_energy();
        const auto before = cell;
        double pressure = p;
        bool threw = false;
        try { evaluate_eos(cell, input, Equation_of_State::Ionized, pressure); }
        catch (const std::runtime_error&) { threw = true; }
        CHECK(threw);
        CHECK(cell.U.data == before.U.data && pressure == p);
        CHECK(cell.temperature == before.temperature);
        CHECK(cell.mean_molecular_weight == before.mean_molecular_weight);
        CHECK(cell.Y_e_free == before.Y_e_free && cell.n_e_free == before.n_e_free);
        CHECK(cell.n_baryon == before.n_baryon && cell.Y_Ion == before.Y_Ion);
    }
}

void conversion_and_flux_switches()
{
    for (auto model : {Equation_of_State::Ionized, Equation_of_State::Ionized_Radiative})
    {
        eos_type = model;
        saha_enabled = true;
        auto frozen = initial(1e-10, 5e3, 5.0/3.0, true);
        double p = 0.0;
        evaluate_eos(frozen, EoSInput::RhoT, model, p, false);
        const auto w = frozen.Get_Primitives_From_Updated_State(model);
        Cell context;
        context.gamma = frozen.gamma;
        const auto before = context;
        const auto frozen_u = context.to_Conserved(w, model, false);
        const auto equilibrium_u = context.to_Conserved(w, model);
        CHECK(context.U.data == before.U.data && context.temperature == before.temperature);
        context.Set_Conserved_From_Primitives(w, model, false);
        CHECK(context.U.data == frozen_u.data);
        for (int k = 0; k < NCOMP; ++k) CHECK(context.U[COMP(k)] == frozen.U[COMP(k)]);
        context.Set_Conserved_From_Primitives(w, model);
        // Different cached T/Ye guesses can follow different bisection paths.
        // Thermodynamic results agree to EoS accuracy; mechanical inputs stay exact.
        for (int k = 0; k < NVAR; ++k)
            CHECK(std::abs(context.U[k] - equilibrium_u[k]) <=
                1e-6 * std::max(std::abs(equilibrium_u[k]), frozen.U[RHO] * 1e-12));
        CHECK(context.U[RHO] == equilibrium_u[RHO]);
        for (int d = 0; d < NDIM; ++d)
            CHECK(context.U[MOMDEN(d)] == equilibrium_u[MOMDEN(d)]);
        for (int k = 0; k < NUSER; ++k)
            CHECK(context.U[CONUSR(k)] == equilibrium_u[CONUSR(k)]);
        const int hi = species_table.find_species_from_available_table_index(1, 1, 0);
        CHECK(context.U[COMP(hi)] > 0.01 * context.U[RHO]);

        auto right = w;
        right[RHO] *= 0.6;
        right[PRE] *= 0.4;
        right[VEL(0)] *= -1.0;
        hydro::ExactSolver exact(1e-9, 256);
        hydro::HLLSolver hll;
        for (const hydro::RiemannSolver* solver :
             {static_cast<const hydro::RiemannSolver*>(&exact),
              static_cast<const hydro::RiemannSolver*>(&hll)})
        {
            double speed_off, velocity_off, speed_on, velocity_on;
            saha_enabled = false;
            const auto off = solver->flux(w, right, 0, frozen.gamma, frozen.gamma,
                                          speed_off, velocity_off);
            saha_enabled = true;
            const auto on = solver->flux(w, right, 0, frozen.gamma, frozen.gamma,
                                         speed_on, velocity_on);
            CHECK(on.data == off.data && speed_on == speed_off && velocity_on == velocity_off);
        }
        saha_enabled = false;
        const auto off = hydro::physical_flux(w, 0, frozen.gamma);
        auto w_off = w;
        w_off.update_internal_energy(frozen.gamma);
        saha_enabled = true;
        const auto on = hydro::physical_flux(w, 0, frozen.gamma);
        auto w_on = w;
        w_on.update_internal_energy(frozen.gamma);
        CHECK(off.data == on.data && w_off.data == w_on.data);
    }
    eos_type = Equation_of_State::IdealGas_Default;
}

void warm_start_guesses()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();
    const double tiny = std::numeric_limits<double>::denorm_min();
    int cases = 0;
    for (auto model : {Equation_of_State::Ionized, Equation_of_State::Ionized_Radiative})
    for (double temperature : {300.0, 1e4, 1e6})
    {
        eos_type = model;
        saha_enabled = true;
        auto target = initial(1e-10, temperature, 5.0/3.0);
        double p = 0.0;
        evaluate_eos(target, EoSInput::RhoT, model, p);

        // Invalid, extreme, nearby and already converged electron guesses.
        for (double guess : {nan, infinity, -infinity, -1.0, 0.0, tiny,
                             1e-100, 1e100, 0.999 * target.Y_e_free,
                             1.001 * target.Y_e_free, target.Y_e_free})
        {
            auto cell = target;
            cell.Y_e_free = guess;
            solve_saha(cell);
            relative(cell.Y_e_free, target.Y_e_free, 3e-8);
            invariants(target, cell);
            CHECK(cell.temperature == target.temperature);
            CHECK(cell.U[ENERGY] == target.U[ENERGY]);
            CHECK(cell.U[INTERNAL_ENERGY] == target.U[INTERNAL_ENERGY]);
            ++cases;
        }

        // Old temperature is a guess only for RhoP and RhoE.
        for (double guess : {nan, infinity, -infinity, -1.0, 0.0, tiny,
                             1e-100, 1e100, 0.999 * temperature,
                             1.001 * temperature, temperature})
        for (auto input : {EoSInput::RhoP, EoSInput::RhoE})
        {
            auto cell = target;
            cell.temperature = guess;
            double pressure = p;
            evaluate_eos(cell, input, model, pressure);
            relative(cell.temperature, target.temperature, 3e-6);
            invariants(target, cell);
            relative(cell.Get_Pressure_From_Updated_State(model), p, 1.1e-6);
            if (input == EoSInput::RhoP)
            {
                CHECK(pressure == p);
                relative(cell.U[INTERNAL_ENERGY], target.U[INTERNAL_ENERGY], 1.1e-6);
            }
            else
            {
                CHECK(cell.U[ENERGY] == target.U[ENERGY]);
                CHECK(cell.U[INTERNAL_ENERGY] == target.U[INTERNAL_ENERGY]);
                const double radiation = model == Equation_of_State::Ionized_Radiative
                    ? physcon::a_Rad * std::pow(cell.temperature, 4) : 0.0;
                CHECK(cell.U.internal_energy() - ionization(cell) - radiation >= 0.0);
                auto energy_check = cell;
                double checked_pressure = 0.0;
                evaluate_eos(energy_check, EoSInput::RhoT, model, checked_pressure);
                relative(energy_check.U[INTERNAL_ENERGY], target.U.internal_energy(), 1.1e-6);
            }
            ++cases;
        }
    }
    eos_type = Equation_of_State::IdealGas_Default;
    std::cout << cases << " Saha/EoS warm-start guesses passed\n";
}

void warm_start_radiation_bound()
{
    const auto model = Equation_of_State::Ionized_Radiative;
    saha_enabled = true;
    auto target = initial(1e-10 / physcon::units.unit_density,
                          1e7 / physcon::units.unit_temperature, 5.0/3.0);
    double p = 0.0;
    evaluate_eos(target, EoSInput::RhoT, model, p);
    const double target_radiation = physcon::a_Rad * std::pow(target.temperature, 4);
    CHECK(target.U.internal_energy() - ionization(target) - target_radiation > 0.0);

    // Radiation dominance permits a small total-energy residual even at a
    // temperature that consumes more than the available thermal energy.
    // A lower warm guess exercises the upward bracket expansion.
    for (double factor : {0.999, 0.5})
    {
        auto cell = target;
        cell.temperature *= factor;
        double pressure = p;
        evaluate_eos(cell, EoSInput::RhoE, model, pressure);
        invariants(target, cell);
        CHECK(cell.U[ENERGY] == target.U[ENERGY]);
        CHECK(cell.U[INTERNAL_ENERGY] == target.U[INTERNAL_ENERGY]);
        const double radiation = physcon::a_Rad * std::pow(cell.temperature, 4);
        const double thermal = cell.U.internal_energy() - ionization(cell) - radiation;
        if (thermal < 0.0)
            std::cerr << std::setprecision(17)
                      << "radiation warm start: factor=" << factor
                      << " T=" << cell.temperature << " thermal=" << thermal << '\n';
        CHECK(thermal >= 0.0);
        relative(cell.temperature, target.temperature, 3e-6);
        auto energy_check = cell;
        double checked_pressure = 0.0;
        evaluate_eos(energy_check, EoSInput::RhoT, model, checked_pressure);
        relative(energy_check.U[INTERNAL_ENERGY], target.U.internal_energy(), 1.1e-6);
    }
    std::cout << "Radiation-dominated warm-start thermal bounds passed\n";
}

void equilibrium_timesteps()
{
    eos_type = Equation_of_State::Ionized_Radiative;
    saha_enabled = true;
    config::SimulationConfig cfg;
    cfg.reconstructor = "PCM";
    cfg.lts_max_levels = 2;
    MeshBlock base;
    for (int d = 0; d < NDIM; ++d)
    {
        base.nactive[d] = 4;
        base.nghost[d] = 2;
        base.bc_lower[d] = base.bc_upper[d] = boundary::BoundaryCondition::Periodic;
        base.set_linear_uniform_faces(d, 0.0, 1e9);
    }
    base.allocate();
    base.build_geometry();
    for (std::size_t flat = 0; flat < base.cells.size(); ++flat)
    {
        const bool left = base.coordinates(flat)[0] < base.nghost[0] + 2;
        auto cell = initial(left ? 1e-10 : 2e-10, left ? 5e3 : 1e4, 5.0/3.0);
        double p = 0.0;
        evaluate_eos(cell, EoSInput::RhoT, eos_type, p);
        base.cells[flat] = cell;
    }
    auto totals = [](const MeshBlock& mesh) {
        Conserved sum{};
        for (auto flat : mesh.active_to_storage) sum += mesh.cells[flat].U * mesh.volume_cell[flat];
        return sum;
    };
    hydro::HLLSolver solver;
    for (auto method : {hd_time::TimeIntegrator::RK2, hd_time::TimeIntegrator::LTSRK2})
    {
        auto mesh = base;
        boundary::FillBoundary(mesh, 0.0, {});
        const auto before = totals(mesh);
        double next = std::numeric_limits<double>::infinity();
        const double dt = hd_time::advance_one_step(mesh, 0.0, 1.0, method,
            hydro::SpatialScheme::Godunov, solver, {}, cfg, {}, 0.2, next);
        CHECK(dt > 0.0 && dt <= 1.0);
        const auto after = totals(mesh);
        for (int k : {RHO, ENERGY}) relative(before[k], after[k], 2e-13);
        for (const auto& group : build_isotope_groups(species_table))
        {
            double a = 0.0, b = 0.0;
            for (int k : group.indices) { a += before[COMP(k)]; b += after[COMP(k)]; }
            relative(a, b, 2e-13);
        }
        for (auto flat : mesh.active_to_storage)
        {
            const auto& cell = mesh.cells[flat];
            validate_cell_composition(cell);
            invariants(cell, cell);
            CHECK(cell.U.internal_energy() - ionization(cell)
                  - physcon::a_Rad * std::pow(cell.temperature, 4) >= 0.0);
        }
    }
    eos_type = Equation_of_State::IdealGas_Default;
}
}

int main(int argc, char** argv)
{
    return run_test("Saha EoS modes, isotope/energy conservation, units and rollback", [&] {
        if constexpr (NCOMP != 2 && NCOMP != 3 && NCOMP != 6)
        {
            std::cout << "Saha EoS tests require HD_NCOMP=2, 3 or 6; skipped\n";
            return;
        }
        CHECK(argc == 2);
        const auto directory = std::filesystem::absolute(argv[1]);
        std::filesystem::create_directories(directory);
        for (const char* enabled : {"true", "false"})
        {
            const auto parameters = directory / "switch.txt";
            {
                std::ofstream out(parameters);
                const char* axes[] = {"x", "y", "z"};
                for (int d = 0; d < NDIM; ++d)
                    out << "n" << axes[d] << "a=3\nn" << axes[d] << "g=1\n"
                        << axes[d] << "_lower=0\n" << axes[d] << "_upper=1\n";
                out << "equation_of_state = Ionized\nsaha_enabled = " << enabled << '\n';
            }
            CHECK(config::ReadParameters(parameters.string()).saha_enabled ==
                  (std::string(enabled) == "true"));
        }
        config::SimulationConfig cfg;
        cfg.composition_activate_file = (directory / "active.txt").string();
        std::ofstream(cfg.composition_activate_file) << (NCOMP == 2 ? "h1 0 1\n" :
            NCOMP == 3 ? "h1 -1 1\n" : "h1 -1 1\nhe4 0 2\n");
        initialize_species_table(cfg);
        isotope_group_cache(cfg, directory);
        saha_enabled = true;
        int cases = 0;
        for (auto model : {Equation_of_State::Ionized, Equation_of_State::Ionized_Radiative})
        for (double rho : {1e-20, 1e-10, 1e2})
        for (double temperature : {130.0, 150.0, 300.0, 1e3, 5e3, 1e4, 3e4, 1e6, 1e8})
        for (double gamma : {1.4, 5.0/3.0})
        {
            try { roundtrip(rho, temperature, gamma, model); }
            catch (const std::exception& e) {
                std::cerr << "rho=" << rho << " T=" << temperature << " gamma=" << gamma
                          << " model=" << static_cast<int>(model) << ": " << e.what() << '\n';
                throw;
            }
            ++cases;
        }
        switches_and_dual_energy();
        conversion_and_flux_switches();
        equilibrium_timesteps();
        warm_start_guesses();
        failures();
        std::cout << cases << " cgs RhoT/RhoP/RhoE roundtrips passed\n";
        warm_start_radiation_bound();
        physcon::units.init_unitsystem_MLT(1e30, 1e10, 1e4, 1e3);
        for (auto model : {Equation_of_State::Ionized, Equation_of_State::Ionized_Radiative})
        for (double temperature : {130.0, 300.0, 1e4, 1e8})
        {
            roundtrip(1e-10 / physcon::units.unit_density,
                      temperature / physcon::units.unit_temperature, 5.0/3.0, model);
            ++cases;
        }
        warm_start_radiation_bound();
        physcon::units.init_unitsystem_MLT(1.0, 1.0, 1.0, 1.0);
        std::cout << cases << " RhoT/RhoP/RhoE roundtrips passed\n";
    });
}
