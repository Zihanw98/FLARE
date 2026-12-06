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
#include "utils/performance.h"
#include "io/output.h"
#include "hydro/reconstruction.h"
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>

namespace
{
using namespace hd_core;
using namespace hd_microphysics;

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

void equilibrium_derivatives()
{
    constexpr double h = 1e-3;
    for (double rho_cgs : {1e-14, 1e-8, 1e-2, 1.0})
    for (double temperature : {1e3, 3e3, 7e3, 1e4, 3e4, 1e5, 1e7})
    {
        auto cell = initial(rho_cgs/physcon::units.unit_density,
            temperature/physcon::units.unit_temperature,5.0/3.0);
        double dy, du;
        solve_saha(cell,&dy,&du);
        auto low=cell, high=cell;
        low.temperature *= std::exp(-h); high.temperature *= std::exp(h);
        solve_saha(low); solve_saha(high);
        const double finite_y = (high.Y_e_free-low.Y_e_free)/(2*h);
        const double finite_u = (ionization(high)-ionization(low))/(2*h);
        CHECK(std::isfinite(dy) && std::isfinite(du));
        // Differencing two roots amplifies their 1e-8 relative uncertainty by
        // 1/h; at the fully ionized bound the numerical derivative can be zero.
        CHECK(std::abs(dy-finite_y) <= 3e-3*std::max(std::abs(dy),std::abs(finite_y))
            +2e-8/h*std::max(low.Y_e_free,high.Y_e_free));
        CHECK(std::abs(du-finite_u) <= 3e-3*std::max(std::abs(du),std::abs(finite_u))
            +2e-8/h*std::max(std::abs(ionization(low)),std::abs(ionization(high))));
    }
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
        equilibrium_derivatives();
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
        // The two conversions start from different cached T/Ye guesses.
        // Equilibrium solves agree to the EoS tolerance, not necessarily bitwise.
        for (int k = 0; k < NVAR; ++k)
            CHECK(std::abs(context.U[k] - equilibrium_u[k]) <=
                1e-6 * std::max(std::abs(equilibrium_u[k]), frozen.U[RHO] * 1e-12));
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

void equilibrium_timesteps()
{
    eos_type = Equation_of_State::Ionized_Radiative;
    saha_enabled = true;
    config::SimulationConfig cfg;
    cfg.reconstructor = "PCM";
    cfg.lts_max_levels = 8;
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
    // Both prepared consumers use equilibrium caches without a second Saha solve.
    hydro::ReconstructionCache cache(base, hydro::Reconstructor::PCM, hydro::Limiter::none, 1.5);
    cache.reset(base, hydro::Reconstructor::PCM, hydro::Limiter::none, 1.5, true);
    performance::configure(performance::Mode::Summary);
    auto face_index = base.coordinates(base.active_to_storage.front());
    ++face_index[0];
    cache.face(0, face_index);
    CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::SahaSolves)] == 0);
    performance::configure(performance::Mode::Off);
    for (bool frozen_predictor : {false, true})
    for (auto method : {hd_time::TimeIntegrator::RK2, hd_time::TimeIntegrator::LTSRK2})
    {
        cfg.lts_saha_frozen_predictor = frozen_predictor;
        auto mesh = base;
        boundary::FillBoundary(mesh, 0.0, {});
        const auto before = totals(mesh);
        double next = std::numeric_limits<double>::infinity();
        performance::configure(performance::Mode::Summary);
        const double dt = hd_time::advance_one_step(mesh, 0.0, 100.0, method,
            hydro::SpatialScheme::Godunov, solver, {}, cfg, {}, 0.2, next);
        CHECK(dt > 0.0 && dt <= 100.0);
        const auto predicted = performance::counters[static_cast<std::size_t>(performance::Counter::FrozenPredictors)];
        CHECK((predicted > 0) == (frozen_predictor && method == hd_time::TimeIntegrator::LTSRK2));
        performance::configure(performance::Mode::Off);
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

void lts_composition_closure()
{
    if constexpr (NDIM != 1) return;
    eos_type = Equation_of_State::Ionized;
    saha_enabled = true;
    config::SimulationConfig cfg;
    cfg.reconstructor = "PCM";
    cfg.integrator_retry_max = 2;
    cfg.lts_max_levels = 4;
    MeshBlock base;
    base.nactive[0] = 4;
    base.nghost[0] = 2;
    base.bc_lower[0] = base.bc_upper[0] = boundary::BoundaryCondition::Periodic;
    base.set_linear_uniform_faces(0, 0.0, 1e12);
    base.allocate();
    base.build_geometry();
    for (auto& cell : base.cells)
    {
        cell = initial(1e-10, 1e6, 5.0/3.0);
        double p = 0.0;
        evaluate_eos(cell, EoSInput::RhoT, eos_type, p);
        for (int k = 0; k < NCOMP; ++k)
            cell.U[COMP(k)] *= 1 + 8 * std::numeric_limits<double>::epsilon();
    }
    // Uniform dilution isolates the defect amplified in the CCSN cell. The
    // normalized species rate sums to the mass rate, as the face fluxes do.
    hd_source::SourceTerm dilution{"dilution", hd_source::SourceKind::General,
        [](const auto& mesh, double, const auto&, auto& rhs, double&) {
            for (const auto flat : mesh.active_to_storage)
            {
                const auto& u = mesh.cells[flat].U;
                rhs[flat] -= u;
                long double sum = 0.0;
                for (int k = 0; k < NCOMP; ++k) sum += u[COMP(k)];
                for (int k = 0; k < NCOMP; ++k)
                    rhs[flat][COMP(k)] = -u[RHO] * (u[COMP(k)]/sum);
            }
        }, true};
    hydro::HLLSolver solver;
    for (bool frozen : {false, true})
    {
        cfg.lts_saha_frozen_predictor = frozen;
        auto mesh = base;
        constexpr double h = 0.09;
        performance::configure(performance::Mode::Summary);
        for (int step = 0; step < 300; ++step)
        {
            const double dt = hd_time::advance_lts_rk2(mesh, step*h, h,
                hydro::SpatialScheme::Godunov, solver, {dilution}, cfg, {}, 0.2);
            CHECK(dt == h);
            const double decay = std::pow(1-h+0.5*h*h, step+1);
            for (const auto flat : mesh.active_to_storage)
            {
                const auto& u = mesh.cells[flat].U;
                for (int k : {RHO, MOMDEN(0), ENERGY, INTERNAL_ENERGY})
                    relative(u[k], base.cells[flat].U[k]*decay, 2e-12);
                long double sum = 0.0;
                for (int k = 0; k < NCOMP; ++k) sum += u[COMP(k)];
                CHECK(std::abs(sum-u[RHO]) < 8 * std::numeric_limits<double>::epsilon()*u[RHO]);
            }
        }
        const long double corrected_mass = performance::lts_composition_correction_mass;
        CHECK(corrected_mass > 0.0 && corrected_mass < 2e-12L * 1e-10L * 1e12L);
        performance::configure(performance::Mode::Off);
    }
    // A real inconsistency must survive all retries as an informative failure,
    // with no state/cache commit and no correction mass from rejected attempts.
    auto invalid = base;
    for (auto& cell : invalid.cells)
    {
        cell = initial(1e-10, 1e4, 5.0/3.0);
        double p = 0.0;
        evaluate_eos(cell, EoSInput::RhoT, eos_type, p);
    }
    for (int k = 0; k < NCOMP; ++k) invalid.at_active({1}).U[COMP(k)] *= 1+1e-8;
    const auto before = invalid;
    performance::configure(performance::Mode::Summary);
    bool threw = false;
    try { hd_time::advance_lts_rk2(invalid, 0.0, 0.09,
        hydro::SpatialScheme::Godunov, solver, {}, cfg, {}, 0.2); }
    catch (const std::runtime_error& error)
    {
        const std::string message = error.what();
        CHECK(message.find("retry limit exceeded; last failure: stage thermodynamics") != std::string::npos);
        CHECK(message.find("composition closure exceeds roundoff budget") != std::string::npos);
        CHECK(message.find("sum_X_minus_one=") != std::string::npos);
        CHECK(message.find("storage_cell=") != std::string::npos);
        CHECK(message.find("active_cell=1") != std::string::npos);
        CHECK(message.find("macro_dt=") != std::string::npos);
        threw = true;
    }
    CHECK(threw);
    CHECK(performance::lts_composition_correction_mass == 0.0);
    CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::RK2Rejected)] == 3);
    for (std::size_t flat = 0; flat < invalid.cells.size(); ++flat)
    {
        CHECK(invalid.cells[flat].U.data == before.cells[flat].U.data);
        CHECK(invalid.cells[flat].temperature == before.cells[flat].temperature);
    }
    performance::configure(performance::Mode::Off);
    eos_type = Equation_of_State::IdealGas_Default;
}

void local_lts_refresh()
{
    if constexpr (NDIM != 1) return;
    eos_type = Equation_of_State::Ionized_Radiative;
    saha_enabled = true;
    for (bool spherical : {false, true})
    for (const char* reconstruction : {"PCM", "PLM", "PLM_corrected"})
    for (bool frozen : {false, true})
    {
        config::SimulationConfig cfg;
        cfg.time_integrator = "lts_rk2";
        cfg.reconstructor = reconstruction;
        cfg.lts_max_levels = 6;
        cfg.lts_saha_frozen_predictor = frozen;
        cfg.spherical_gravity_enabled = spherical;
        cfg.spherical_self_gravity_enabled = spherical;
        cfg.spherical_central_mass = 1e28;
        cfg.gravity_type = 1;
        MeshBlock base;
        base.nactive[0] = 48;
        base.nghost[0] = 2;
        base.geometry = spherical ? Geometry::Spherical : Geometry::Cartesian;
        base.bc_lower[0] = base.bc_upper[0] = spherical
            ? boundary::BoundaryCondition::Reflective : boundary::BoundaryCondition::Periodic;
        base.set_linear_uniform_faces(0, 1e10, 2e10);
        // A thin cell at a boundary also exercises the periodic ghost stencil.
        const int g = base.nghost[0];
        base.face[0][g+1] = base.face[0][g] + (base.face[0][g+1]-base.face[0][g])/32;
        base.allocate();
        base.build_geometry();
        for (std::size_t flat = 0; flat < base.cells.size(); ++flat)
        {
            const double phase = 2*physcon::pi * (base.cell_center(0, base.coordinates(flat)[0])-1e10)/1e10;
            auto cell = initial(1e-10*(1+0.05*std::sin(phase)), 7e3*(1+0.1*std::cos(phase)), 5.0/3.0);
            double pressure = 0.0;
            evaluate_eos(cell, EoSInput::RhoT, eos_type, pressure);
            base.cells[flat] = cell;
        }
        auto sources = hd_source::make_sources(cfg, base, {});
        // Same sources with no subset contract force the legacy full refresh.
        auto full_sources = sources;
        for (auto& source : full_sources) source.func_selected = {};
        if (full_sources.empty())
            full_sources.push_back({"full refresh reference", hd_source::SourceKind::General,
                [](const auto&, double, const auto&, auto&, double&) {}, true});
        auto local = base, full = base, cached = base;
        hydro::HLLSolver solver;
        double time = 0.0;
        for (int step = 0; step < 3; ++step)
        {
            performance::configure(performance::Mode::Summary);
            const double dt_local = hd_time::advance_lts_rk2(local, time, 30.0,
                hydro::SpatialScheme::Godunov, solver, sources, cfg, {}, 0.2);
            CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::LtsThermoSkipped)] > 0);
            const auto local_count = performance::counters[static_cast<std::size_t>(performance::Counter::LtsThermoRefreshes)];
            const auto local_eos_count = performance::counters[static_cast<std::size_t>(performance::Counter::EosSahaSolves)];
            performance::configure(performance::Mode::Summary);
            const double dt_full = hd_time::advance_lts_rk2(full, time, 30.0,
                hydro::SpatialScheme::Godunov, solver, full_sources, cfg, {}, 0.2);
            CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::LtsThermoSkipped)] == 0);
            CHECK(local_count < performance::counters[static_cast<std::size_t>(performance::Counter::LtsThermoRefreshes)]);
            performance::configure(performance::Mode::Summary);
            double next = std::numeric_limits<double>::infinity();
            const double dt_cached = hd_time::advance_one_step(cached, time, 30.0,
                hd_time::TimeIntegrator::LTSRK2, hydro::SpatialScheme::Godunov,
                solver, sources, cfg, {}, 0.2, next, nullptr, nullptr, true);
            CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::EosSahaSolves)] < local_eos_count);
            performance::configure(performance::Mode::Off);
            CHECK(dt_local == dt_full);
            relative(dt_cached, dt_local, 2e-6);
            for (const auto flat : base.active_to_storage)
            {
                CHECK(local.cells[flat].U.data == full.cells[flat].U.data);
                CHECK(local.cells[flat].temperature == full.cells[flat].temperature);
                CHECK(local.cells[flat].Y_e_free == full.cells[flat].Y_e_free);
                CHECK(local.cells[flat].U.internal_energy() - ionization(local.cells[flat])
                      - physcon::a_Rad*std::pow(local.cells[flat].temperature, 4) >= 0.0);
                for (int v = 0; v < NVAR; ++v)
                    relative(cached.cells[flat].U[v], local.cells[flat].U[v], 2e-6);
                relative(cached.cells[flat].temperature, local.cells[flat].temperature, 2e-6);
                invariants(cached.cells[flat], cached.cells[flat]);
                CHECK(cached.cells[flat].U.internal_energy() - ionization(cached.cells[flat])
                      - physcon::a_Rad*std::pow(cached.cells[flat].temperature, 4) >= 0.0);
            }
            time += dt_local;
        }
    }
    eos_type = Equation_of_State::IdealGas_Default;
}

void cached_output_and_stale_entry(const std::filesystem::path& directory)
{
    if constexpr (NDIM != 1) return;
    eos_type = Equation_of_State::Ionized_Radiative;
    saha_enabled = true;
    for (double temperature : {300.0, 7e3, 1e8})
    {
        MeshBlock mesh;
        mesh.nactive[0] = 4;
        mesh.nghost[0] = 2;
        mesh.bc_lower[0] = mesh.bc_upper[0] = boundary::BoundaryCondition::Periodic;
        mesh.set_linear_uniform_faces(0, 1e10, 2e10);
        mesh.allocate();
        mesh.build_geometry();
        for (auto& cell : mesh.cells)
        {
            cell = initial(1e-10, temperature, 5.0/3.0);
            double pressure = 0.0;
            evaluate_eos(cell, EoSInput::RhoT, eos_type, pressure);
            // Model a user output callback changing energy without refreshing caches.
            cell.U[INTERNAL_ENERGY] *= 1.2;
            cell.U[ENERGY] = cell.U[INTERNAL_ENERGY] + cell.U.kinetic_energy();
        }
        auto reference = mesh;
        refresh_thermodynamics(reference);
        config::SimulationConfig cfg;
        cfg.lts_max_levels = 2;
        cfg.reconstructor = "PCM";
        hydro::HLLSolver solver;
        double next = std::numeric_limits<double>::infinity();
        const double dt = hd_time::advance_one_step(mesh, 0.0, 1e-6,
            hd_time::TimeIntegrator::LTSRK2, hydro::SpatialScheme::Godunov,
            solver, {}, cfg, {}, 0.2, next);
        const double dt_reference = hd_time::advance_one_step(reference, 0.0, 1e-6,
            hd_time::TimeIntegrator::LTSRK2, hydro::SpatialScheme::Godunov,
            solver, {}, cfg, {}, 0.2, next, nullptr, nullptr, true);
        CHECK(dt == dt_reference);
        for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        {
            relative(mesh.cells[flat].temperature, reference.cells[flat].temperature, 2e-6);
            CHECK(mesh.cells[flat].U.internal_energy() - ionization(mesh.cells[flat])
                  - physcon::a_Rad*std::pow(mesh.cells[flat].temperature, 4) >= 0.0);
        }
        cfg.output_directory = (directory / "cached_output").string();
        cfg.output_suffix = "saha";
        const auto before = mesh.cells;
        performance::configure(performance::Mode::Summary);
        io::Output(mesh, cfg, {}, 0, 0.0, 0.0, true);
        CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::EosSahaSolves)] == 0);
        for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        {
            CHECK(mesh.cells[flat].U.data == before[flat].U.data);
            CHECK(mesh.cells[flat].temperature == before[flat].temperature);
            CHECK(mesh.cells[flat].Y_e_free == before[flat].Y_e_free);
        }
        io::Output(mesh, cfg, {}, 0, 0.0, 0.0);
        CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::EosSahaSolves)] == mesh.cells.size());
        performance::configure(performance::Mode::Off);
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
                out << "equation_of_state = Ionized\nsaha_enabled = " << enabled << '\n'
                    << "lts_saha_frozen_predictor = " << enabled << '\n';
            }
            CHECK(config::ReadParameters(parameters.string()).saha_enabled ==
                  (std::string(enabled) == "true"));
            CHECK(config::ReadParameters(parameters.string()).lts_saha_frozen_predictor ==
                  (std::string(enabled) == "true"));
        }
        config::SimulationConfig cfg;
        cfg.composition_activate_file = (directory / "active.txt").string();
        std::ofstream(cfg.composition_activate_file) << (NCOMP == 2 ? "h1 0 1\n" :
            NCOMP == 3 ? "h1 -1 1\n" : "h1 -1 1\nhe4 0 2\n");
        initialize_species_table(cfg);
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
        lts_composition_closure();
        local_lts_refresh();
        cached_output_and_stale_entry(directory);
        failures();
        physcon::units.init_unitsystem_MLT(1e30, 1e10, 1e4, 1e3);
        equilibrium_derivatives();
        for (auto model : {Equation_of_State::Ionized, Equation_of_State::Ionized_Radiative})
        for (double temperature : {130.0, 300.0, 1e4, 1e8})
        {
            roundtrip(1e-10 / physcon::units.unit_density,
                      temperature / physcon::units.unit_temperature, 5.0/3.0, model);
            ++cases;
        }
        physcon::units.init_unitsystem_MLT(1.0, 1.0, 1.0, 1.0);
        std::cout << cases << " RhoT/RhoP/RhoE roundtrips passed\n";
    });
}
