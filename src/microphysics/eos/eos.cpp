#include "utils/performance.h"
#include "eos.h"
#include "nuclear.h"
#include "core/cell.h"
#include "core/mesh.h"
#include "microphysics/composition/species.h"
#include "utils/utils.h"
#include "physcon/constants.h"
#include "hdmath.h"
#include "microphysics/ioniziation/saha.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hd_microphysics
{
    Equation_of_State eos_type = Equation_of_State::IdealGas_Default;
    bool saha_enabled = true;
namespace
{
    struct ThermoResult
    {
        double pressure;
        double internal_energy; // Energy per unit volume, including ionization/radiation.
    };

    double ionization_energy(const hd_core::Cell& cell, Equation_of_State model)
    {
        if (model != Equation_of_State::Ionized &&
            model != Equation_of_State::Ionized_Radiative)
            return 0.0;

        double energy = 0.0;
        for (int k = 0; k < hd_core::NCOMP; ++k)
        {
            const auto& species = species_table.species_active[k];
            const double n_k = cell.U[hd_core::COMP(k)] / (species.A * physcon::m_u);
            energy += n_k * species.energy_eV;
        }
        return energy * physcon::eV;
    }

    // Fixed-temperature evaluation for the four gas models. The caller prepares
    // composition and mean molecular weight; this function does not modify cell.
    ThermoResult evaluate_at_temperature(const hd_core::Cell& cell, Equation_of_State model)
    {
        const double gas_pressure = cell.U[hd_core::RHO] / cell.mean_molecular_weight
            * physcon::R_g * cell.temperature;
        const double thermal_energy = gas_pressure / (cell.gamma - 1.0);
        const double radiation_energy = model == Equation_of_State::Ionized_Radiative
            ? physcon::a_Rad * std::pow(cell.temperature, 4) : 0.0;
        return {gas_pressure + radiation_energy / 3.0,
                thermal_energy + ionization_energy(cell, model) + radiation_energy};
    }

    void store_internal_energy(hd_core::Cell& cell, double internal_energy)
    {
        cell.U[hd_core::INTERNAL_ENERGY] = internal_energy;
        cell.U[hd_core::ENERGY] = internal_energy + cell.U.kinetic_energy();
    }

    void evaluate_eos_rho_temperature(hd_core::Cell& cell, Equation_of_State model, double& pressure)
    {
        const auto result = evaluate_at_temperature(cell, model);
        store_internal_energy(cell, result.internal_energy);
        pressure = result.pressure;
    }

    void evaluate_eos_rho_pressure(hd_core::Cell& cell, Equation_of_State model, double pressure)
    {
        const double rho = cell.U[hd_core::RHO];
        const double mu = cell.mean_molecular_weight;
        const double gamma = cell.gamma;
        if (model != Equation_of_State::Ionized_Radiative)
        {
            cell.temperature = pressure * mu / (rho * physcon::R_g);
            // Use the supplied pressure directly in the analytic energy relation.
            store_internal_energy(cell, pressure / (gamma - 1.0) + ionization_energy(cell, model));
            return;
        }

        // Fixed-composition gas + radiation: P = b*T + a*T^4/3.
        const double b = rho / mu * physcon::R_g;
        const double T0 = std::min(pressure / b, std::pow(3.0 * pressure / physcon::a_Rad, 0.25));
        auto f = [=](double T) {
            return (b * T + physcon::a_Rad / 3.0 * std::pow(T, 4) - pressure) / pressure;
        };
        auto df = [=](double T) {
            return (b + 4.0 / 3.0 * physcon::a_Rad * std::pow(T, 3)) / pressure;
        };
        cell.temperature = hdmath::newton_raphson(f, df, T0, 1e-10, 100);
        store_internal_energy(cell, evaluate_at_temperature(cell, model).internal_energy);
    }

    void evaluate_eos_rho_internal_energy(hd_core::Cell& cell, Equation_of_State model, double& pressure)
    {
        const double rho = cell.U[hd_core::RHO];
        const double mu = cell.mean_molecular_weight;
        const double gamma = cell.gamma;
        const double internal_energy = cell.U.internal_energy();
        const double available_energy = internal_energy - ionization_energy(cell, model);
        if ((model == Equation_of_State::Ionized || model == Equation_of_State::Ionized_Radiative) &&
            (!std::isfinite(available_energy) || available_energy <= 0.0))
            throw std::invalid_argument("EoS RhoE requires internal energy > ionization energy");

        if (model != Equation_of_State::Ionized_Radiative)
        {
            pressure = available_energy * (gamma - 1.0);
            cell.temperature = pressure * mu / (rho * physcon::R_g);
            return;
        }

        // Fixed-composition gas + radiation: u - u_ion = b*T + a*T^4.
        const double b = rho / (mu * (gamma - 1.0)) * physcon::R_g;
        const double T0 = std::min(available_energy / b, std::pow(available_energy / physcon::a_Rad, 0.25));
        auto f = [=](double T) {
            return (b * T + physcon::a_Rad * std::pow(T, 4) - available_energy) / available_energy;
        };
        auto df = [=](double T) {
            return (b + 4.0 * physcon::a_Rad * std::pow(T, 3)) / available_energy;
        };
        cell.temperature = hdmath::newton_raphson(f, df, T0, 1e-10, 100);
        // RhoE recovers pressure and temperature without writing either energy slot.
        pressure = rho / mu * physcon::R_g * cell.temperature
            + physcon::a_Rad * std::pow(cell.temperature, 4) / 3.0;
    }
}

void evaluate_eos(hd_core::Cell& cell, EoSInput input,
                  Equation_of_State model, double& pressure, bool allow_saha)
{
    switch (model)
    {
        case Equation_of_State::IdealGas_Default:
        case Equation_of_State::IdealGas_Mixed:
        case Equation_of_State::Ionized:
        case Equation_of_State::Ionized_Radiative:
        case Equation_of_State::Nuclear:
            break;
        default:
            throw std::invalid_argument("Invalid equation of state enum");
    }

    if (input != EoSInput::RhoT && input != EoSInput::RhoP && input != EoSInput::RhoE)
        throw std::invalid_argument("Invalid EoS input enum");
    const bool use_saha = saha_enabled && allow_saha &&
        (model==Equation_of_State::Ionized || model==Equation_of_State::Ionized_Radiative);
    // Inclusive equilibrium time includes the nested fixed-temperature Saha solves.
    performance::Scope timer(use_saha ? performance::Section::EosEquilibrium
                                     : performance::Section::EosFixedComposition, true);
    // Conserved validation only checks arithmetic; thermodynamic admissibility
    // belongs here. Vacuum is handled by the Cell/refresh entry points.
    cell.U.validate();
    if (cell.U[hd_core::RHO] <= 0.0)
        throw std::invalid_argument("EoS requires finite positive density");
    if (!std::isfinite(cell.gamma) || cell.gamma <= 1.0)
        throw std::invalid_argument("EoS requires finite gamma > 1");
    const bool nuclear = model == Equation_of_State::Nuclear;
    if (input == EoSInput::RhoT && (!std::isfinite(cell.temperature)
        || (nuclear ? cell.temperature < 0.0 : cell.temperature <= 0.0)))
        throw std::invalid_argument("EoS RhoT requires finite positive temperature");
    if (input == EoSInput::RhoP && (!std::isfinite(pressure) || pressure <= 0.0))
        throw std::invalid_argument("EoS RhoP requires finite positive pressure");
    if (use_saha)
    {
        performance::count(performance::Counter::EosSahaSolves);
        const hd_core::Cell base = cell;
        hd_core::Cell work = base;
        double dYe_dlnT = 0.0, dUion_dlnT = 0.0;
        auto evaluate_trial = [&](double temperature) -> ThermoResult
        {
            performance::count(performance::Counter::EosTemperatureTrials);
            const double previous_electrons = work.Y_e_free;
            work = base;
            work.Y_e_free = previous_electrons; // Warm start only; Saha recomputes equilibrium.
            work.temperature = temperature;
            solve_saha(work, input == EoSInput::RhoT ? nullptr : &dYe_dlnT,
                       input == EoSInput::RhoT ? nullptr : &dUion_dlnT);

            const auto result = evaluate_at_temperature(work, model);
            if (!std::isfinite(work.mean_molecular_weight) || work.mean_molecular_weight <= 0.0 ||
                !std::isfinite(result.pressure) || result.pressure <= 0.0 ||
                !std::isfinite(result.internal_energy))
                throw std::invalid_argument("EoS Saha: invalid trial thermodynamic state");
            return result;
        };
        ThermoResult result{};
        if (input == EoSInput::RhoT)
        {
            result = evaluate_trial(base.temperature);
        }
        else
        {
            // These bounds use conserved isotope totals, not the old charge fractions.
            // This density evaluation is BEFORE Saha; never overwrite its solved electrons.
            validate_cell_composition(base);
            evaluate_cell_density(work);
            double gas_coefficient = base.U[hd_core::RHO] * physcon::R_g * work.Y_Ion;
            double target, available, radiation_coefficient;
            if (input == EoSInput::RhoP)
            {
                target = pressure;
                available = target;
                radiation_coefficient = physcon::a_Rad / 3.0;
            }
            else // RhoE: read the dual-energy target once and preserve both energy slots.
            {
                target = base.U.internal_energy();
                double minimum_ionization_energy = 0.0;
                for (const auto& group : active_isotope_groups())
                {
                    double isotope_density = 0.0;
                    double minimum_energy = species_table.species_active[group.indices.front()].energy_eV;
                    for (const int k : group.indices)
                    {
                        isotope_density += base.U[hd_core::COMP(k)];
                        minimum_energy = std::min(minimum_energy, species_table.species_active[k].energy_eV);
                    }
                    minimum_ionization_energy += isotope_density / (group.A * physcon::m_u)
                        * minimum_energy * physcon::eV;
                }
                // Includes negative-ion binding energies; old u_ion is not a lower bound.
                available = target - minimum_ionization_energy;
                gas_coefficient /= base.gamma - 1.0;
                radiation_coefficient = physcon::a_Rad;
            }
            if (!std::isfinite(target) || !std::isfinite(available) || available <= 0.0 ||
                !std::isfinite(gas_coefficient) || gas_coefficient <= 0.0)
                throw std::invalid_argument("EoS Saha: no positive-temperature energy/pressure bound");

            // Ignoring electron pressure gives an upper temperature bound. Radiation
            // alone gives another. Work in log(T) to avoid forming extreme ratios.
            double x_high = std::log(available) - std::log(gas_coefficient);
            if (model == Equation_of_State::Ionized_Radiative)
            {
                if (!std::isfinite(radiation_coefficient) || radiation_coefficient <= 0.0)
                    throw std::invalid_argument("EoS Saha: invalid radiation coefficient");
                x_high = std::min(x_high, 0.25 * (std::log(available) - std::log(radiation_coefficient)));
            }
            const double scale = target != 0.0 ? std::abs(target) : available;
            constexpr double tolerance = 1e-6;
            constexpr double x_tolerance = 5e-9; // Lower endpoint, rather than the old bracket midpoint.
            bool thermal_nonnegative = true;
            double last_x = 0.0, last_r = 0.0, last_derivative = 0.0;
            auto residual = [&](double x) -> double
            {
                result = evaluate_trial(std::exp(x));
                const double value = input == EoSInput::RhoP ? result.pressure : result.internal_energy;
                const double r = (value - target) / scale;
                if (!std::isfinite(r))
                    throw std::runtime_error("EoS Saha: nonfinite temperature residual");
                const double gas_derivative = work.U[hd_core::RHO]*physcon::R_g
                    *work.temperature*(work.Y_Ion+work.Y_e_free+dYe_dlnT);
                const double radiation = model == Equation_of_State::Ionized_Radiative
                    ? physcon::a_Rad*std::pow(work.temperature,4) : 0.0;
                last_x = x;
                last_r = r;
                last_derivative = (input == EoSInput::RhoP
                    ? gas_derivative+4.0/3.0*radiation
                    : gas_derivative/(work.gamma-1.0)+dUion_dlnT+4.0*radiation)/scale;
                if (input == EoSInput::RhoE)
                {
                    const double radiation_energy = model == Equation_of_State::Ionized_Radiative
                        ? physcon::a_Rad * std::pow(work.temperature, 4) : 0.0;
                    // A small total-energy residual alone need not resolve a tiny
                    // thermal component in radiation-dominated or strongly ionized gas.
                    thermal_nonnegative = target - ionization_energy(work, model) - radiation_energy >= 0.0;
                }
                return r;
            };

            const double x_bound = x_high;
            double x_low = std::isfinite(base.temperature) && base.temperature > 0.0
                ? std::min(std::log(base.temperature), x_bound) : x_bound;
            double r_low;
            try { r_low = residual(x_low); }
            catch (const std::runtime_error&)
            {
                // A stale guess may lie below the representable Saha range.
                x_low = x_bound;
                r_low = residual(x_low);
            }
            x_high = x_low;
            double r_high = r_low;
            bool converged = r_low == 0.0 && thermal_nonnegative;
            if (x_high == x_bound && std::abs(r_high) <= tolerance && thermal_nonnegative)
                converged = true;
            double step = 0.001;
            for (int n = 0; !converged && (r_low > 0.0 || r_high < 0.0) && n < 128; ++n)
            {
                if (r_low > 0.0)
                {
                    const double trial = x_low - step;
                    if (trial == x_low)
                        throw std::runtime_error("EoS Saha: cannot bracket temperature within valid Saha range");
                    double r;
                    try { r = residual(trial); }
                    catch (const std::runtime_error&) { step *= 0.5; continue; }
                    x_low = trial;
                    r_low = r;
                }
                else
                {
                    if (x_high == x_bound)
                        throw std::runtime_error("EoS Saha: invalid upper temperature bound");
                    x_high = std::min(x_high + step, x_bound);
                    r_high = residual(x_high);
                    if (x_high == x_bound && std::abs(r_high) <= tolerance && thermal_nonnegative)
                        converged = true;
                }
                step *= 2.0;
            }
            if (!converged)
            {
                if (r_low > 0.0 || r_high < 0.0)
                    throw std::runtime_error("EoS Saha: could not bracket temperature");
                // The lower endpoint avoids consuming more than the RhoE energy budget.
                auto value_derivative = [&](double x) {
                    const double r = residual(x);
                    return std::pair<double,double>{r,last_derivative};
                };
                const double x_root = hdmath::bracketed_newton(value_derivative,
                    x_low, x_high, r_low, r_high, last_x, last_r, last_derivative, x_tolerance);
                const double r_root = residual(x_root);
                if (std::abs(r_root) > tolerance || !thermal_nonnegative)
                    throw std::runtime_error("EoS Saha: temperature solve did not converge");
            }
            // residual() already left work/result at the accepted temperature.

        }

        // Common commit: RhoT/RhoP set energy; RhoE retains both input energy slots.
        if (input != EoSInput::RhoE)
            store_internal_energy(work, result.internal_energy);
        work.U.validate();
        cell = work;
        if (input != EoSInput::RhoP)
            pressure = result.pressure;
        return;
    }
    if (model != Equation_of_State::IdealGas_Default && !nuclear)
        evaluate_cell_density(cell);
    if (!std::isfinite(cell.mean_molecular_weight) || cell.mean_molecular_weight <= 0.0)
        throw std::invalid_argument("EoS requires finite positive mean molecular weight");

    if (nuclear)
        evaluate_nuclear_eos(cell, input, pressure);
    else switch (input)
    {
        case EoSInput::RhoT:
            evaluate_eos_rho_temperature(cell, model, pressure);
            break;
        case EoSInput::RhoP:
            evaluate_eos_rho_pressure(cell, model, pressure);
            break;
        case EoSInput::RhoE:
            evaluate_eos_rho_internal_energy(cell, model, pressure);
            break;
    }
    if (!std::isfinite(cell.temperature)
        || (nuclear ? cell.temperature < 0.0 : cell.temperature <= 0.0) ||
        !std::isfinite(pressure) || pressure <= 0.0)
        throw std::invalid_argument("EoS produced nonfinite or nonpositive temperature/pressure");
    cell.U.validate();
}

void refresh_thermodynamics(hd_core::Cell& cell, Equation_of_State model)
{
    cell.U.validate();
    if (cell.U[hd_core::RHO] == 0.0)
        return;

    double pressure = 0.0;
    evaluate_eos(cell, EoSInput::RhoE, model, pressure);
}

void refresh_thermodynamics(hd_core::MeshBlock& mesh, Equation_of_State model)
{
    for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
    {
        try
        {
            refresh_thermodynamics(mesh.cells[flat], model);
        }
        catch (const std::invalid_argument& error)
        {
            throw std::invalid_argument("refresh_thermodynamics: cell "
                + std::to_string(flat) + ": " + error.what());
        }
        catch (const std::runtime_error& error)
        {
            throw std::runtime_error("refresh_thermodynamics: cell "
                + std::to_string(flat) + ": " + error.what());
        }
    }
}

Equation_of_State parse_equation_of_state(const std::string& name)
{
    if (utils::iequals(name, "IdealGas_Default"))
        return Equation_of_State::IdealGas_Default;
    if (utils::iequals(name, "IdealGas_Mixed"))
        return Equation_of_State::IdealGas_Mixed;
    if (utils::iequals(name, "Ionized"))
        return Equation_of_State::Ionized;
    if (utils::iequals(name, "Ionized_Radiative"))
        return Equation_of_State::Ionized_Radiative;
    if(utils::iequals(name,"Nuclear"))
        return Equation_of_State::Nuclear;

    throw std::invalid_argument("Unknown equation of state: " + name);
}
}
