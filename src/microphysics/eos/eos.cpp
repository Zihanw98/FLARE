#include "eos.h"
#include "nuclear.h"
#include "core/cell.h"
#include "core/mesh.h"
#include "microphysics/composition/species.h"
#include "utils/utils.h"
#include "physcon/constants.h"
#include "hdmath.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hd_microphysics
{
Equation_of_State eos_type = Equation_of_State::IdealGas_Default;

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
                  Equation_of_State model, double& pressure)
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
