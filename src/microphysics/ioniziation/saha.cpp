#include "saha.h"
#include "cell.h"
#include "core.h"
#include "species.h"
#include <vector>
#include <set>
#include <utility>
#include "constants.h"
#include <stdexcept>
#include <limits>
#include <algorithm>
#include <cmath>
#include <tuple>
#include <array>
#include "hdmath.h"
#include "utils/performance.h"
namespace hd_microphysics
{
    std::vector<IsotopeGroup> build_isotope_groups(
        const hd_microphysics::SpeciesTable& table)
    {
        std::vector<IsotopeGroup> groups;
        std::set<std::pair<int, int>> seen;

        for (const auto& species : table.species_active)
        {
            // Process each isotope only once.
            if (!seen.emplace(species.Z, species.A).second)
                continue;

            auto indices =
                table.find_ionization_state_indices(species.Z, species.A);

            // Saha recursion requires consecutive, non-duplicate charge states.
            for (std::size_t j = 1; j < indices.size(); ++j)
            {
                const int previous =
                    table.species_active[indices[j - 1]].charge;
                const int current =
                    table.species_active[indices[j]].charge;

                if (current != previous + 1)
                    throw std::runtime_error(
                        "Saha requires consecutive, unique charge states");
            }

            groups.push_back({
                species.Z, species.A, std::move(indices)
            });
        }

        return groups;
    }
    const std::vector<IsotopeGroup>& active_isotope_groups()
    {
        static std::vector<std::tuple<int, int, int>> signature;
        static std::vector<IsotopeGroup> groups;
        const auto& active = species_table.species_active;
        bool matches = signature.size() == active.size();
        for (std::size_t k = 0; matches && k < active.size(); ++k)
            matches = signature[k] == std::make_tuple(active[k].Z, active[k].A, active[k].charge);
        if (!matches)
        {
            auto updated = build_isotope_groups(species_table); // Validate before replacing the cache.
            signature.clear();
            for (const auto& species : active)
                signature.emplace_back(species.Z, species.A, species.charge);
            groups = std::move(updated);
        }
        return groups;
    }

    void solve_saha(hd_core::Cell& cell, double* dYe_dlnT, double* dUion_dlnT)
    {
        performance::Scope timer(performance::Section::Saha, true);
        performance::count(performance::Counter::SahaSolves);
        if (!std::isfinite(cell.U[hd_core::RHO]) || cell.U[hd_core::RHO] <= 0.0 ||
            !std::isfinite(cell.temperature) || cell.temperature <= 0.0)
            throw std::invalid_argument("Saha requires finite positive rho and temperature");
        if (species_table.species_active.empty() ||
            species_table.species_active.size() != static_cast<std::size_t>(hd_core::NCOMP))
            throw std::logic_error("Saha requires an initialized active species table matching NCOMP");
        validate_cell_composition(cell);

        const auto& groups = active_isotope_groups();
        // At most NCOMP isotope groups/states. Local fixed-size storage avoids
        // heap allocation on every EoS temperature trial; no cross-cell state.
        std::array<long double, hd_core::NCOMP> isotope_density{};
        std::array<double, hd_core::NCOMP> isotope_number_density{};
        std::array<double, hd_core::NCOMP> log_S{}, log_weights{}, log_abundances{};
        const double n_b = cell.U[hd_core::RHO] / physcon::m_u;
        if (!std::isfinite(n_b) || n_b <= 0.0)
            throw std::invalid_argument("Saha requires finite positive baryon density");
        const double log_n_b = std::log(n_b);
        const double log_prefactor = std::log(2.0) + 1.5 * std::log(2 * physcon::pi *
            physcon::m_e * physcon::k_B * cell.temperature / (physcon::h * physcon::h));
        double Y_e_max = 0.0;
        for(std::size_t a = 0; a < groups.size(); a++)
        {
            const auto& group = groups[a];

            long double rho_isotope = 0.0;
            for (const int k : group.indices)
                rho_isotope += cell.U[hd_core::COMP(k)];

            isotope_density[a] = rho_isotope;
            isotope_number_density[a] =
                rho_isotope / (group.A * physcon::m_u);
            if (!std::isfinite(isotope_number_density[a]) || isotope_number_density[a] < 0.0)
                throw std::invalid_argument("Saha requires finite nonnegative isotope densities");
            log_abundances[a] = isotope_number_density[a] > 0.0
                ? std::log(isotope_number_density[a]) - log_n_b
                : -std::numeric_limits<double>::infinity();
        }
        for(std::size_t a = 0; a<groups.size() ; a++)
        {
            for(std::size_t j = 0; j + 1 < groups[a].indices.size(); j++)
            {
                const auto& lower_species = species_table.species_active[groups[a].indices[j]];
                const auto& upper_species = species_table.species_active[groups[a].indices[j+1]];
                const double chi = (upper_species.energy_eV - lower_species.energy_eV) * physcon::eV;
                auto& factor = log_S[groups[a].indices[j]];
                factor = log_prefactor + std::log(upper_species.ground_weight)
                    - std::log(lower_species.ground_weight) - chi/(physcon::k_B * cell.temperature);
                if (!std::isfinite(factor))
                    throw std::invalid_argument("Saha produced a nonfinite logarithmic ionization factor");
            }
            const auto& species_highest = species_table.species_active[groups[a].indices[groups[a].indices.size()-1]];
            Y_e_max += isotope_number_density[a] / n_b * species_highest.charge;
        }
        if(!std::isfinite(Y_e_max) || Y_e_max<0)
        {
            throw std::runtime_error("Saha: Invalid species or electron upper bound");
        }
        hd_core::Cell work = cell;
        const auto& active = species_table.species_active;
        if(Y_e_max == 0.0)
        {
            for(std::size_t a = 0; a < groups.size(); a++)
            {
                int neutral_index = -1;
                for(const int k: groups[a].indices)
                {
                    work.U[hd_core::COMP(k)] =0.0;
                    if(active[k].charge ==0)
                    {
                        neutral_index = k;
                    }
                }
                if(neutral_index<0)
                {
                    throw std::runtime_error("Saha: Isotope group has no neutral state");
                }
                work.U[hd_core::COMP(neutral_index)] = isotope_density[a];
            }
            evaluate_cell_density(work);
            cell = work;
            if (dYe_dlnT) *dYe_dlnT = 0.0;
            if (dUion_dlnT) *dUion_dlnT = 0.0;
            return;
        }
        else
        {
            auto x_max = std::log(Y_e_max);
            const double x_min =
                std::log(std::numeric_limits<double>::denorm_min());
            const double tolerance = 1e-8;   // Logarithmic residual, used only at the physical upper bound.
            const double x_tolerance = 5e-9; // Lower endpoint: match the old 1e-8 bracket's midpoint accuracy.
            const double log_zero = -std::numeric_limits<double>::infinity();
            // log(exp(a) + exp(b)); -inf represents a zero contribution.
            auto log_add = [log_zero](double a, double b) -> double
            {
                if (a == log_zero) return b;
                if (b == log_zero) return a;
                return std::max(a, b) + std::log1p(std::exp(-std::abs(a-b)));
            };
            double last_x = 0.0, last_r = 0.0, last_derivative = 0.0;
            auto residual = [&](double x_trial) -> double
            {
                performance::count(performance::Counter::SahaResiduals);
                double log_positive = log_zero;
                double log_negative = log_zero;
                double positive_slope = 0.0, negative_slope = 0.0;
                auto add_charge = [&](double log_charge, double slope,
                                      double& log_sum, double& mean_slope) {
                    const double combined = log_add(log_sum, log_charge);
                    mean_slope = std::exp(log_sum-combined)*mean_slope
                               + std::exp(log_charge-combined)*slope;
                    log_sum = combined;
                };
                const double log_n_e = log_n_b + x_trial;
                for(std::size_t a = 0; a< groups.size() ; a++)
                {
                    const auto& group = groups[a];
                    if (isotope_density[a] == 0.0)
                    {
                        for (const int k : group.indices) work.U[hd_core::COMP(k)] = 0.0;
                        continue;
                    }
                    // A neutral-only isotope has no charge contribution or redistribution.
                    if (group.indices.size() == 1 && active[group.indices.front()].charge == 0)
                        continue;
                    const double log_abundance = log_abundances[a];

                    auto& log_w = log_weights;
                    log_w[group.indices[0]] = 0.0;
                    double offset = 0.0;
                    for(size_t j = 0; j < group.indices.size() - 1 ; j++)
                    {
                        log_w[group.indices[j+1]] = log_w[group.indices[j]]
                            + log_S[group.indices[j]] - log_n_e;
                        offset = std::max(offset,log_w[group.indices[j+1]]);
                    }
                    double weight_sum = 0.0;
                    double charge_sum = 0.0;
                    for(size_t j = 0; j<group.indices.size();j++)
                    {
                        auto weight = std::exp(log_w[group.indices[j]]-offset);
                        weight_sum += weight;
                        charge_sum += active[group.indices[j]].charge*weight;
                    }
                    const double log_weight_sum = std::log(weight_sum);
                    const double mean_charge = charge_sum/weight_sum;
                    for(size_t j = 0; j<group.indices.size();j++)
                    {
                        auto k = group.indices[j];
                        const double log_fraction = (log_w[k]-offset) - log_weight_sum;
                        auto fraction = std::exp(log_fraction);
                        const int charge = active[k].charge;
                        if (charge != 0)
                        {
                            const double log_charge = log_abundance + log_fraction + std::log(std::abs(charge));
                            if (charge > 0) add_charge(log_charge, mean_charge-charge,
                                log_positive, positive_slope);
                            else add_charge(log_charge, mean_charge-charge,
                                log_negative, negative_slope);
                        }
                        work.U[hd_core::COMP(k)] = isotope_density[a] * fraction;
                    }
                }
                // Q_positive = Q_negative + exp(x). Do not subtract ionic charges
                // to recover tiny free-electron abundances when H- is present.
                const double r = log_positive - log_add(log_negative, x_trial);
                if (!std::isfinite(r))
                    throw std::runtime_error("Saha produced a nonfinite logarithmic charge residual");
                const double log_rhs = log_add(log_negative, x_trial);
                last_x = x_trial;
                last_r = r;
                last_derivative = positive_slope
                    - std::exp(log_negative-log_rhs)*negative_slope
                    - std::exp(x_trial-log_rhs);
                return r;
            };
            // The previous free-electron abundance is only a starting guess.
            // Every accepted state still satisfies a freshly evaluated charge balance.
            double x_high = cell.Y_e_free > 0.0 && std::isfinite(cell.Y_e_free)
                ? std::clamp(std::log(cell.Y_e_free), x_min, x_max) : x_max;
            if (x_max - x_high <= x_tolerance) x_high = x_max;
            double r_high = residual(x_high);
            double x_low = x_high, r_low = r_high;
            double step = 0.01;
            double x_root = x_high;
            const bool at_upper_root = x_high == x_max && std::abs(r_high) <= tolerance;
            if (!at_upper_root && r_high != 0.0)
            {
                // Expand from the warm start in whichever direction the sign requires.
                for (int i = 0; (r_low < 0.0 || r_high > 0.0) && i < 100; ++i)
                {
                    if (r_low < 0.0)
                    {
                        if (x_low == x_min)
                            throw std::runtime_error("Saha: Cannot bracket root within representable positive Y_e range");
                        x_low = std::max(x_low - step, x_min);
                        r_low = residual(x_low);
                    }
                    else
                    {
                        if (x_high == x_max)
                            throw std::runtime_error("Saha: Wrong x_high");
                        x_high = std::min(x_high + step, x_max);
                        r_high = residual(x_high);
                        if (x_high == x_max && std::abs(r_high) <= tolerance) break;
                    }
                    step *= 2.0;
                }
                if (x_high == x_max && std::abs(r_high) <= tolerance)
                    x_root = x_high;
                else
                {
                    if (r_low < 0.0 || r_high > 0.0)
                        throw std::runtime_error("Saha: Could not bracket free-electron abundance");
                    auto value_derivative = [&](double x) {
                        const double r = residual(x);
                        return std::pair<double,double>{r,last_derivative};
                    };
                    x_root = hdmath::bracketed_newton(value_derivative, x_low, x_high,
                        r_low, r_high, last_x, last_r, last_derivative, x_tolerance);
                    residual(x_root); // Keep composition and solved electrons at the same root.
                }
            }
            // Close each isotope separately, after the charge solve. Absorb only
            // rounding in its largest population; retain tiny ion fractions and
            // the caller's isotope totals, without normalizing them to rho.
            for (std::size_t a = 0; a < groups.size(); ++a)
            {
                const auto& indices = groups[a].indices;
                if (indices.size() == 1) continue;
                int largest = indices.front();
                for (int k : indices)
                    if (work.U[hd_core::COMP(k)] > work.U[hd_core::COMP(largest)]) largest = k;
                long double others = 0.0;
                for (int k : indices)
                    if (k != largest) others += work.U[hd_core::COMP(k)];
                work.U[hd_core::COMP(largest)] = static_cast<double>(isotope_density[a] - others);
            }
            evaluate_cell_density(work);
            // Do not recover tiny free-electron abundances by subtracting ionic charges.
            work.Y_e_free = std::exp(x_root);
            work.n_e_free = work.n_baryon * work.Y_e_free;
            work.mean_molecular_weight = 1.0 / (work.Y_Ion + work.Y_e_free);
            cell = work;
            if (dYe_dlnT || dUion_dlnT)
            {
                // d<q>/dln(ne)=-Var(q); the temperature derivative of log
                // weights is 3j/2+(E_j-E_0)/(kT). Centered moments also work
                // for negative ions and avoid subtracting nearly equal moments.
                double variance = 0.0, charge_temperature = 0.0;
                double energy_temperature = 0.0, energy_charge = 0.0;
                const double kT = physcon::k_B*cell.temperature;
                for (std::size_t a = 0; a < groups.size(); ++a)
                {
                    const auto& group = groups[a];
                    if (isotope_density[a] == 0.0 || group.indices.size() == 1) continue;
                    const auto& first = active[group.indices.front()];
                    double qmean = 0.0, amean = 0.0, emean = 0.0;
                    for (int k : group.indices)
                    {
                        const double f = cell.U[hd_core::COMP(k)]/isotope_density[a];
                        const double e = (active[k].energy_eV-first.energy_eV)*physcon::eV;
                        qmean += f*active[k].charge;
                        amean += f*(1.5*(active[k].charge-first.charge)+e/kT);
                        emean += f*e;
                    }
                    for (int k : group.indices)
                    {
                        const double f = cell.U[hd_core::COMP(k)]/isotope_density[a];
                        const double e = (active[k].energy_eV-first.energy_eV)*physcon::eV;
                        const double dq = active[k].charge-qmean;
                        const double da = 1.5*(active[k].charge-first.charge)+e/kT-amean;
                        const double abundance = isotope_number_density[a]/n_b*f;
                        variance += abundance*dq*dq;
                        charge_temperature += abundance*dq*da;
                        energy_temperature += isotope_number_density[a]*f*(e-emean)*da;
                        energy_charge += isotope_number_density[a]*f*(e-emean)*dq;
                    }
                }
                const double dx = charge_temperature/(cell.Y_e_free+variance);
                if (dYe_dlnT) *dYe_dlnT = cell.Y_e_free*dx;
                if (dUion_dlnT) *dUion_dlnT = energy_temperature-energy_charge*dx;
            }
        }
    }
}
