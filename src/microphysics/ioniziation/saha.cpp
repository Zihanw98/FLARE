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
    void solve_saha(hd_core::Cell& cell)
    {
        if (!std::isfinite(cell.U[hd_core::RHO]) || cell.U[hd_core::RHO] <= 0.0 ||
            !std::isfinite(cell.temperature) || cell.temperature <= 0.0)
            throw std::invalid_argument("Saha requires finite positive rho and temperature");
        if (species_table.species_active.empty() ||
            species_table.species_active.size() != static_cast<std::size_t>(hd_core::NCOMP))
            throw std::logic_error("Saha requires an initialized active species table matching NCOMP");
        validate_cell_composition(cell);

        const auto groups = build_isotope_groups(species_table);
        std::vector<double> isotope_density(groups.size());
        std::vector<double> isotope_number_density(groups.size());
        std::vector<std::vector<double>> log_S(groups.size());
        const double n_b = cell.U[hd_core::RHO] / physcon::m_u;
        if (!std::isfinite(n_b) || n_b <= 0.0)
            throw std::invalid_argument("Saha requires finite positive baryon density");
        double Y_e_max = 0.0;
        for(std::size_t a = 0; a < groups.size(); a++)
        {
            const auto& group = groups[a];

            double rho_isotope = 0.0;
            for (const int k : group.indices)
                rho_isotope += cell.U[hd_core::COMP(k)];

            isotope_density[a] = rho_isotope;
            isotope_number_density[a] =
                rho_isotope / (group.A * physcon::m_u);
            if (!std::isfinite(isotope_number_density[a]) || isotope_number_density[a] < 0.0)
                throw std::invalid_argument("Saha requires finite nonnegative isotope densities");
        }
        for(std::size_t a = 0; a<groups.size() ; a++)
        {
            auto& log_S_a = log_S[a];
            log_S_a.resize(groups[a].indices.size()-1);
            for(std::size_t j = 0; j < log_S_a.size(); j++)
            {
                const auto& lower_species = species_table.species_active[groups[a].indices[j]];
                const auto& upper_species = species_table.species_active[groups[a].indices[j+1]];
                const double chi = (upper_species.energy_eV - lower_species.energy_eV) * physcon::eV;
                log_S_a[j] = std::log(2) + 1.5 * std::log(2* physcon::pi * physcon::m_e * physcon::k_B * cell.temperature / (physcon::h * physcon::h)) + std::log(upper_species.ground_weight)
                    - std::log(lower_species.ground_weight) - chi/(physcon::k_B * cell.temperature);
                if (!std::isfinite(log_S_a[j]))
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
            return;
        }
        else
        {
            auto x_max = std::log(Y_e_max);
            auto x_high = x_max;
            auto x_step = 1.0;
            const double x_min =
                std::log(std::numeric_limits<double>::denorm_min());
            const double tolerance = 1e-8;   // Logarithmic residual, used only at the physical upper bound.
            const double x_tolerance = 1e-8;
            const double log_zero = -std::numeric_limits<double>::infinity();
            // log(exp(a) + exp(b)); -inf represents a zero contribution.
            auto log_add = [log_zero](double a, double b) -> double
            {
                if (a == log_zero) return b;
                if (b == log_zero) return a;
                return std::max(a, b) + std::log1p(std::exp(-std::abs(a-b)));
            };
            auto residual = [&](double x_trial) -> double
            {
                double log_positive = log_zero;
                double log_negative = log_zero;
                const double log_n_e = std::log(n_b) + x_trial;
                for(std::size_t a = 0; a< groups.size() ; a++)
                {
                    const auto& group = groups[a];
                    if (isotope_density[a] == 0.0)
                    {
                        for (const int k : group.indices) work.U[hd_core::COMP(k)] = 0.0;
                        continue;
                    }
                    const double log_abundance = std::log(isotope_number_density[a]) - std::log(n_b);

                    std::vector<double> log_w(group.indices.size());
                    log_w[0] = 0.0;
                    double offset = 0.0;
                    for(size_t j = 0; j < group.indices.size() - 1 ; j++)
                    {
                        log_w[j+1] = log_w[j] + log_S[a][j] - log_n_e;
                        offset = std::max(offset,log_w[j+1]);
                    }
                    double weight_sum = 0.0;
                    for(size_t j = 0; j<group.indices.size();j++)
                    {
                        auto weight = std::exp(log_w[j]-offset);
                        weight_sum += weight;
                    }
                    const double log_weight_sum = std::log(weight_sum);
                    for(size_t j = 0; j<group.indices.size();j++)
                    {
                        auto k = group.indices[j];
                        const double log_fraction = (log_w[j]-offset) - log_weight_sum;
                        auto fraction = std::exp(log_fraction);
                        const int charge = active[k].charge;
                        if (charge != 0)
                        {
                            const double log_charge = log_abundance + log_fraction + std::log(std::abs(charge));
                            if (charge > 0) log_positive = log_add(log_positive, log_charge);
                            else log_negative = log_add(log_negative, log_charge);
                        }
                        work.U[hd_core::COMP(k)] = isotope_density[a] * fraction;
                    }
                }
                // Q_positive = Q_negative + exp(x). Do not subtract ionic charges
                // to recover tiny free-electron abundances when H- is present.
                const double r = log_positive - log_add(log_negative, x_trial);
                if (!std::isfinite(r))
                    throw std::runtime_error("Saha produced a nonfinite logarithmic charge residual");
                return r;
            };
            const double r_high = residual(x_high);
            if(r_high > tolerance)
            {
                throw std::runtime_error("Saha: Wrong x_high");
            }
            if(std::abs(r_high) <= tolerance)
            {
                evaluate_cell_density(work);
                work.Y_e_free = std::exp(x_high);
                work.n_e_free = work.n_baryon * work.Y_e_free;
                work.mean_molecular_weight = 1.0 / (work.Y_Ion + work.Y_e_free);
                cell = work;
                return;
            }
            else
            {
                for(int i=1; i <= 100; i++)
                {
                    auto x_low = std::max(x_high-x_step, x_min);
                    auto r_low = residual(x_low);
                    // The new residual has a different scale. Use its sign to
                    // bracket the root, and the x interval to control accuracy.
                    if(r_low >= 0.0)
                    {
                        for(int j=1; j<=200; j++)
                        {
                            auto x_mid = (x_low+x_high) / 2;
                            auto r = residual(x_mid);
                            if(x_high - x_low <= x_tolerance)
                            {
                                evaluate_cell_density(work);
                                // Keep the solved value; the stored ionic charge
                                // difference may have lost its electron digits.
                                work.Y_e_free = std::exp(x_mid);
                                work.n_e_free = work.n_baryon * work.Y_e_free;
                                work.mean_molecular_weight = 1.0 / (work.Y_Ion + work.Y_e_free);
                                cell = work;
                                return;
                            }
                            else
                            {
                                if(r>0)         //root lies in (x_mid,x_high)
                                {
                                    x_low = x_mid;
                                }
                                else            //root lies in (x_low,x_mid)
                                {
                                    x_high = x_mid;
                                }
                            }
                        }
                        throw std::runtime_error("Saha Solve n_e: The range of root of logY_e founded, but can't find the exact root in iteration limits.");
                    }
                    else
                    {
                        if (x_low == x_min)
                        {
                            throw std::runtime_error(
                                "Saha: Cannot bracket root within representable positive Y_e range");
                        }
                        x_step *= 2;
                        x_high = x_low;
                    }
                }
                throw std::runtime_error("Saha Solve n_e: Can't find the range of Y_e");
            }
        }
    }
}
