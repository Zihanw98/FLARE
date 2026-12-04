#include "saha.h"
#include "cell.h"
#include "core.h"
#include "species.h"
#include "microphysics/eos/eos.h"
#include <vector>
#include <array>
#include <set>
#include <utility>
#include "constants.h"
#include <stdexcept>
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
        const auto groups = build_isotope_groups(species_table);
        std::vector<double> isotope_density(groups.size());
        std::vector<double> isotope_number_density(groups.size());
        std::vector<std::vector<double>> log_S(groups.size());
        const double n_b = cell.U[hd_core::RHO] / physcon::m_u;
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
            
        }
        for(std::size_t a = 0; a<groups.size() ; a++)
        {
            auto& log_S_a = log_S[a];
            log_S_a.resize(groups[a].indices.size()-1);
            for(auto j = 0; j < log_S_a.size(); j++)
            {
                const auto& lower_species = species_table.species_active[groups[a].indices[j]];
                const auto& upper_species = species_table.species_active[groups[a].indices[j+1]];
                const double chi = (upper_species.energy_eV - lower_species.energy_eV) * physcon::eV;
                log_S_a[j] = std::log(2) + 1.5 * std::log(2* physcon::pi * physcon::m_e * physcon::k_B * cell.temperature / (physcon::h * physcon::h)) + std::log(upper_species.ground_weight)
                    - std::log(lower_species.ground_weight) - chi/(physcon::k_B * cell.temperature);
            }
            const auto& species_highest = species_table.species_active[groups[a].indices[groups[a].indices.size()-1]];
            Y_e_max += isotope_number_density[a] / n_b * species_highest.charge;
        }
            if(Y_e_max<0)
            {
                throw std::runtime_error("Saha: Invalid species");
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
            auto residual = [&](double x_trial) -> double
            {
                double Y_e = 0.0;
                const double log_n_e = std::log(n_b) + x_trial;
                for(std::size_t a = 0; a< groups.size() ; a++)
                {
                    const auto& group = groups[a];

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
                    
                    for(size_t j = 0; j<group.indices.size();j++)
                    {
                        auto k = group.indices[j];
                        auto weight = std::exp(log_w[j]-offset);
                        auto fraction = weight/weight_sum;
                        Y_e += isotope_number_density[a] * active[k].charge * weight/weight_sum / n_b;
                        work.U[hd_core::COMP(k)] = isotope_density[a] * fraction;
                    }
                }
                return Y_e - std::exp(x_trial);
                  
            };
            const double tolerance = 1e-8;
            const double x_tolerance = 1e-8;
            if(residual(x_high) > tolerance * Y_e_max)
            {
                throw std::runtime_error("Saha: Wrong x_high");
            }
            if(std::abs(residual(x_high)) <= tolerance * Y_e_max)
            {
                evaluate_cell_density(work);
                cell = work;
                return;
            }
            else
            {
                for(int i=1; i <= 100; i++)
                {
                    auto x_low = x_high - x_step;   
                    auto y_low = std::exp(x_low);
                    if(! y_low > 0.0)
                    {
                        throw std::runtime_error("Saha: x_low underflow");
                    }
                    auto r_low = residual(x_low);
                
                    if(r_low>=-tolerance * y_low)
                    {
                        if(r_low<=tolerance*y_low)
                        {
                            evaluate_cell_density(work);
                            cell = work;
                            return;
                        }
                        else        //Root is between x_low and x_high
                        {
                            for(int j=1;j<=200;j++)
                            {
                                auto x_mid = (x_low+x_high) / 2;
                                auto y_mid = std::exp(x_mid);
                                if(! y_mid>0.0)
                                {
                                    throw std::runtime_error("Saha: x_mid underflow");
                                }
                                auto r = residual(x_mid);
                                if(x_high - x_low <= x_tolerance)
                                {
                                    evaluate_cell_density(work);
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
                    }
                    else
                    {
                        x_step *= 2;
                        x_high = x_low;
                    }
                }
                throw std::runtime_error("Saha Solve n_e: Can't find the range of Y_e");
            }
        }
    }
}
