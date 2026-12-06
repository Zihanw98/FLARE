#pragma once
#include <vector>
namespace hd_core
{
    struct Cell;  // 前向声明，不需要包含 cell.h
}
namespace hd_microphysics
{
    struct SpeciesTable;
    struct IsotopeGroup
    {
        int Z;
        int A;
        std::vector<int> indices;
    };
    std::vector<IsotopeGroup> build_isotope_groups(const hd_microphysics::SpeciesTable& table);
    // Cache only active-table topology; detect table reinitialization before reuse.
    const std::vector<IsotopeGroup>& active_isotope_groups();
    // Solve ionization equilibrium at the cell's current density and temperature.
    // If the temperature is unknown, the caller supplies a trial temperature.
    // The EOS then evaluates the internal energy density and pressure from the
    // resulting equilibrium state. The caller uses these values to construct
    // the energy or pressure residual and refine the trial temperature.
    // Conserves isotope mass densities and leaves temperature/energy unchanged.
    // Y_e_free is taken from the logarithmic root, not an ill-conditioned charge
    // subtraction. A later evaluate_cell_density() recomputes the charge sum;
    // preserving the solved abundance through EOS refresh is a separate task.
    // Throws without changing cell if the root is below positive double range.
    // Optional equilibrium derivatives at fixed density/isotope totals, with
    // respect to ln(T). Ionization derivative is an energy density.
    void solve_saha(hd_core::Cell& cell, double* dYe_dlnT = nullptr,
                    double* dUion_dlnT = nullptr);

    
}
