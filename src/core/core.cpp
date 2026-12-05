#include "cell.h"

namespace hd_core
{
void Primitives::update_internal_energy(double gamma)
{
    Cell context;
    context.gamma = gamma;
    // Reconstructed face fractions are frozen during the hydrodynamic solve.
    const auto U = context.to_Conserved(*this, hd_microphysics::eos_type, false);
    data[INTERNAL_ENERGY] = data[RHO] == 0.0 ? 0.0 : U[INTERNAL_ENERGY] / data[RHO];
}
}
