#pragma once
// Read-only diagnostics injected into a copied integrator, never production src/.
#include <array>
namespace lts_audit {
inline long double gas_out = 0, mass_left = 0, mass_right = 0;
inline std::array<unsigned long long, 17> face_integrals{};
inline void reset() {
    gas_out = mass_left = mass_right = 0;
    face_integrals.fill(0);
}
}
