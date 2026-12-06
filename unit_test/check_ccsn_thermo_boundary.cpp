// Link with CCSN_MESA_day13/user_problem.cpp and the 27-species framework.
#include "config/config.h"
#include "core/mesh.h"
#include "microphysics/composition/species.h"
#include "microphysics/eos/eos.h"
#include "physcon/constants.h"
#include "user/user_api.h"
#include "utils/performance.h"
#include "test_support.h"

int main(int argc, char** argv)
{
    return run_test("CCSN boundary thermodynamic reuse", [&] {
        CHECK(argc == 2);
        using namespace hd_core;
        using namespace hd_microphysics;
        auto cfg = config::ReadParameters(argv[1]);
        initialize_species_table(cfg);
        eos_type = Equation_of_State::Ionized_Radiative;
        saha_enabled = true;
        physcon::units.init_unitsystem_MLT(1.0, 1.0, 1.0, 1.0);
        const auto hooks = hd_user::make_user_hooks();
        int hydrogen = -1, helium = -1;
        for (int k = 0; k < NCOMP; ++k)
        {
            const auto& s = species_table.species_active[k];
            if (s.Z == 1 && s.A == 1 && s.charge == 0) hydrogen = k;
            if (s.Z == 2 && s.A == 4 && s.charge == 0) helium = k;
        }
        CHECK(hydrogen >= 0 && helium >= 0);
        const auto close = [](double a, double b) {
            CHECK(std::abs(a-b) <= 2e-6 * std::max({std::abs(a), std::abs(b), 1e-100}));
        };
        for (double temperature : {300.0, 7e3, 1e8})
        for (double velocity : {-1e10, -2e5, 2e5, 1e10})
        {
            MeshBlock mesh;
            mesh.nactive[0] = 4;
            mesh.nghost[0] = 2;
            mesh.bc_lower[0] = boundary::BoundaryCondition::Reflective;
            mesh.bc_upper[0] = boundary::BoundaryCondition::User;
            mesh.set_linear_uniform_faces(0, 1e10, 2e10);
            mesh.allocate();
            mesh.build_geometry();
            Cell donor;
            donor.gamma = 5.0/3.0;
            donor.U[RHO] = 1e-10;
            donor.U[COMP(hydrogen)] = 0.7*donor.U[RHO];
            donor.U[COMP(helium)] = 0.3*donor.U[RHO];
            donor.U[MOMDEN(0)] = donor.U[RHO]*velocity;
            donor.temperature = temperature;
            double pressure = 0.0;
            evaluate_eos(donor, EoSInput::RhoT, eos_type, pressure);
            donor.U[INTERNAL_ENERGY] *= 1.01;
            donor.U[ENERGY] = donor.U[INTERNAL_ENERGY] + donor.U.kinetic_energy();
            donor.temperature *= 1.1; // Predicted donor caches are deliberately stale.
            donor.dual_energy_correction = 7.0;
            for (auto& cell : mesh.cells) cell = donor;
            auto expected = donor;
            refresh_thermodynamics(expected);
            const double target_internal = expected.U.internal_energy();
            auto primitive = donor.Get_Primitives();
            primitive[VEL(0)] = std::max(0.0, primitive[VEL(0)]);
            const Cell legacy(primitive, donor.gamma);

            performance::configure(performance::Mode::Summary);
            hooks.userbc(mesh, 0.0, 0, boundary::BoundarySide::Upper);
            CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::EosSahaSolves)] == 1);
            performance::configure(performance::Mode::Off);
            const int end = mesh.nghost[0] + mesh.nactive[0];
            CHECK(mesh.at({end-1}).U.data == donor.U.data);
            CHECK(mesh.at({end-1}).temperature == donor.temperature);
            for (int i = end; i < mesh.ntotal(0); ++i)
            {
                const auto& ghost = mesh.at({i});
                CHECK(ghost.U.data == mesh.at({end}).U.data);
                CHECK(ghost.temperature == expected.temperature);
                CHECK(ghost.Y_e_free == expected.Y_e_free);
                CHECK(ghost.U[MOMDEN(0)] == std::max(0.0, donor.U[MOMDEN(0)]));
                CHECK(ghost.U[INTERNAL_ENERGY] == target_internal);
                CHECK(ghost.U[ENERGY] == target_internal + ghost.U.kinetic_energy());
                CHECK(ghost.dual_energy_correction == 0.0);
                close(ghost.Get_Pressure_From_Updated_State(), legacy.Get_Pressure_From_Updated_State());
                validate_cell_composition(ghost);
                double ion = 0.0;
                for (int k = 0; k < NCOMP; ++k)
                {
                    const auto& s = species_table.species_active[k];
                    ion += ghost.U[COMP(k)]/(s.A*physcon::m_u)*s.energy_eV*physcon::eV;
                }
                CHECK(ghost.U.internal_energy()-ion-physcon::a_Rad*std::pow(ghost.temperature,4) >= 0.0);
            }
        }
    });
}
