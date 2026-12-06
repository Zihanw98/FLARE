// Link with the unmerged CCSN case and the 27-species framework.
#include "test_support.h"
#include "config/read_mesa_profile.h"
#include "microphysics/composition/species.h"
#include "microphysics/ioniziation/saha.h"
#include "user/user_api.h"
#include "../tests/CCSN_MESA_day13/thin_shell_merge.h"
#include <filesystem>

int main(int argc,char** argv)
{
    return run_test("CCSN conservative shell merge",[&] {
        using namespace hd_core;
        using namespace hd_microphysics;
        CHECK(argc==3);
        auto cfg=config::ReadParameters(argv[1]);
        cfg.output_directory=argv[2];
        eos_type=parse_equation_of_state(cfg.equation_of_state);
        saha_enabled=true;
        initialize_species_table(cfg);
        auto hooks=hd_user::make_user_hooks();
        hooks.initialize_units(physcon::units,cfg);
        auto profile=config::read_mesa_profile(cfg.init_mesa_profile_name,
            cfg.mesa_radius_inner,cfg.mesa_radius_outer,"linear",100,100);
        auto mesh=config::build_mesh_from_mesa_profile(profile,cfg,true);
        hooks.initialize(mesh,cfg);
        CHECK(mesh.nactive[0]==2673);
        boundary::FillBoundary(mesh,0.,hooks);
        refresh_thermodynamics(mesh);
        // Nonuniform velocities exercise conversion of unresolved kinetic
        // energy into internal energy under conservative momentum averaging.
        for (int i=90;i<94;++i)
        {
            auto& cell=mesh.at_active({i});
            const double internal=cell.U.internal_energy();
            cell.U[MOMDEN(0)]=cell.U[RHO]*(i%2 ? -0.5 : 0.7);
            cell.U[ENERGY]=internal+cell.U.kinetic_energy();
            cell.U[INTERNAL_ENERGY]=internal;
        }
        const auto original=mesh;
        CHECK(ccsn::merge_thin_shells(mesh,
            (std::filesystem::path(argv[2])/"shell_merge_test.json").string())==12);
        CHECK(mesh.nactive[0]==2661);
        CHECK(mesh.at_active({0}).U.data==original.at_active({0}).U.data);
        const double interface=original.face[0][original.nghost[0]+596];
        CHECK(std::find(mesh.face[0].begin(),mesh.face[0].end(),interface)!=mesh.face[0].end());
        auto integral=[](const MeshBlock& m,int k) {
            long double sum=0;
            for (auto flat:m.active_to_storage)
                sum+=static_cast<long double>(m.volume_cell[flat])*m.cells[flat].U[k];
            return sum;
        };
        for (int k:{RHO,MOMDEN(0),ENERGY})
        {
            const auto before=integral(original,k), after=integral(mesh,k);
            CHECK(std::abs(after-before)<=1e-13L*std::max(std::abs(before),1e-100L));
        }
        for (const auto& group:active_isotope_groups())
        {
            long double before=0,after=0;
            for(int k:group.indices) {before+=integral(original,COMP(k));after+=integral(mesh,COMP(k));}
            CHECK(std::abs(after-before)<=1e-13L*std::max(std::abs(before),1e-100L));
        }
        for (auto flat:mesh.active_to_storage)
        {
            const auto& cell=mesh.cells[flat];
            double ion=0.;
            for (int k=0;k<NCOMP;++k)
            {
                const auto& sp=species_table.species_active[k];
                ion+=cell.U[COMP(k)]/(sp.A*physcon::m_u)*sp.energy_eV*physcon::eV;
            }
            CHECK(cell.U.internal_energy()-ion-physcon::a_Rad*std::pow(cell.temperature,4)>=0.);
        }
        const auto saved=mesh.at_active({0}).U.data;
        expect_throw<std::invalid_argument>([&]{ccsn::merge_thin_shells(mesh);});
        CHECK(mesh.at_active({0}).U.data==saved && mesh.nactive[0]==2661);
    });
}
