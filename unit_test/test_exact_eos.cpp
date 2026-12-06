#include "test_support.h"
// As in test_nuclear_wave, inspect private waves without adding a public test API.
#include "hydro/riemann/exact.cpp"
#include "hydro/flux.h"
#include "microphysics/composition/species.h"
#include "microphysics/eos/eos.h"
#include "physcon/constants.h"
#include "config/config.h"
#include "time/integrator.h"
#include "user/user_api.h"
#include <filesystem>
#include <fstream>
#include <limits>
using namespace hd_core;
using hd_microphysics::Equation_of_State;
using hydro::ExactPressureMethod;
using hydro::ExactSolver;
constexpr auto rad_model = Equation_of_State::Ionized_Radiative;

Primitives make_state(double rho, double pressure, double u=0, double ion=0)
{
    Primitives w{};
    w[RHO]=rho; w[PRE]=pressure; w[VEL(0)]=u;
    if constexpr (NCOMP==2) { w[COMP(0)]=1-ion; w[COMP(1)]=ion; }
    return w;
}

void radiation_wave_checks()
{
    auto relative = [](double a, double b, double tolerance) {
        CHECK(std::isfinite(a) && std::isfinite(b));
        CHECK(std::abs(a-b) <= tolerance*std::max(std::abs(a),std::abs(b)));
    };
    for (double ratio : {1e-6, 1.0, 1e6})
    {
        const double T = 1e4/physcon::units.unit_temperature;
        const double R = physcon::R_g*1.35;
        const double pr = physcon::a_Rad*std::pow(T,4)/3.0;
        const auto initial = make_state(pr/(ratio*R*T), pr*(1.0+1.0/ratio), 0.0, 0.35);
        for (double g : {4.0/3.0, 5.0/3.0})
        {
            hydro::PressureWave reused(initial, g, rad_model, 1e-10);
            // Alternate sampling/evaluation order and revisit old pressures after
            // shocks, rarefactions, weak waves and the unchanged original state.
            int order = 0;
            for (double z : {0.1, 2.0, 0.1, 1.0, 1.0-1e-9, 1.0+1e-9,
                             1.0-2e-7, 1.0+2e-7, 100.0, 1e-6, 2.0,
                             std::nextafter(2.0,3.0)})
            {
                const double p = initial[PRE]*z;
                hydro::PressureWave fresh(initial, g, rad_model, 1e-10);
                const auto expected_state = fresh.wave_state_at_pressure(p);
                const auto expected_value = fresh.evaluate(p);
                std::pair<double,double> state, value;
                if (order++%2 == 0)
                {
                    state = reused.wave_state_at_pressure(p);
                    value = reused.evaluate(p);
                }
                else
                {
                    value = reused.evaluate(p);
                    state = reused.wave_state_at_pressure(p);
                }
                CHECK(state == expected_state && value == expected_value);
                CHECK(reused.wave_state_at_pressure(p) == state && reused.evaluate(p) == value);
                // gamma=4/3 supplies an independent analytic oracle, including
                // mixed gas/radiation pressure, for both cached outputs.
                if (g == 4.0/3.0)
                {
                    const double pressure_ratio = p/initial[PRE];
                    const double b = (g-1.0)/(g+1.0);
                    const double rho = initial[RHO]*(p <= initial[PRE]
                        ? std::pow(pressure_ratio,1.0/g)
                        : (pressure_ratio+b)/(b*pressure_ratio+1.0));
                    const double c = std::sqrt(g*p/rho);
                    relative(state.first, rho, 2e-9);
                    relative(state.second, c, 2e-9);
                    if (p <= initial[PRE])
                    {
                        const double f = 2.0*reused.sound_speed/(g-1.0)
                            *std::expm1((g-1.0)/(2*g)*std::log(pressure_ratio));
                        CHECK(std::abs(value.first-f) <= 2e-9*reused.sound_speed);
                        relative(value.second, 1.0/(rho*c), 2e-9);
                    }
                    else
                    {
                        const double root = std::sqrt(2.0/((g+1.0)*initial[RHO])
                            /(p+b*initial[PRE]));
                        CHECK(std::abs(value.first-(p-initial[PRE])*root)
                            <= 2e-9*std::max(reused.sound_speed,std::abs(value.first)));
                        relative(value.second, root*(1.0-0.5*(p-initial[PRE])
                            /(p+b*initial[PRE])), 2e-8);
                    }
                }
            }
        }

        // Prescribe the root using analytic gamma-law waves, independently of
        // both numerical pressure solvers. Check the positive bracket shortcut
        // and its fallback for a positive root below the bounded search range.
        const double g = 4.0/3.0;
        auto L = initial, Rstate = initial;
        Rstate[RHO] *= 2.0;
        Rstate[PRE] *= 2.0;
        auto analytic = [g](const hydro::PressureWave& w, double p) {
            if (p <= w.p0)
                return 2.0*w.sound_speed/(g-1.0)
                    *std::expm1((g-1.0)/(2*g)*std::log(p/w.p0));
            return (p-w.p0)*std::sqrt(2.0/((g+1.0)*w.rho0)
                /(p+(g-1.0)/(g+1.0)*w.p0));
        };
        for (double z : {0.25, 1.0, 1.5, 8.0, 1e-6})
        {
            hydro::PressureWave left(L,g,rad_model,1e-10), right(Rstate,g,rad_model,1e-10);
            const double p = z*L[PRE];
            const double fl = analytic(left,p), fr = analytic(right,p);
            Rstate[VEL(0)] = -fl-fr;
            const auto star = hydro::solve_star(L,Rstate,left,right,1e-10,256,0,
                ExactPressureMethod::SafeguardedNewton,0.0);
            CHECK(star.has_value());
            relative(star->first,p,2e-8);
            CHECK(std::abs(star->second+fl) <= 2e-8*left.sound_speed);
            CHECK(left.vacuum_value.has_value() == (z < 1.0/128.0));
            CHECK(right.vacuum_value.has_value() == (z < 1.0/128.0));
        }
        hydro::PressureWave left(L,g,rad_model,1e-10), right(Rstate,g,rad_model,1e-10);
        Rstate[VEL(0)] = 2.1*(left.sound_speed+right.sound_speed)/(g-1.0);
        CHECK(!hydro::solve_star(L,Rstate,left,right,1e-10,256,0,
            ExactPressureMethod::SafeguardedNewton,0.0));
        CHECK(left.vacuum_value.has_value() && right.vacuum_value.has_value());
    }
    std::cout << "radiation wave reuse, analytic curves, positive brackets and vacuum fallback passed\n";
}

void radiation_shock_newton_checks()
{
    // Keep the pre-optimization density bisection as an independent algorithmic
    // reference, including its compression-relative stopping condition.
    performance::configure(performance::Mode::Summary);
    std::uint64_t reference_evaluations = 0;
    for (double ratio : {1e-10, 1e-6, 1.0, 1e6, 1e10})
        for (double g : {1.1, 4.0/3.0, 5.0/3.0})
            for (double z : {1.0+2e-7, 1.0+1e-5, 1.001, 1.1, 2.0, 10.0, 1e3, 1e6})
            {
                const double T = 1e4/physcon::units.unit_temperature;
                const double R = physcon::R_g*1.35;
                const double pr0 = physcon::a_Rad*std::pow(T,4)/3.0;
                const auto initial = make_state(pr0/(ratio*R*T), pr0*(1.0+1.0/ratio), 0.0, 0.35);
                hydro::PressureWave wave(initial, g, rad_model, 1e-10);
                const double p = initial[PRE]*z, pressure_ratio = p/wave.p0;
                const double e0 = wave.e0/wave.energy_scale;
                auto H = [&](double r) {
                    ++reference_evaluations;
                    double pg, pr;
                    return wave.thermo(r, pressure_ratio, pg, pr).first-e0
                        -0.5*(pressure_ratio+1.0)*((r-1.0)/r);
                };
                double lo = 1.0, hi = 2.0;
                while (H(hi) > 0.0) hi *= 2.0;
                for (int n = 0; n < 160; ++n)
                {
                    const double trial = lo+0.5*(hi-lo);
                    if (trial == lo || trial == hi || hi-lo <= wave.inner_tolerance*(trial-1.0)) break;
                    if (H(trial) > 0.0) lo = trial; else hi = trial;
                    CHECK(n < 159);
                }
                const double reference_r = lo+0.5*(hi-lo);
                const auto state = wave.wave_state_at_pressure(p);
                const double r = state.first/wave.rho0;
                CHECK(std::abs(r-reference_r) <= 2e-11*reference_r);
                double pg, pr;
                const auto thermo = wave.thermo(r, pressure_ratio, pg, pr);
                CHECK(std::abs(H(r)) <= 2e-11*std::max(e0, thermo.first));
                CHECK(pg >= 0.0 && pr >= 0.0 && state.second > 0.0);
                const auto count = performance::counters[static_cast<std::size_t>(performance::Counter::ExactRadiationThermo)];
                const auto value = wave.evaluate(p);
                CHECK(value.first > 0.0 && value.second > 0.0);
                CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::ExactRadiationThermo)] == count);
                CHECK(wave.wave_state_at_pressure(p) == state);
            }
    const auto evaluations = performance::counters[static_cast<std::size_t>(performance::Counter::ExactShockEvaluations)];
    CHECK(evaluations < reference_evaluations*0.7);
    CHECK(performance::counters[static_cast<std::size_t>(performance::Counter::ExactShockNewtonSteps)] > 0);
    std::cout << "radiation shock evaluations: Newton=" << evaluations
              << "; reference bisection=" << reference_evaluations << '\n';
    performance::configure(performance::Mode::Off);
}

std::pair<double, double> rk4_rarefaction_reference(const hydro::PressureWave& wave, double to)
{
    auto rhs = [&](double q, const std::pair<double, double>& y) {
        const double r = std::exp(y.first), p = std::exp(q);
        double pg, pr;
        const double c2 = wave.thermo(r, p, pg, pr).second;
        return std::pair<double, double>{p/r/c2, p/r/std::sqrt(c2)};
    };
    auto rk4 = [&](double q, const std::pair<double, double>& y, double h) {
        const auto a = rhs(q, y);
        const auto b = rhs(q+0.5*h, {y.first+0.5*h*a.first, y.second+0.5*h*a.second});
        const auto c = rhs(q+0.5*h, {y.first+0.5*h*b.first, y.second+0.5*h*b.second});
        const auto d = rhs(q+h, {y.first+h*c.first, y.second+h*c.second});
        return std::pair<double, double>{y.first+h/6.0*(a.first+2*b.first+2*c.first+d.first),
                                        y.second+h/6.0*(a.second+2*b.second+2*c.second+d.second)};
    };
    double q = 0.0, h = -0.25;
    std::pair<double, double> y{0.0, 0.0};
    for (int n = 0; q > to; ++n)
    {
        CHECK(n < 50000);
        h = std::max(h, to-q);
        CHECK(q+h != q);
        const auto coarse = rk4(q, y, h), half = rk4(q, y, 0.5*h);
        const auto fine = rk4(q+0.5*h, half, 0.5*h);
        const double error = std::max(std::abs(fine.first-coarse.first),
            std::abs(fine.second-coarse.second)/std::max(1.0, std::abs(fine.second)))/15.0;
        if (error <= wave.inner_tolerance)
        {
            y = {fine.first+(fine.first-coarse.first)/15.0, fine.second+(fine.second-coarse.second)/15.0};
            q = h == to-q ? to : q+h;
        }
        const double factor = error > 0.0
            ? std::clamp(0.9*std::pow(wave.inner_tolerance/error,0.2),0.2,2.0) : 2.0;
        h = -std::min(4.0,std::abs(h)*factor);
    }
    return y;
}

void radiation_rarefaction_reference_checks()
{
    for (double ratio : {1e-6, 1.0, 1e6})
        for (double g : {1.1, 4.0/3.0, 5.0/3.0})
            for (double z : {0.9, 0.1, 1e-3, 1e-6})
            {
                const double T = 1e4/physcon::units.unit_temperature, R = physcon::R_g*1.35;
                const double pr0 = physcon::a_Rad*std::pow(T,4)/3.0;
                const auto initial = make_state(pr0/(ratio*R*T), pr0*(1.0+1.0/ratio), 0.0, 0.35);
                hydro::PressureWave wave(initial,g,rad_model,1e-10);
                const double p = wave.p0*z, q = std::log(p)-std::log(wave.p0);
                const auto ref = rk4_rarefaction_reference(wave,q);
                const auto state = wave.wave_state_at_pressure(p), value = wave.evaluate(p);
                CHECK(std::abs(std::log(state.first/wave.rho0)-ref.first) < 2e-9);
                CHECK(std::abs(value.first/wave.velocity_scale-ref.second) < 2e-9*std::max(1.0,std::abs(ref.second)));
                double pg,pr;
                const double c = wave.velocity_scale*std::sqrt(wave.thermo(std::exp(ref.first),std::exp(q),pg,pr).second);
                CHECK(std::abs(state.second-c) < 2e-9*c);
            }
    std::cout << "radiation rarefactions match the prior RK4 reference\n";
}

void flux_checks()
{
    hd_microphysics::eos_type=rad_model;
    ExactSolver solver(1e-10,256), bisect(1e-10,256,ExactPressureMethod::Bisection);
    double speed,velocity;
    for(double ratio:{1e-6,1.,1e6}) {
        double T=1e4, R=physcon::R_g*1.35, pr=physcon::a_Rad*std::pow(T,4)/3;
        double rho=pr/(ratio*R*T),p=rho*R*T+pr;
        auto w=make_state(rho,p,2e5,0.35); auto before=w;
        Cell ctx; ctx.gamma=5./3;
        auto U=ctx.to_Conserved(w,rad_model);
        for(int d=0;d<NDIM;d++) {
            auto F=solver.flux(w,w,d,ctx.gamma,ctx.gamma,speed,velocity);
            auto expected=hydro::physical_flux(w,U,d);
            for(int k=0;k<NVAR;k++) CHECK(near(F[k],expected[k],1e-10));
        }
        CHECK(w.data==before.data);
        auto other=make_state(3*rho,p,2e5,0.75);
        auto F=solver.flux(w,other,0,ctx.gamma,1.4,speed,velocity);
        auto expected=hydro::physical_flux(w,U,0);
        for(int k=0;k<NVAR;k++) CHECK(near(F[k],expected[k],1e-10));
        w[VEL(0)]=other[VEL(0)]=0;
        F=solver.flux(w,other,0,ctx.gamma,1.4,speed,velocity);
        CHECK(F[RHO]==0 && F[ENERGY]==0 && F[MOMDEN(0)]==p);
    }
    // gamma=4/3: thermal+radiation energy is exactly 3P, giving an independent
    // analytic gamma-law oracle at ANY gas/radiation pressure ratio.
    for(auto [l,r]:{std::pair{make_state(1e-10,1e4),make_state(1e-11,1e3)},
                   std::pair{make_state(1e-10,1e4,-1e7),make_state(1e-10,1e4,1e7)},
                   std::pair{make_state(1e-10,1e4),Primitives{}},
                   std::pair{Primitives{},make_state(1e-10,1e4)},
                   std::pair{make_state(1e-10,1e4,-1e8),make_state(1e-10,1e4,1e8)}}) {
        hd_microphysics::eos_type=Equation_of_State::IdealGas_Default;
        auto expected=solver.flux(l,r,0,4./3,4./3,speed,velocity);
        double expected_speed=speed,expected_velocity=velocity;
        hd_microphysics::eos_type=rad_model;
        double hint=std::numeric_limits<double>::quiet_NaN();
        auto F=solver.flux_with_pressure_hint(l,r,0,4./3,4./3,hint,speed,velocity);
        CHECK(near(speed,expected_speed,1e-9)); CHECK(near(velocity,expected_velocity,1e-9));
        for(int k=0;k<NVAR;k++) CHECK(near(F[k],expected[k],2e-8));
        auto B=bisect.flux(l,r,0,4./3,4./3,speed,velocity);
        for(int k=0;k<NVAR;k++) CHECK(near(F[k],B[k],2e-8));
    }
    // Different pressure and composition: both pressure solvers must agree.
    for(double u:{-1e8,0.,1e8}) {
        auto l=make_state(1e-10,1e4,u,0.35),r=make_state(2e-11,1e2,-u,0.8);
        auto F=solver.flux(l,r,0,5./3,1.4,speed,velocity); double a=speed,v=velocity;
        auto B=bisect.flux(l,r,0,5./3,1.4,speed,velocity);
        CHECK(near(a,speed,2e-8));CHECK(near(v,velocity,2e-8));
        for(int k=0;k<NVAR;k++) CHECK(near(F[k],B[k],1e-7));
    }
    // Frozen ionization energy changes only the advected energy, not the waves.
    auto l=make_state(1e-10,1e4,0,.35),r=make_state(2e-11,1e3,0,.35);
    hd_microphysics::eos_type=Equation_of_State::IdealGas_Mixed;
    auto M=solver.flux(l,r,0,5./3,5./3,speed,velocity);double a=speed,v=velocity;
    hd_microphysics::eos_type=Equation_of_State::Ionized;
    auto I=solver.flux(l,r,0,5./3,5./3,speed,velocity);
    CHECK(speed==a && velocity==v && M[RHO]==I[RHO]);
    const double ei=.35/physcon::m_u*hd_microphysics::species_table.species_active[1].energy_eV*physcon::eV;
    CHECK(near(I[ENERGY]-M[ENERGY],ei*M[RHO],1e-9));
    CHECK(near(I[INTERNAL_ENERGY]-M[INTERNAL_ENERGY],ei*M[RHO],1e-9));
    std::cout<<"uniform/contact, gas-law oracle, vacuum, Newton/bisection and ion-energy flux passed\n";
}
void integration_check()
{
    hd_microphysics::eos_type=rad_model;
    config::SimulationConfig cfg; cfg.reconstructor="PCM";cfg.lts_max_levels=2;
    MeshBlock initial;
    for(int d=0;d<NDIM;d++) {
        initial.nactive[d]=4;initial.nghost[d]=2;
        initial.bc_lower[d]=initial.bc_upper[d]=boundary::BoundaryCondition::Periodic;
        initial.set_linear_uniform_faces(d,0.,1.);
    }
    initial.allocate();initial.build_geometry();
    for(std::size_t flat=0;flat<initial.cells.size();flat++) {
        auto index=initial.coordinates(flat);
        bool left=index[0]<initial.nghost[0]+2;
        auto w=make_state(left?1e-10:2e-11,left?1e4:1e3,0.,left?.35:.75);
        auto& cell=initial.cells[flat];cell.gamma=5./3;
        cell.Set_Conserved_From_Primitives(w);
        hd_microphysics::refresh_thermodynamics(cell);
    }
    ExactSolver solver(1e-9,256);
    for(int method=0;method<3;++method) {
        auto mesh=initial;
        auto total=[&](const MeshBlock& m) {
            Conserved U{};
            for(auto flat:m.active_to_storage) U+=m.cells[flat].U*m.volume_cell[flat];
            return U;
        };
        auto before=total(mesh);
        // LTS RK2 additionally accepts the optional thermodynamic-reuse flag.
        double dt=method==2
            ? hd_time::advance_lts_rk2(mesh,0.,1e-10,hydro::SpatialScheme::Godunov,solver,{},cfg,{},.4,nullptr)
            : (method==0 ? hd_time::advance_euler : hd_time::advance_lts_euler)
                (mesh,0.,1e-10,hydro::SpatialScheme::Godunov,solver,{},cfg,{},.4,nullptr);
        CHECK(dt>0 && dt<=1e-10);
        auto after=total(mesh);
        for(int k:{RHO,ENERGY,COMP(0),COMP(1)})
            CHECK(std::abs((after[k]-before[k])/before[k])<2e-10);
        for(auto flat:mesh.active_to_storage) {
            mesh.cells[flat].U.validate();
            hd_microphysics::validate_cell_composition(mesh.cells[flat]);
            CHECK(mesh.cells[flat].temperature>0);
        }
    }
    std::cout<<"Euler/LTS Euler/LTS RK2 periodic radiation step conserves mass, total energy and species\n";
}
int main(int argc, char** argv)
{
    return run_test("Frozen-composition exact EoS regression", [&] {
        hd_microphysics::saha_enabled = false;
        if constexpr (NCOMP != 2)
        {
            std::cout << "Radiation tests require HD_NCOMP=2 (H I/H II); skipped\n";
            return;
        }
        CHECK(argc == 2);
        const auto directory = std::filesystem::absolute(argv[1]);
        std::filesystem::create_directories(directory);
        config::SimulationConfig cfg;
        cfg.composition_activate_file = (directory / "active.txt").string();
        std::ofstream(cfg.composition_activate_file) << "h1 0 1\n";
        hd_microphysics::initialize_species_table(cfg);
        radiation_wave_checks();
        radiation_shock_newton_checks();
        radiation_rarefaction_reference_checks();
        physcon::units.init_unitsystem_RHOLV(1e-10,1e12,1e7,1e4);
        radiation_wave_checks();
        radiation_shock_newton_checks();
        radiation_rarefaction_reference_checks();
        physcon::units.init_unitsystem_MLT(1,1,1,1);
        flux_checks();
        integration_check();
    });
}
