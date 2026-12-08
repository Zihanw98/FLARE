#include "test_support.h"
#include "user/user_api.h"
#include "source/source.h"
#include "time/integrator.h"
#include "hydro/riemann/riemann.h"
#include "hydro/riemann/hll.h"
#include "hydro/riemann/exact.h"
#include "physcon/constants.h"
#include <limits>

namespace
{
class ZeroFluxSolver : public hydro::RiemannSolver
{
public:
    hd_core::Conserved flux(const hd_core::Primitives&, const hd_core::Primitives&,
                           int, double, double, double& face_speed, double& face_velocity) const override
    {
        face_velocity = 0.0;
        face_speed = 0.0;
        return {};
    }
};

hd_core::MeshBlock make_mesh()
{
    hd_core::MeshBlock mesh;
    for (int d = 0; d < hd_core::NDIM; ++d)
    {
        mesh.nactive[d] = 3;
        mesh.nghost[d] = 1;
        mesh.set_linear_uniform_faces(d, 1.0, 2.0);
        mesh.bc_lower[d] = mesh.bc_upper[d] = boundary::BoundaryCondition::Periodic;
    }
    mesh.allocate();
    mesh.build_geometry();
    for (auto& cell : mesh.cells)
    {
        cell.gamma = 1.4;
        cell.U[hd_core::RHO] = 2.0;
        cell.U[hd_core::ENERGY] = 20.0;
        for (int d = 0; d < hd_core::NDIM; ++d)
            cell.U[hd_core::MOMDEN(d)] = 0.5 * (d + 1);
        cell.synchronize_dual_energy();
    }
    return mesh;
}

// Prescribe a signed mass flux independent of the cell momentum, so using rho*v for
// gravity work or applying the old work twice is detectable.
double mass_flux(const hd_core::MeshBlock& mesh, std::size_t face, bool open_outer)
{
    const auto& info = mesh.face_info[face];
    if (info.left_active == hd_core::MeshBlock::invalid_active_index) return 0.0;
    if (info.right_active == hd_core::MeshBlock::invalid_active_index)
        return open_outer ? 0.35 : 0.0;
    return (face % 2 == 0 ? 0.3 : -0.2) * (info.direction + 1);
}

double advance_with_mass_flux(hd_core::MeshBlock& mesh, hd_source::SourceTerm gravity, bool open_outer)
{
    CHECK(gravity.stage_update);
    hd_source::SourceTerm transport{"prescribed mass flux", hd_source::SourceKind::Transport, {}};
    transport.transport_flux = [open_outer](const auto& stage, std::size_t face, double, const auto&,
                                            auto& flux, auto&) {
        flux[hd_core::RHO] = mass_flux(stage, face, open_outer);
    };
    return hd_time::advance_euler(mesh, 0.0, 0.01, hydro::SpatialScheme::Godunov,
                                  ZeroFluxSolver{}, {gravity, transport}, {}, {}, 0.4);
}

void constant_face_work(bool spherical)
{
    using namespace hd_core;
    auto mesh = make_mesh();
    if (spherical) mesh.geometry = Geometry::Spherical;
    for (int d = 0; d < NDIM; ++d) mesh.face[d][mesh.nghost[d]+1] += 0.07;
    mesh.build_geometry();
    if (spherical)
    {
        mesh.bc_lower[0] = mesh.bc_upper[0] = boundary::BoundaryCondition::Reflective;
        mesh.build_topology();
    }
    const auto before = mesh;
    hd_source::ConstantGravityParams gravity{};
    for (int d = 0; d < NDIM; ++d) gravity.acceleration[d] = -0.75 * (d+1);
    const double dt = advance_with_mass_flux(mesh, hd_source::make_constant_gravity(gravity), true);
    for (std::size_t cell = 0; cell < mesh.active_count; ++cell)
    {
        const auto flat = mesh.active_to_storage[cell];
        const auto storage = mesh.coordinates(flat);
        double work = 0.0;
        for (int d = 0; d < NDIM; ++d)
        {
            const auto pair = mesh.cell_faces[cell][d];
            const auto& area = mesh.face_area[d];
            const auto [left, right] = mesh.cell_face_pos(d, storage);
            const double center = mesh.cell_volume_center(d, storage);
            const double rate_left = mass_flux(mesh, pair.lower, true) * area.at(mesh.face_info[pair.lower].storage_coordinates);
            const double rate_right = mass_flux(mesh, pair.upper, true) * area.at(mesh.face_info[pair.upper].storage_coordinates);
            work += dt * gravity.acceleration[d] * (rate_left*(center-left) + rate_right*(right-center));
            CHECK(near(mesh.cells[flat].U[MOMDEN(d)], before.cells[flat].U[MOMDEN(d)]
                       + dt * before.cells[flat].U[RHO] * gravity.acceleration[d]));
        }
        CHECK(near(mesh.cells[flat].U[ENERGY] - before.cells[flat].U[ENERGY], work / mesh.volume_cell[flat], 2e-13));
    }
}

void selected_spherical_gravity()
{
    using namespace hd_core;
    auto mesh = make_mesh();
    mesh.geometry = Geometry::Spherical;
    mesh.build_geometry();
    const auto term = hd_source::make_spherical_self_gravity({2.5, true});
    CHECK(term.func_selected);
    const auto outer = mesh.active_to_storage.back();
    const std::vector<std::size_t> selected{outer};
    std::vector<Conserved> initial(mesh.cells.size());
    for (auto& rate : initial) rate.data.fill(1.0);
    auto full = initial;
    auto local = initial;
    double limit = 0.125;
    term.func(mesh, 0.0, {}, full, limit);
    term.func_selected(mesh, 0.0, {}, local, limit, selected);
    CHECK(limit == 0.125);
    for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        CHECK(local[flat].data == (flat == outer ? full[flat].data : initial[flat].data));

    auto empty = initial;
    term.func_selected(mesh, 0.0, {}, empty, limit, {});
    for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        CHECK(empty[flat].data == initial[flat].data);

    // An unselected inner shell must still contribute to the selected shell's force.
    const auto inner = mesh.active_to_storage.front();
    const double added_density = 0.75;
    mesh.cells[inner].U[RHO] += added_density;
    auto changed = initial;
    term.func_selected(mesh, 0.0, {}, changed, limit, selected);
    const auto [left, right] = mesh.cell_face_pos(0, mesh.coordinates(outer));
    const double extra_acceleration = -3.0 * physcon::G
        * added_density * mesh.volume_cell[inner]
        / (left*left + left*right + right*right);
    CHECK(near(changed[outer][MOMDEN(0)] - local[outer][MOMDEN(0)],
               mesh.cells[outer].U[RHO] * extra_acceleration));
    CHECK(near(changed[outer][ENERGY] - local[outer][ENERGY],
               mesh.cells[outer].U[MOMDEN(0)] * extra_acceleration));
    CHECK(limit == 0.125);
}

// Independent binding-energy integral -G int M(<r) dm/r. For piecewise-constant
// density its integrand is a quartic polynomial, integrated exactly by this Gauss rule.
long double binding_energy(const hd_core::MeshBlock& mesh, hd_source::SphericalGravityParams gravity)
{
    long double enclosed = gravity.central_mass, energy = 0.0L;
    for (const auto flat : mesh.active_to_storage)
    {
        const auto [left, right] = mesh.cell_face_pos(0, mesh.coordinates(flat));
        const long double half_width = (right-left)/2;
        const long double density_factor = 4 * std::acos(-1.0L) * mesh.cells[flat].U[hd_core::RHO];
        for (int node = -1; node <= 1; ++node)
        {
            const long double r = left + half_width * (1 + node*std::sqrt(0.6L));
            long double interior = enclosed;
            if (gravity.self_gravity_enabled)
                interior += density_factor * (r-left) * (r*r+r*left+left*left)/3;
            const long double weight = (node == 0 ? 8.0L : 5.0L)/9;
            energy -= physcon::G * half_width * weight * density_factor * r * interior;
        }
        if (gravity.self_gravity_enabled)
            enclosed += mesh.cells[flat].U[hd_core::RHO] * mesh.volume_cell[flat];
    }
    return energy;
}

void spherical_energy_balance(double inner_radius, hd_source::SphericalGravityParams gravity, bool open_outer)
{
    using namespace hd_core;
    auto mesh = make_mesh();
    mesh.geometry = Geometry::Spherical;
    mesh.bc_lower[0] = mesh.bc_upper[0] = boundary::BoundaryCondition::Reflective;
    mesh.set_linear_uniform_faces(0, inner_radius, inner_radius + 1.0);
    mesh.face[0][mesh.nghost[0]+1] -= 0.1;
    mesh.build_geometry();
    mesh.build_topology();
    const auto before = mesh;
    const double dt = advance_with_mass_flux(mesh, hd_source::make_spherical_self_gravity(gravity), open_outer);
    long double gas_change = 0.0L, mean_enclosed = gravity.central_mass;
    for (const auto flat : mesh.active_to_storage)
    {
        gas_change += (mesh.cells[flat].U[ENERGY] - before.cells[flat].U[ENERGY]) * mesh.volume_cell[flat];
        if (gravity.self_gravity_enabled)
            mean_enclosed += 0.5L * (mesh.cells[flat].U[RHO] + before.cells[flat].U[RHO]) * mesh.volume_cell[flat];
        CHECK(mesh.cells[flat].dual_energy_correction == 0);
    }
    const double R = mesh.face[0][mesh.nghost[0]+mesh.nactive[0]];
    const double escaped_mass = dt * mass_flux(mesh, mesh.face_info.size()-1, open_outer) * 4 * physcon::pi * R*R;
    const double expected = escaped_mass * physcon::G * mean_enclosed / R;
    const auto potential_change = binding_energy(mesh, gravity) - binding_energy(before, gravity);
    CHECK(std::abs(potential_change) > 1e-6);
    CHECK(near(gas_change + potential_change, expected, 2e-12));
}

void closed_spherical_steps(const char* integrator, const char* name,
                            const hydro::RiemannSolver& solver, bool nonuniform)
{
    using namespace hd_core;
    MeshBlock mesh;
    mesh.geometry = Geometry::Spherical;
    mesh.nactive[0] = 24;
    mesh.nghost[0] = 1;
    mesh.bc_lower[0] = mesh.bc_upper[0] = boundary::BoundaryCondition::Reflective;
    mesh.set_linear_uniform_faces(0, 0.4, 1.4);
    if (nonuniform)
        mesh.face[0][mesh.nghost[0]+12] = mesh.face[0][mesh.nghost[0]+11] + 1.0/384;
    mesh.allocate();
    mesh.build_geometry();
    for (const auto flat : mesh.active_to_storage)
    {
        Primitives w{};
        w[RHO] = 1.0 + 0.2 * mesh.cell_center(0, mesh.coordinates(flat));
        w[PRE] = 5.0;
        mesh.cells[flat] = Cell(w, 1.4);
    }
    boundary::FillBoundary(mesh, 0.0, {});
    config::SimulationConfig cfg;
    cfg.reconstructor = "PCM";
    cfg.gravity_type = 1;
    cfg.spherical_gravity_enabled = cfg.spherical_self_gravity_enabled = true;
    cfg.spherical_central_mass = 2.5;
    cfg.time_integrator = integrator;
    const auto method = hd_time::parse_time_integrator(cfg.time_integrator);
    cfg.lts_max_levels = 5;
    const auto sources = hd_source::make_sources(cfg, mesh, {});
    const auto initial = mesh;
    double time = 0.0, next = std::numeric_limits<double>::infinity();
    for (int step = 0; step < 32; ++step)
        time += hd_time::advance_one_step(mesh, time, 0.001, method,
            hydro::SpatialScheme::Godunov, solver, sources, cfg, {}, cfg.cfl, next);
    long double gas_change = 0.0L, mass_change = 0.0L;
    for (const auto flat : mesh.active_to_storage)
    {
        const auto diff = mesh.cells[flat].U - initial.cells[flat].U;
        mass_change += diff[RHO] * mesh.volume_cell[flat];
        gas_change += diff[ENERGY] * mesh.volume_cell[flat];
        CHECK(mesh.cells[flat].dual_energy_correction == 0);
    }
    const hd_source::SphericalGravityParams gravity{cfg.spherical_central_mass, true};
    const auto residual = gas_change + binding_energy(mesh, gravity) - binding_energy(initial, gravity);
    CHECK(std::abs(gas_change) > 1e-3);
    CHECK(std::abs(mass_change) < 1e-12);
    CHECK(std::abs(residual) < 2e-12);
    std::cout << "Closed spherical " << cfg.time_integrator << '/' << name
              << (nonuniform ? " nonuniform" : " uniform") << ": gas change=" << gas_change
              << ", gas + potential residual=" << residual << '\n';
}

void heating_tests()
{
    config::SimulationConfig cfg;
    auto mesh = make_mesh();
    cfg.heating_rate = 5.0;
    CHECK(hd_source::make_sources(cfg, mesh, {}).empty()); // Disabled by default.
    cfg.constant_heating_enabled = true;
    const auto sources = hd_source::make_sources(cfg, mesh, {});
    CHECK(sources.size() == 1 && sources[0].name == "constant_heating");
    CHECK(sources[0].kind == hd_source::SourceKind::Thermal);
    cfg.heating_rate = 500.0; // The source must retain its captured rate of 5.
    const auto cold = mesh.flat_index(hd_core::Index{}, true);
    std::vector<bool> active(mesh.cells.size(), true);
    for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
    {
        const auto index = mesh.coordinates_active(flat);
        for (int d = 0; d < hd_core::NDIM; ++d)
            active[flat] = active[flat] && index[d] >= 0 && index[d] < mesh.nactive[d];
        if (!active[flat])
        {
            // Uninitialized ghosts must neither be heated nor restrict dt.
            mesh.cells[flat].U.data.fill(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        hd_core::Primitives state{};
        state[hd_core::RHO] = 2.0;
        state[hd_core::PRE] = flat == cold ? 0.4 : 4.0;
        state[hd_core::VEL(0)] = 3.0; // Kinetic energy must not inflate the timescale.
        mesh.cells[flat] = hd_core::Cell(state, 1.4);
    }
    std::vector<hd_core::Conserved> rhs(mesh.cells.size());
    for (auto& value : rhs) value.data.fill(7.0);
    double limit = std::numeric_limits<double>::infinity();
    sources[0].func(mesh, 0.0, cfg, rhs, limit);
    CHECK(near(limit, 0.01)); // 0.1 * (0.4 / 0.4) / (2 * 5).
    for (std::size_t flat = 0; flat < rhs.size(); ++flat)
        for (int k = 0; k < hd_core::NVAR; ++k)
            CHECK(near(rhs[flat][k], 7.0 + (active[flat] && (k == hd_core::ENERGY || k == hd_core::INTERNAL_ENERGY) ? 10.0 : 0.0)));

    // The cold cell limits heating even when only a different cell is selected.
    CHECK(sources[0].func_selected);
    const auto selected = mesh.active_to_storage.back();
    CHECK(selected != cold);
    std::vector<hd_core::Conserved> selected_rhs(mesh.cells.size());
    for (auto& value : selected_rhs) value.data.fill(7.0);
    double selected_limit = std::numeric_limits<double>::infinity();
    sources[0].func_selected(mesh, 0.0, cfg, selected_rhs, selected_limit, {selected});
    CHECK(near(selected_limit, 0.01));
    CHECK(selected_rhs[selected].data == rhs[selected].data);

    limit = 0.001;
    sources[0].func(mesh, 0.0, cfg, rhs, limit);
    CHECK(limit == 0.001); // Never loosen a tighter existing bound.
    const auto before = rhs;
    hd_source::make_constant_heating(0.0).func(mesh, 0.0, cfg, rhs, limit);
    CHECK(limit == 0.001);
    for (std::size_t flat = 0; flat < rhs.size(); ++flat)
        CHECK(rhs[flat].data == before[flat].data);

    for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
        if (active[flat]) mesh.cells[flat].U = {}; // Vacuum: no 0/0 timestep.
    limit = std::numeric_limits<double>::infinity();
    sources[0].func(mesh, 0.0, cfg, rhs, limit);
    CHECK(std::isinf(limit));
    for (std::size_t flat = 0; flat < rhs.size(); ++flat)
        CHECK(rhs[flat].data == before[flat].data);
    for (double bad : {-1.0, std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()})
        expect_throw<std::invalid_argument>([&] { hd_source::make_constant_heating(bad); });

    // With zero hydrodynamic wave speed, the heating timescale selects the step.
    ZeroFluxSolver solver;
    const hd_source::SourceList heating{hd_source::make_constant_heating(50.0)};
    for (auto method : {hd_time::TimeIntegrator::Euler, hd_time::TimeIntegrator::RK2})
    {
        auto trial = make_mesh();
        const auto initial = trial.at_active(hd_core::Index{}).U;
        double kinetic = 0.0;
        for (int d = 0; d < hd_core::NDIM; ++d)
            kinetic += 0.5 * initial[hd_core::MOMDEN(d)] * initial[hd_core::MOMDEN(d)]
                / initial[hd_core::RHO];
        const double expected_dt = 0.1 * (20.0 - kinetic) / 100.0;
        double next = std::numeric_limits<double>::infinity();
        const double dt = hd_time::advance_one_step(trial, 0.0, 1.0, method,
            hydro::SpatialScheme::Godunov, solver, heating, cfg, {}, cfg.cfl, next);
        CHECK(near(dt, expected_dt));
        for (const auto& cell : trial.cells)
            for (int k = 0; k < hd_core::NVAR; ++k)
                CHECK(near(cell.U[k], initial[k] + ((k == hd_core::ENERGY || k == hd_core::INTERNAL_ENERGY) ? 100.0 * dt : 0.0)));
    }
}
}

// Exercise configuration-based selection, not just the gravity factories.
void gravity_selection()
{
    using namespace hd_core;
    auto mesh = make_mesh();
    config::SimulationConfig cfg;
    cfg.constant_gravity_enabled = true;
    cfg.gravity.fill(-0.5);
    CHECK(cfg.gravity_type == 0);
    for (int type : {0, 1})
    {
        cfg.gravity_type = type;
        auto sources = hd_source::make_sources(cfg, mesh, {});
        CHECK(static_cast<bool>(sources[0].stage_update) == (type == 1));
        auto trial = mesh;
        const double dt = hd_time::advance_euler(trial, 0, 0.01,
            hydro::SpatialScheme::Godunov, ZeroFluxSolver{}, sources, cfg, {}, cfg.cfl);
        double old_work = 0;
        for (int d = 0; d < NDIM; ++d)
            old_work += dt * mesh.cells[0].U[MOMDEN(d)] * cfg.gravity[d];
        for (auto flat : trial.active_to_storage)
        {
            CHECK(near(trial.cells[flat].U[ENERGY], 20 + (type == 0 ? old_work : 0)));
            for (int d = 0; d < NDIM; ++d)
                CHECK(near(trial.cells[flat].U[MOMDEN(d)],
                    mesh.cells[flat].U[MOMDEN(d)] + dt * 2 * cfg.gravity[d]));
        }
    }
    for (const char* method : {"rk2", "lts_euler", "lts_rk2", "implicit"})
    {
        cfg.time_integrator = method;
        cfg.gravity_type = 0;
        CHECK(!hd_source::make_sources(cfg, mesh, {})[0].stage_update);
        cfg.gravity_type = 1;
        if (cfg.time_integrator == "implicit")
            expect_throw<std::invalid_argument>([&] { hd_source::make_sources(cfg, mesh, {}); });
        else
            CHECK(hd_source::make_sources(cfg, mesh, {})[0].stage_update);
    }
    cfg.time_integrator = "Euler";
    CHECK(hd_source::make_sources(cfg, mesh, {})[0].stage_update);
    cfg.gravity_type = 2;
    expect_throw<std::invalid_argument>([&] { hd_source::make_sources(cfg, mesh, {}); });

    // Disabling built-in gravity corrections must preserve unrelated user callbacks.
    cfg.gravity_type = 0;
    hd_user::UserHooks hooks;
    hooks.register_sources = [](const auto&, const auto&, auto& sources) {
        auto custom = hd_source::make_constant_heating(0);
        custom.stage_update = [](const auto& initial, const auto&, const auto&, const auto&,
                                 const auto&, const auto&, double, const auto&, auto& delta) {
            for (auto flat : initial.active_to_storage) delta[flat][ENERGY] += 0.125;
        };
        sources.push_back(custom);
    };
    cfg.gravity.fill(0);
    auto sources = hd_source::make_sources(cfg, mesh, hooks);
    CHECK(!sources[0].stage_update && sources[1].stage_update);
    auto trial = mesh;
    hd_time::advance_euler(trial, 0, 0.01, hydro::SpatialScheme::Godunov,
        ZeroFluxSolver{}, sources, cfg, hooks, cfg.cfl);
    for (auto flat : trial.active_to_storage) CHECK(near(trial.cells[flat].U[ENERGY], 20.125));

    if constexpr (NDIM == 1)
    {
        mesh.geometry = Geometry::Spherical;
        mesh.build_geometry();
        cfg.constant_gravity_enabled = false;
        cfg.spherical_gravity_enabled = cfg.spherical_self_gravity_enabled = true;
        for (int type : {0, 1})
        {
            cfg.gravity_type = type;
            const auto spherical = hd_source::make_sources(cfg, mesh, {});
            CHECK(spherical.back().name == "spherical_gravity");
            CHECK(static_cast<bool>(spherical.back().stage_update) == (type == 1));
        }
    }
}

int main()
{
    return run_test("source parameters, built-ins and time integration", [] {
        heating_tests();
        constant_face_work(false);
        if constexpr (hd_core::NDIM == 1)
        {
            constant_face_work(true);
            const double original_G = physcon::G;
            physcon::G = 1.0;
            selected_spherical_gravity();
            spherical_energy_balance(0.0, {2.5, false}, false);
            spherical_energy_balance(0.0, {0.0, true}, false);
            spherical_energy_balance(0.4, {2.5, true}, false);
            spherical_energy_balance(0.4, {2.5, true}, true);
            for (const char* method : {"euler", "rk2", "lts_euler", "lts_rk2"})
                for (bool nonuniform : {false, true})
                {
                    closed_spherical_steps(method, "HLL", hydro::HLLSolver{}, nonuniform);
                    closed_spherical_steps(method, "Exact", hydro::ExactSolver{}, nonuniform);
                }
            physcon::G = original_G;
        }
        gravity_selection();
        auto mesh = make_mesh();
        config::SimulationConfig cfg;
        hd_user::UserHooks hooks;
        CHECK(hd_source::make_sources(cfg, mesh, hooks).empty());

        // The list owns its parameters after the input configuration dies.
        auto sources = [&] {
            config::SimulationConfig local;
            local.constant_gravity_enabled = true;
            for (int d = 0; d < hd_core::NDIM; ++d)
                local.gravity[d] = -0.25 * (d + 1);
            return hd_source::make_sources(local, mesh, hooks);
        }();
        CHECK(sources.size() == 1 && sources[0].name == "constant_gravity");
        CHECK(sources[0].kind == hd_source::SourceKind::Force);
        CHECK(!sources[0].stage_update);
        cfg.gravity.fill(100.0); // Per-call config cannot replace owned parameters.
        std::vector<hd_core::Conserved> rhs(mesh.cells.size());
        for (auto& value : rhs) value.data.fill(1.0);
        double limit = 0.125;
        sources[0].func(mesh, 0.0, cfg, rhs, limit);
        CHECK(limit == 0.125);
        double energy_rate = 0.0, g_squared = 0.0;
        for (int d = 0; d < hd_core::NDIM; ++d)
        {
            const double g = -0.25 * (d + 1);
            energy_rate += 0.5 * (d + 1) * g;
            g_squared += g * g;
        }
        for (const auto& value : rhs)
        {
            CHECK(value[hd_core::RHO] == 1.0);
            CHECK(near(value[hd_core::ENERGY], 1.0 + energy_rate));
            for (int d = 0; d < hd_core::NDIM; ++d)
                CHECK(near(value[hd_core::MOMDEN(d)], 1.0 - 0.5 * (d + 1)));
        }

        // Instances keep independent values, including after copying a list.
        auto copied = sources;
        hd_source::ConstantGravityParams params;
        params.acceleration.fill(0.75);
        copied.push_back(hd_source::make_constant_gravity(params));
        params.acceleration.fill(50.0);
        rhs.assign(mesh.cells.size(), {});
        for (const auto& term : copied) term.func(mesh, 0.0, cfg, rhs, limit);
        for (int d = 0; d < hd_core::NDIM; ++d)
            CHECK(near(rhs[0][hd_core::MOMDEN(d)], 1.5 - 0.5 * (d + 1)));

        // Legacy Euler and RK2 use the cell work at their respective stages.
        ZeroFluxSolver solver;
        for (auto integrator : {hd_time::TimeIntegrator::Euler, hd_time::TimeIntegrator::RK2})
        {
            auto trial = mesh;
            double next = std::numeric_limits<double>::infinity();
            const double dt = hd_time::advance_one_step(trial, 0.0, 0.01, integrator,
                hydro::SpatialScheme::Godunov, solver, sources, cfg, hooks, cfg.cfl, next);
            CHECK(near(dt, 0.01));
            const double work = integrator == hd_time::TimeIntegrator::RK2
                ? energy_rate * dt + g_squared * dt * dt : energy_rate * dt;
            for (const auto& cell : trial.cells)
            {
                CHECK(near(cell.U[hd_core::ENERGY], 20.0 + work));
                for (int d = 0; d < hd_core::NDIM; ++d)
                    CHECK(near(cell.U[hd_core::MOMDEN(d)], (0.5 - 0.5 * dt) * (d + 1)));
            }
        }

        // Custom capture: stage-time-dependent rates and an independent timestep cap.
        const auto custom = [] {
            const std::vector<double> coefficients{2.0, 3.0};
            return hd_source::SourceTerm{"custom", hd_source::SourceKind::Thermal,
                [coefficients](const auto&, double time, const auto&, auto& rates, double& cap) {
                    for (auto& value : rates)
                        value[hd_core::ENERGY] += coefficients[0] + coefficients[1] * time;
                    cap = std::min(cap, 0.05);
                }};
        }();
        double wave_rate, source_limit;
        const auto result = hd_time::evaluate_RHS(mesh, 2.0, hydro::SpatialScheme::Godunov,
            {custom}, solver, cfg, cfg.cfl, wave_rate, source_limit);
        CHECK(near(result.first, 0.05) && near(source_limit, 0.05));
        CHECK(near(result.second[0][hd_core::ENERGY], 8.0));
        expect_throw<std::invalid_argument>([&] {
            hd_time::evaluate_RHS(mesh, 0.0, hydro::SpatialScheme::Godunov,
                {{"empty", hd_source::SourceKind::General, {}}}, solver, cfg,
                cfg.cfl, wave_rate, source_limit);
        });

        // One user hook can append multiple parameter-owning sources after built-ins.
        auto user_cfg = cfg;
        user_cfg.constant_gravity_enabled = true;
        user_cfg.gravity.fill(0.0);
        hd_user::UserHooks user_hooks;
        user_hooks.register_sources = [](const config::SimulationConfig& input,
                                        const hd_core::MeshBlock& input_mesh,
                                        hd_source::SourceList& registered) {
            CHECK(input.constant_gravity_enabled);
            CHECK(input_mesh.geometry == hd_core::Geometry::Cartesian);
            CHECK(registered.size() == 1 && registered[0].name == "constant_gravity");
            for (double heating : {2.0, 3.0})
                registered.push_back({"user_heating", hd_source::SourceKind::Thermal,
                    [heating](const auto&, double, const auto&, auto& rates, double& cap) {
                        for (auto& value : rates) value[hd_core::ENERGY] += heating;
                        cap = std::min(cap, 0.05);
                    }});
        };
        const auto registered = hd_source::make_sources(user_cfg, mesh, user_hooks);
        CHECK(registered.size() == 3);
        const auto user_result = hd_time::evaluate_RHS(mesh, 0.0,
            hydro::SpatialScheme::Godunov, registered, solver, user_cfg,
            user_cfg.cfl, wave_rate, source_limit);
        CHECK(near(user_result.first, 0.05));
        for (const auto& value : user_result.second)
            CHECK(near(value[hd_core::ENERGY], 5.0));

        // Geometry supports spherical 1D. A different stage mesh must supply pressure.
        if constexpr (hd_core::NDIM == 1)
        {
            mesh.geometry = hd_core::Geometry::Spherical;
            mesh.build_geometry();
            auto geometric = hd_source::make_sources(cfg, mesh, hooks);
            CHECK(geometric.size() == 1 && geometric[0].name == "geometric");
            cfg.constant_gravity_enabled = true;
            auto both = hd_source::make_sources(cfg, mesh, hooks);
            CHECK(both.size() == 2 && both[0].name == "constant_gravity"
                  && both[1].name == "geometric");
            auto stage = mesh;
            for (auto& cell : stage.cells)
            {
                cell.U[hd_core::MOMDEN(0)] = 0.0;
                cell.U[hd_core::ENERGY] = 12.5; // p = 5.
            }
            rhs.assign(stage.cells.size(), {});
            geometric[0].func(stage, 0.0, cfg, rhs, limit);
            CHECK(limit == 0.125);
            for (std::size_t i = 0; i < stage.cells.size(); ++i)
            {
                const int x = stage.coordinates(i)[0];
                const bool active = x >= stage.nghost[0]
                    && x < stage.nghost[0] + stage.nactive[0];
                const double left = stage.face[0][x], right = stage.face[0][x + 1];
                const double expected = active ? 15.0 * (right * right - left * left)
                    / (right * right * right - left * left * left) : 0.0;
                CHECK(near(rhs[i][hd_core::MOMDEN(0)], expected));
                CHECK(rhs[i][hd_core::RHO] == 0.0 && rhs[i][hd_core::ENERGY] == 0.0);
            }
        }
    });
}
