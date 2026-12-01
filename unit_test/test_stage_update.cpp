#include "test_support.h"
#include "time/integrator.h"
#include "hydro/riemann/riemann.h"
#include "user/user_api.h"
#include <limits>

namespace
{
using namespace hd_core;
using hd_time::TimeIntegrator;
constexpr double infinity = std::numeric_limits<double>::infinity();

// Separate prescribed transport from the wave speed that selects LTS levels.
class ZeroFlux : public hydro::RiemannSolver
{
public:
    double speed = 1.0;
    Conserved flux(const Primitives&, const Primitives&, int, double, double,
                   double& wave, double& velocity) const override
    { wave = speed; velocity = 0.0; return {}; }
    Conserved flux_with_pressure_hint(const Primitives& left, const Primitives& right,
                   int d, double gl, double gr, double& hint,
                   double& wave, double& velocity) const override
    {
        hint = 1.0 + left[RHO];
        return flux(left, right, d, gl, gr, wave, velocity);
    }
};

MeshBlock make_mesh(int direction)
{
    MeshBlock mesh;
    for (int d = 0; d < NDIM; ++d)
    {
        mesh.nactive[d] = d == direction ? 24 : 2;
        mesh.nghost[d] = 2;
        mesh.bc_lower[d] = mesh.bc_upper[d] = boundary::BoundaryCondition::Periodic;
        mesh.set_linear_uniform_faces(d, 1.0, d == direction ? 3.4 : 2.0);
    }
    // Narrow cell in the interior, unchanged boundary widths and periodic ghosts.
    mesh.face[direction][mesh.nghost[direction]+12] =
        mesh.face[direction][mesh.nghost[direction]+11] + 0.00625;
    mesh.allocate();
    mesh.build_geometry();
    for (auto& cell : mesh.cells)
    {
        Primitives w{};
        w[RHO] = 1.0;
        w[PRE] = 8.0;
        cell = Cell(w, 1.4);
    }
    boundary::FillBoundary(mesh, 0.0, {});
    return mesh;
}

double advance(MeshBlock& mesh, TimeIntegrator method, double time, double cap,
               const ZeroFlux& solver, const hd_source::SourceList& sources,
               config::SimulationConfig cfg, hydro::StarPressureCache* hints = nullptr)
{
    double next = infinity;
    return hd_time::advance_one_step(mesh, time, cap, method, hydro::SpatialScheme::Godunov,
        solver, sources, cfg, {}, 0.2, next, hints);
}

void same(const MeshBlock& a, const MeshBlock& b)
{
    for (std::size_t i = 0; i < a.cells.size(); ++i)
    {
        CHECK(a.cells[i].U.data == b.cells[i].U.data);
        CHECK(a.cells[i].dual_energy_correction == b.cells[i].dual_energy_correction);
    }
}

void mass_and_retry(TimeIntegrator method, int direction, const char* reconstruction)
{
    auto mesh = make_mesh(direction);
    const auto initial = mesh;
    config::SimulationConfig cfg;
    cfg.reconstructor = reconstruction;
    cfg.lts_max_levels = 6; // Leave room for transverse CFL rates in 2D/3D.
    ZeroFlux solver;
    if (method == TimeIntegrator::RK2) solver.speed = 0.0;
    hd_source::ConstantGravityParams params{};
    for (int d = 0; d < NDIM; ++d) params.acceleration[d] = -0.1 * (d+1);
    auto gravity = hd_source::make_constant_gravity(params);
    const auto original_callback = gravity.stage_update;
    int calls = 0, rejected = 0;
    double reject_above = infinity;
    std::vector<double> expected_energy(mesh.cells.size());
    gravity.stage_update = [&](const auto& start, const auto& candidate, const auto& stages,
        const auto& times, const auto& weights, const auto& mass, double dt,
        const auto& config, auto& delta) {
        try {
            ++calls;
            if (method == TimeIntegrator::LTSEuler)
            {
                CHECK(stages.size() == 1 && weights[0] == 1.0 && times[0] == 0.0);
                CHECK(stages[0] == &start);
            }
            std::array<FaceField<double>, NDIM> fields;
            for (int d = 0; d < NDIM; ++d)
            {
                auto shape = start.nactive;
                ++shape[d];
                fields[d].allocate(shape);
                CHECK(mass[d].shape == shape);
                CHECK(fields[d].faces.size() == mass[d].faces.size());
                fields[d].faces = mass[d].faces;
                for (std::size_t f = 0; f < mass[d].faces.size(); ++f)
                {
                    auto index = fields[d].coordinates(f);
                    if (index[d] != 0) continue;
                    index[d] = start.nactive[d];
                    CHECK(mass[d].faces[f] != 0.0);
                    CHECK(mass[d].faces[f] == fields[d].at(index));
                }
            }
            for (const auto flat : start.active_to_storage)
            {
                const auto local = start.coordinates_active(flat);
                const auto storage = start.coordinates(flat);
                double balance = 0.0, work = 0.0;
                for (int d = 0; d < NDIM; ++d)
                {
                    auto upper = local;
                    ++upper[d];
                    const double ml = fields[d].at(local), mr = fields[d].at(upper);
                    balance += ml - mr;
                    const auto [left, right] = start.cell_face_pos(d, storage);
                    const double center = start.cell_volume_center(d, storage);
                    work += params.acceleration[d] * (ml * (center-left) + mr * (right-center));
                }
                CHECK(near((candidate.cells[flat].U[RHO]-start.cells[flat].U[RHO])
                           * start.volume_cell[flat], balance, 2e-14));
                expected_energy[flat] = start.cells[flat].U[ENERGY] + work/start.volume_cell[flat];
            }
            original_callback(start, candidate, stages, times, weights, mass, dt, config, delta);
        } catch (const std::runtime_error& error) {
            // Assertion failures must escape the integrator's physical-state retry.
            throw std::logic_error(error.what());
        }
        if (dt > reject_above && (method == TimeIntegrator::LTSEuler || stages.size() == 2))
        {
            ++rejected;
            throw std::runtime_error("injected stage rejection");
        }
    };
    std::vector<int> face_calls(mesh.face_info.size());
    hd_source::SourceTerm transport{"mass", hd_source::SourceKind::Transport, {}};
    transport.transport_flux = [&](const auto&, std::size_t face, double time,
                                  const auto&, auto& flux, auto&) {
        ++face_calls[face];
        flux[RHO] = (face % 2 ? -0.001 : 0.002) * (1.0 + 2.0*time);
    };
    const hd_source::SourceList sources{gravity, transport};
    hydro::StarPressureCache hints;
    CHECK(near(advance(mesh, method, 0.0, 0.02, solver, sources, cfg, &hints), 0.02));
    for (const auto flat : mesh.active_to_storage)
    {
        CHECK(near(mesh.cells[flat].U[ENERGY], expected_energy[flat], 2e-13));
        CHECK(mesh.cells[flat].dual_energy_correction == 0.0);
    }
    CHECK(calls == (method == TimeIntegrator::RK2 ? 2 : 1));
    if (method == TimeIntegrator::LTSEuler)
    {
        int low = 1000000, high = 0;
        for (std::size_t face = 0; face < mesh.face_info.size(); ++face)
            if (mesh.face_info[face].direction == direction)
            {
                low = std::min(low, face_calls[face]);
                high = std::max(high, face_calls[face]);
            }
        CHECK(high > 2*low); // Real asynchronous work, not an all-finest-grid run.
        std::cout << "LTS axis " << direction << ' ' << reconstruction
                  << ": face evaluations " << low << ".." << high << '\n';
    }

    // Reject a completed macro-step/final RK2 stage, then compare to a clean half step.
    mesh = initial;
    hints.clear();
    reject_above = 0.01;
    CHECK(near(advance(mesh, method, 0.0, 0.02, solver, sources, cfg, &hints), 0.01));
    CHECK(rejected == 1);
    auto reference = initial;
    hydro::StarPressureCache reference_hints;
    reject_above = infinity;
    CHECK(near(advance(reference, method, 0.0, 0.01, solver, sources, cfg, &reference_hints), 0.01));
    same(mesh, reference);
    CHECK(hints == reference_hints);

    // Exhaustion must not publish the candidate or its updated pressure cache.
    const auto saved = mesh;
    const auto saved_hints = hints;
    cfg.integrator_retry_max = 0;
    reject_above = 0.0;
    expect_throw<std::runtime_error>([&] {
        advance(mesh, method, 0.0, 0.01, solver, sources, cfg, &hints);
    });
    same(mesh, saved);
    CHECK(hints == saved_hints);
}

double rk2_ode(int steps)
{
    auto mesh = make_mesh(0);
    ZeroFlux solver;
    solver.speed = 0.0;
    // Ordinary E'=E plus stage E'=E gives E'=2E. Predictor correction must
    // enter RHS1, but must not be added twice in the final combination.
    hd_source::SourceTerm source{"growth", hd_source::SourceKind::General,
        [](const auto& state, double, const auto&, auto& rhs, double&) {
            for (const auto flat : state.active_to_storage)
                rhs[flat][ENERGY] += state.cells[flat].U[ENERGY];
        }};
    source.stage_update = [](const auto&, const auto& candidate, const auto& stages,
        const auto& times, const auto& weights, const auto&, double dt, const auto&, auto& delta) {
        CHECK(stages.size() == 1 || stages.size() == 2);
        if (stages.size() == 2)
        {
            CHECK(weights[0] == 0.5 && weights[1] == 0.5);
            CHECK(near(times[1]-times[0], dt));
        }
        for (const auto flat : candidate.active_to_storage)
            for (std::size_t s = 0; s < stages.size(); ++s)
                delta[flat][ENERGY] += dt * weights[s] * stages[s]->cells[flat].U[ENERGY];
    };
    const double e0 = mesh.cells[mesh.active_to_storage[0]].U[ENERGY];
    const double dt = 0.2/steps;
    for (int step = 0; step < steps; ++step)
        CHECK(near(advance(mesh, TimeIntegrator::RK2, step*dt, dt, solver, {source}, {}), dt));
    const double energy = mesh.cells[mesh.active_to_storage[0]].U[ENERGY];
    CHECK(near(energy, e0 * std::pow(1 + 2*dt + 2*dt*dt, steps), 2e-13));
    return std::abs(energy-e0*std::exp(0.4));
}

void deferred_cold_sync()
{
    auto mesh = make_mesh(0);
    for (auto& cell : mesh.cells)
    {
        cell.U[MOMDEN(0)] = 100.0;
        cell.U[ENERGY] = 5000.0001;
        cell.U[INTERNAL_ENERGY] = 0.01;
        CHECK(!cell.U.total_energy_reliable());
    }
    hd_source::SourceTerm source{"no-op stage", hd_source::SourceKind::General,
        [](const auto&, double, const auto&, auto&, double&) {}};
    source.stage_update = [](const auto& start, const auto& candidate, const auto&,
        const auto&, const auto&, const auto&, double, const auto&, auto&) {
        for (const auto flat : start.active_to_storage)
        {
            CHECK(candidate.cells[flat].U[ENERGY] == start.cells[flat].U[ENERGY]);
            CHECK(candidate.cells[flat].dual_energy_correction == 0.0);
        }
    };
    config::SimulationConfig cfg;
    cfg.lts_max_levels = 6;
    CHECK(near(advance(mesh, TimeIntegrator::LTSEuler, 0.0, 0.02, ZeroFlux{}, {source}, cfg), 0.02));
    for (const auto flat : mesh.active_to_storage)
    {
        CHECK(near(mesh.cells[flat].U[ENERGY], 5000.01));
        CHECK(near(mesh.cells[flat].dual_energy_correction, 0.0099));
    }
}
}

int main()
{
    return run_test("RK2 and LTS Euler stage sources", [] {
        for (int d = 0; d < NDIM; ++d)
            for (const char* reconstruction : {"PCM", "PLM"})
                for (auto method : {TimeIntegrator::RK2, TimeIntegrator::LTSEuler})
                    mass_and_retry(method, d, reconstruction);
        const double ratio = rk2_ode(8) / rk2_ode(16);
        CHECK(ratio > 3.8 && ratio < 4.1);
        std::cout << "RK2 stage-source temporal error ratio: " << ratio << '\n';
        deferred_cold_sync();
    });
}
