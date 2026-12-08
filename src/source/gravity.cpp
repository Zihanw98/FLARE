/**
 * @file gravity.cpp
 * @brief Physical source terms.
 */
#include "source.h"
#include "utils/performance.h"
#include "core/core.h"
#include "core/mesh.h"
#include "physcon/unit.h"
#include "physcon/constants.h"
#include <array>
namespace hd_source
{
    namespace
    {
        using hd_core::MeshBlock;
        using hd_core::Conserved;
        using FaceMass = std::array<hd_core::FaceField<double>, hd_core::NDIM>;

        void constant_gravity_work(const ConstantGravityParams& params, const MeshBlock& mesh,
            const std::vector<const MeshBlock*>& stages, const std::vector<double>& weights,
            const FaceMass& mass, double dt, std::vector<Conserved>& delta)
        {
            std::size_t stride = 1;
            for (int d = 0; d < hd_core::NDIM; ++d)
            {
                const auto slab = stride * mesh.nactive[d];
                for (std::size_t cell = 0; cell < mesh.active_count; ++cell)
                {
                    // Each preceding cell slab has one extra normal plane in the face array.
                    const auto lower_face = cell + (cell / slab) * stride;
                    const auto upper_face = lower_face + stride;
                    const auto flat = mesh.active_to_storage[cell];
                    const auto axis_index = static_cast<int>((cell % slab) / stride) + mesh.nghost[d];
                    const auto [left, right] = mesh.cell_face_pos(d, axis_index);
                    double left_arm = 0.5 * (right - left);
                    double right_arm = left_arm;
                    if (mesh.geometry == hd_core::Geometry::Spherical)
                    {
                        const double center = mesh.cell_volume_center(d, axis_index);
                        left_arm = center - left;
                        right_arm = right - center;
                    }
                    const double mass_displacement = mass[d].faces.at(lower_face) * left_arm
                                                   + mass[d].faces.at(upper_face) * right_arm;
                    double old_momentum = 0.0;
                    for (std::size_t s = 0; s < stages.size(); ++s)
                        old_momentum += weights[s] * stages[s]->cells[flat].U[hd_core::MOMDEN(d)];
                    delta[flat][hd_core::ENERGY] += params.acceleration[d]
                        * (mass_displacement / mesh.volume_cell[flat] - dt * old_momentum);
                }
                stride = slab;
            }
        }
    }

    SourceTerm make_constant_gravity(ConstantGravityParams params)
    {
        SourceTerm term{"constant_gravity", SourceKind::Force,
            [params](const hd_core::MeshBlock& mesh, double time,
                     const config::SimulationConfig& cfg,
                     std::vector<hd_core::Conserved>& rhs, double& dt_limit) {
                constant_gravity(mesh, time, cfg, params, rhs, dt_limit);
            }, true, {},
            [params](const MeshBlock& initial, const MeshBlock&, const auto& stages, const auto&,
                     const auto& weights, const FaceMass& mass, double dt, const auto&, auto& delta) {
                constant_gravity_work(params, initial, stages, weights, mass, dt, delta);
            }};
        term.func_selected =
        [params](const hd_core::MeshBlock& mesh, double time,
                 const config::SimulationConfig& cfg,
                 std::vector<hd_core::Conserved>& rhs,
                 double& dt_limit,
                 const std::vector<std::size_t>& /*selected_cells*/)
        {
            constant_gravity(mesh, time, cfg, params, rhs, dt_limit);
        };
        return term;
    }

    void constant_gravity(
        const hd_core::MeshBlock& mesh,
        double /*time*/,
        const config::SimulationConfig& /*cfg*/,
        const ConstantGravityParams& params,
        std::vector<hd_core::Conserved>& rhs,
        double& /*dt_limit*/
    )
    {
        performance::Scope timer(performance::Section::Gravity);
        //Don't change dt_limit
        for(int d=0; d < hd_core::NDIM; d++)
        {
            for(size_t flat = 0; flat < mesh.cells.size(); flat++)
            {
                rhs[flat][hd_core::MOMDEN(d)] += mesh.cells[flat].U[hd_core::RHO] * params.acceleration[d];
                rhs[flat][hd_core::ENERGY] += mesh.cells[flat].U[hd_core::MOMDEN(d)] * params.acceleration[d];
            }
        }
    }
    namespace
    {
        // Same volume-averaged radial acceleration for the momentum RHS and its old energy work.
        std::vector<double> shell_accelerations(const MeshBlock& mesh, const SphericalGravityParams& params)
        {
            std::vector<double> shell_mass(mesh.nactive[0], 0.0);
            if (params.self_gravity_enabled)
            {
                for (const auto flat : mesh.active_to_storage)
                    shell_mass[mesh.coordinates_active(flat)[0]] += mesh.volume_cell[flat] * mesh.cells[flat].U[hd_core::RHO];
            }
            std::vector<double> shell_g(mesh.nactive[0]);
            double enclosed = params.central_mass;
            for (int ir = 0; ir < mesh.nactive[0]; ++ir)
            {
                const auto [rL, rR] = mesh.cell_face_pos(0, ir + mesh.nghost[0]);
                const double D = rL*rL + rL*rR + rR*rR;
                const double alpha = (rR*rR + 2.0*rL*rR + 3.0*rL*rL) / (4.0*D);
                shell_g[ir] = -3.0 * physcon::G * (enclosed + alpha * shell_mass[ir]) / D;
                enclosed += shell_mass[ir];
            }
            return shell_g;
        }

        // Integrate g = -G [M_in + m (r^3-L^3)/(R^3-L^3)]/r^2 across a uniform-density shell.
        // The two potential drops use the volume-averaged cell potential. Exterior shells
        // add a spatial constant here and cancel from both drops.
        double shell_face_work(double left, double right, double enclosed, double shell_mass,
                               double mass_left, double mass_right)
        {
            const double x = left / right;
            const double width = (right - left) / right;
            const double D = 1.0 + x + x*x;
            // point_outer = <1/r> - 1/R. shell_inner is (<Phi_shell> - Phi_shell(L))/(G*m).
            // The shell's total potential rise divided by G*m is also <1/r> - 1/R.
            // Factor both coefficients to avoid subtracting almost equal potentials in thin shells.
            const double point_outer = width * (1.0 + 2.0*x) / (2.0*D*right);
            const double shell_inner = 0.3 * width * (5.0*x + width*width) / (D*D*right);
            const double outer_drop = physcon::G * (enclosed * point_outer + shell_mass * (point_outer - shell_inner));
            double work = -mass_right * outer_drop;
            // The face at r=0 has zero area, even with a fixed central point mass.
            if (mass_left != 0.0)
            {
                if (left == 0.0) throw std::invalid_argument("Nonzero mass transfer at the spherical origin");
                const double point_inner = width * (2.0 + x) / (2.0*D*left);
                work -= mass_left * physcon::G * (enclosed * point_inner + shell_mass * shell_inner);
            }
            return work;
        }

        void spherical_gravity_work(const SphericalGravityParams& params, const MeshBlock& initial,
            const MeshBlock& candidate, const std::vector<const MeshBlock*>& stages, const std::vector<double>& weights,
            const FaceMass& mass, double dt, std::vector<Conserved>& delta)
        {
            if (hd_core::NDIM != 1 || initial.geometry != hd_core::Geometry::Spherical)
                throw std::invalid_argument("Spherical gravity work requires a 1D spherical mesh");
            double enclosed = params.central_mass;
            for (int i = 0; i < initial.nactive[0]; ++i)
            {
                const auto flat = initial.active_to_storage[i];
                const double volume = initial.volume_cell[flat];
                const double shell_mass = params.self_gravity_enabled ? volume * (
                    0.5 * initial.cells[flat].U[hd_core::RHO] + 0.5 * candidate.cells[flat].U[hd_core::RHO]) : 0.0;
                const auto [left, right] = initial.cell_face_pos(0, i + initial.nghost[0]);
                delta[flat][hd_core::ENERGY] += shell_face_work(left, right, enclosed, shell_mass,
                    mass[0].faces.at(i), mass[0].faces.at(i+1)) / volume;
                enclosed += shell_mass;
            }
            // The ordinary source already contributed dt * sum_s w_s (rho v)_s g_s.
            for (std::size_t s = 0; s < stages.size(); ++s)
            {
                const auto& stage = *stages[s];
                const auto g = shell_accelerations(stage, params);
                for (int i = 0; i < initial.nactive[0]; ++i)
                {
                    const auto flat = initial.active_to_storage[i];
                    delta[flat][hd_core::ENERGY] -= dt * weights[s] * stage.cells[flat].U[hd_core::MOMDEN(0)] * g[i];
                }
            }
        }
    }

    SourceTerm make_spherical_self_gravity(SphericalGravityParams params)
    {
        SourceTerm term{"spherical_gravity", SourceKind::Force,
            [params](const MeshBlock& mesh, double time, const config::SimulationConfig& cfg,
                     std::vector<Conserved>& rhs, double& dt_limit) {
                spherical_self_gravity(mesh, time, cfg, params, rhs, dt_limit);
            }, true, {},
            [params](const MeshBlock& initial, const MeshBlock& candidate, const auto& stages, const auto&,
                     const auto& weights, const FaceMass& mass, double dt, const auto&, auto& delta) {
                spherical_gravity_work(params, initial, candidate, stages, weights, mass, dt, delta);
            }};
        term.func_selected =
            [params](const MeshBlock& mesh, double time, const config::SimulationConfig& cfg,
                     std::vector<Conserved>& rhs, double& dt_limit,
                     const std::vector<std::size_t>& selected_cells) {
                spherical_self_gravity(mesh, time, cfg, params, rhs, dt_limit, &selected_cells);
            };
        return term;
    }
    void spherical_self_gravity(
        const MeshBlock& mesh, double /*time*/, const config::SimulationConfig& /*cfg*/,
        const SphericalGravityParams& params, std::vector<Conserved>& rhs, double& /*dt_limit*/,
        const std::vector<std::size_t>* selected_cells)
    {
        performance::Scope timer(performance::Section::Gravity);
        // Enclosed mass still depends on predicted densities outside the selection.
        const auto shell_g = shell_accelerations(mesh, params);
        const auto& cells = selected_cells ? *selected_cells : mesh.active_to_storage;
        for (const auto flat : cells)
        {
            const int ir = mesh.coordinates_active(flat)[0];
            const double g = shell_g[ir];
            const auto& U = mesh.cells[flat].U;

            rhs[flat][hd_core::MOMDEN(0)] += U[hd_core::RHO] * g;
            rhs[flat][hd_core::ENERGY]    += U[hd_core::MOMDEN(0)] * g;
        }
    }
}
