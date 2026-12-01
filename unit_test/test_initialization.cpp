#include "test_support.h"
#include "config/config.h"
#include "config/read_profile.h"
#include "config/read_mesa_profile.h"
#include "config/table.h"
#include "physcon/unit.h"
#include "utils/hdmath.h"
#include "user/user_api.h"
#include "hydro/reconstruction.h"
#include "hydro/riemann/factory.h"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <unordered_set>

namespace
{
void gravity_configuration(const std::filesystem::path& directory)
{
    const auto path = (directory / "gravity.txt").string();
    const auto read = [&](const std::string& extra) {
        {
            std::ofstream out(path);
            const char* axes[] = {"x", "y", "z"};
            for (int d = 0; d < hd_core::NDIM; ++d)
                out << "n" << axes[d] << "a=3\nn" << axes[d] << "g=1\n"
                    << axes[d] << "_lower=0\n" << axes[d] << "_upper=1\n";
            out << extra;
        }
        return config::ReadParameters(path);
    };
    CHECK(read("").gravity_type == 0);
    CHECK(read("gravity_type=0\n").gravity_type == 0);
    CHECK(read("gravity_type=1 # conservative\n").gravity_type == 1);
    for (const char* value : {"-1", "2", "0.5", "invalid"})
        expect_throw<std::runtime_error>([&] { read(std::string("gravity_type=") + value + "\n"); });
}

void composition_table(const std::filesystem::path& directory)
{
    const auto path = (directory / "composition.txt").string();
    {
        std::ofstream out(path);
        out << "# name_base q_min q_max\r\n\n"
               "  \t# indented comment\n"
               "h1 -1 +1 # include H-\n"
               "\t he4\t0\t2# inline comment without a space\r\n"
               "  \t \n# comment between rows\n"
               "he3 0 0";
    }
    const auto table = config::read_composition_table(path);
    CHECK(table.data.size() == 3);
    CHECK(table.data[0].name_base == "h1" && table.data[0].q_min == -1 && table.data[0].q_max == 1);
    CHECK(table.data[1].name_base == "he4" && table.data[1].q_min == 0 && table.data[1].q_max == 2);
    CHECK(table.data[2].name_base == "he3" && table.data[2].q_min == 0 && table.data[2].q_max == 0);

    for (const char* invalid : {"h1", "h1 0", "h1 0 1 extra", "h1 0+1", "h1 0 1.5",
                                "h1 -0.5 1", "h1 0 1e2", "h1 0 bad"})
    {
        std::ofstream(path) << invalid;
        expect_throw<std::runtime_error>([&] { config::read_composition_table(path); });
    }
    {
        std::ofstream out(path);
        out << "h1 " << std::numeric_limits<int>::min() << ' ' << std::numeric_limits<int>::max();
    }
    const auto limits = config::read_composition_table(path);
    CHECK(limits.data[0].q_min == std::numeric_limits<int>::min());
    CHECK(limits.data[0].q_max == std::numeric_limits<int>::max());
    {
        std::ofstream out(path);
        out << "h1 0 " << static_cast<long long>(std::numeric_limits<int>::max()) + 1;
    }
    expect_throw<std::runtime_error>([&] { config::read_composition_table(path); });
    {
        std::ofstream out(path);
        out << "# comments only\n  # another comment\n\t\n";
    }
    CHECK(config::read_composition_table(path).data.empty());
    { std::ofstream out(path); }
    CHECK(config::read_composition_table(path).data.empty());
    std::filesystem::remove(path);
    expect_throw<std::runtime_error>([&] { config::read_composition_table(path); });
}

config::SimulationConfig configuration()
{
    config::SimulationConfig cfg;
    cfg.nactive.fill(2);
    cfg.nghost.fill(1);
    cfg.lower.fill(0);
    cfg.upper.fill(1);
    cfg.boundary_lower.fill("periodic");
    cfg.boundary_upper.fill("periodic");
    return cfg;
}

void file_profile(const std::filesystem::path& directory)
{
    auto cfg = configuration();
    cfg.init_profile_from_file = true;
    cfg.init_profile_file_name = (directory / "profile.dat").string();
    const int count = 1 << hd_core::NDIM;
    {
        std::ofstream out(cfg.init_profile_file_name);
        out << "pre vz rho gamma vy vx\n";
        for (int i = 0; i < count; ++i)
            out << "2D0 0.3 " << i + 1 << " 1.4 0.2 0.1\n";
    }
    hd_core::MeshBlock mesh;
    // Profile-only input must work on an automatically generated uniform mesh.
    // The const overload is also part of the pre-update source API.
    const auto old_style_cfg = cfg;
    mesh.build_mesh(old_style_cfg);
    int row = 0;
    for (std::size_t flat = 0; flat < mesh.cells.size(); ++flat)
    {
        if (!mesh.is_active(flat)) continue;
        const auto& cell = mesh.cells[flat];
        const auto w = cell.Get_Primitives();
        CHECK(near(w[hd_core::RHO], ++row));
        CHECK(near(w[hd_core::PRE], 2));
        for (int d = 0; d < hd_core::NDIM; ++d)
            CHECK(near(w[hd_core::VEL(d)], 0.1 * (d + 1)));
    }
    CHECK(row == count);
    cfg.init_mesh_from_file = true;
    cfg.init_mesh_file_name = (directory / "mesh.dat").string();
    {
        std::ofstream out(cfg.init_mesh_file_name);
        out << "x y z\n0 0 0\n0.2 0.3 0.4\n1 2 3\n";
    }
    mesh.build_mesh(cfg);
    for (int d = 0; d < hd_core::NDIM; ++d)
    {
        CHECK(cfg.lower[d] == 0);
        CHECK(cfg.upper[d] == d + 1);
        CHECK(near(mesh.face[d][0], -(0.2 + 0.1 * d)));
        CHECK(near(mesh.face[d].back(), 2 * (d + 1) - (0.2 + 0.1 * d)));
    }
    auto reflected = cfg;
    reflected.nghost.fill(2);
    reflected.boundary_lower.fill("reflective");
    reflected.boundary_upper.fill("reflective");
    hd_core::MeshBlock mirrored;
    mirrored.build_mesh(reflected);
    for (int d = 0; d < hd_core::NDIM; ++d)
    {
        CHECK(near(mirrored.face[d][0], -(d + 1)));
        CHECK(near(mirrored.face[d].back(), 2 * (d + 1)));
    }
    // A later invalid row must not partially overwrite valid loaded states.
    const auto before = mesh.cells;
    {
        std::ofstream out(cfg.init_profile_file_name);
        out << "rho vx vy vz pre gamma\n";
        for (int i = 0; i < count; ++i)
            out << "99 0 0 0 " << (i == count - 1 ? -1 : 1) << " 1.4\n";
    }
    expect_throw<std::runtime_error>([&] {
        config::read_profile(cfg.init_profile_file_name, mesh);
    });
    for (std::size_t i = 0; i < before.size(); ++i)
        for (int k = 0; k < hd_core::NVAR; ++k)
            CHECK(mesh.cells[i].U[k] == before[i].U[k]);

    cfg.init_from_mesa_profile = true;
    expect_throw<std::runtime_error>([&] { config::validate_cfg(cfg, {}); });
    // A rectangular table has the same row count in every axis column. Reject
    // incompatible per-axis cell counts instead of indexing beyond the data.
    if constexpr (hd_core::NDIM >= 2)
    {
        cfg.init_from_mesa_profile = false;
        cfg.nactive[1] = 3;
        expect_throw<std::runtime_error>([&] { mesh.build_mesh(cfg); });
    }
}

void mesa(const std::filesystem::path& directory)
{
    const auto path = (directory / "mesa.data").string();
    {
        std::ofstream out(path);
        out << "ignored\nignored\nignored\n\nignored\nlogR dr logRho logP velocity\n";
        out << std::setprecision(17);
        for (int i = 3; i >= 1; --i)
            out << std::log10(std::pow(2.0, i)) << " 1 "
                << std::log10(std::pow(2.0, 5 - i)) << ' '
                << std::log10(std::pow(2.0, 7 - i)) << ' ' << 2 * i << '\n';
    }
    physcon::units.init_unitsystem_MLT(8, 2, 4, 1);
    // In these units the native faces are 0.5, 1, 2, 4.
    const auto cut = config::read_mesa_profile(path, 1.5, 5, "linear", 2, 2, 1);
    CHECK(cut.radius_faces.size() == 5);
    CHECK(near(cut.radius_faces[0], 1.5));
    CHECK(near(cut.radius_faces[1], 2));
    CHECK(near(cut.radius_faces[2], 4));
    CHECK(near(cut.radius_faces[3], 4.5));
    CHECK(near(cut.radius_faces[4], 5));
    CHECK(cut.zones.data.size() == 2);
    auto cfg = configuration();
    cfg.gamma = 1.4;
    if constexpr (hd_core::NDIM == 1)
    {
        auto mesh = config::build_mesh_from_mesa_profile(cut, cfg, true);
        CHECK(cfg.geometry == "spherical");
        CHECK(cfg.nactive[0] == 4);
        CHECK(cfg.lower[0] == 1.5 && cfg.upper[0] == 5);
        auto w = mesh.at_active({0}).Get_Primitives();
        CHECK(near(w[hd_core::RHO], 8));
        CHECK(near(w[hd_core::PRE], 128));
        CHECK(near(w[hd_core::VEL(0)], 8));
        CHECK(mesh.at_active({2}).U[hd_core::RHO] == 0);

        // Regression: a reflecting wall on an unequal-width grid must have
        // exactly mirrored reconstructed velocities and zero mass/energy flux.
        cfg.nghost[0] = 2;
        cfg.boundary_lower[0] = "reflective";
        cfg.boundary_upper[0] = "reflective";
        mesh = config::build_mesh_from_mesa_profile(cut, cfg, false);
        for (int i = 0; i < mesh.nactive[0]; ++i)
        {
            hd_core::Primitives w{};
            w[hd_core::RHO] = 1;
            w[hd_core::PRE] = 1;
            w[hd_core::VEL(0)] = 1 + i;
            mesh.at_active({i}) = hd_core::Cell(w, cfg.gamma);
        }
        boundary::FillBoundary(mesh, 0, {});
        hd_core::Index wall{};
        wall[0] = mesh.nghost[0];
        auto states = hydro::Reconstruct_PLM(mesh, 0, wall, hydro::Limiter::MC);
        CHECK(near(states.first[hd_core::VEL(0)], -states.second[hd_core::VEL(0)], 1e-14));
        auto solver = hydro::make_riemann_solver("exact", 1e-10, 200);
        double face_speed = -1.0, face_velocity = 0.0;
        auto flux = solver->flux(states.first, states.second, 0, cfg.gamma, cfg.gamma, face_speed, face_velocity);
        CHECK(std::abs(flux[hd_core::RHO]) < 1e-13);
        CHECK(std::abs(flux[hd_core::ENERGY]) < 1e-13);
    }
    else
        expect_throw<std::invalid_argument>([&] { config::build_mesh_from_mesa_profile(cut, cfg, true); });
    const auto inner = config::read_mesa_profile(path, 0, 3, "linear", 2, 2, 1);
    CHECK(inner.zones.data.size() == 5);
    CHECK(inner.radius_faces.size() == 6);
    CHECK(inner.radius_faces.front() == 0 && inner.radius_faces.back() == 3);
    CHECK(inner.zones.data[0] == inner.zones.data[2]);
    const auto log = config::read_mesa_profile(path, 0.25, 8, "log", 2, 2, 1);
    CHECK(near(log.radius_faces[1], std::sqrt(0.25 * 0.5)));
    CHECK(near(log.radius_faces[log.radius_faces.size() - 2], std::sqrt(4.0 * 8)));
    expect_throw<std::invalid_argument>([&] { config::read_mesa_profile(path, 5, 6, "linear", 2, 2, 1); });
    expect_throw<std::invalid_argument>([&] { config::read_mesa_profile(path, 0, 8, "log", 2, 2, 1); });
    physcon::units.init_unitsystem_MLT(1, 1, 1, 1);
}
}

int main(int argc, char** argv)
{
    return run_test("composition tables, file and MESA initialization", [&] {
        CHECK(argc == 2);
        const std::filesystem::path directory(argv[1]);
        std::filesystem::create_directories(directory);
        gravity_configuration(directory);
        composition_table(directory);
        file_profile(directory);
        mesa(directory);
        CHECK(near(hdmath::interp_linear({0, 1, 2, 3}, {0, 1, 0, 1}, {0.25, 0.75}, 2), 1.75));
    });
}
