#pragma once
#include "core/mesh.h"
#include "microphysics/eos/eos.h"
#include "physcon/constants.h"
#include <array>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <utility>

namespace ccsn
{
// Original active indices, from the inner boundary; intervals are [first,last).
// Keep the first bomb shell and the main H/He interface at original face 596.
inline constexpr std::array<std::pair<int,int>,3> thin_shell_groups{{
    {90,94}, {590,596}, {596,601}}};

// Case-specific, one-time conservative remap. This is not a dynamic mesh policy.
// Singleton cells are copied exactly. Only merged cells need an EoS refresh.
inline int merge_thin_shells(hd_core::MeshBlock& mesh, const std::string& report_file = {})
{
    using namespace hd_core;
    static_assert(NDIM == 1, "CCSN shell merging requires 1D");
    if (mesh.geometry != Geometry::Spherical || mesh.nactive[0] != 2673)
        throw std::invalid_argument("CCSN thin-shell plan requires the audited 2673-cell profile");
    const int ng = mesh.nghost[0];
    for (const auto& boundary : std::array<std::pair<int,double>,5>{{
            {90,0.3995581150439995}, {94,0.39966092150930843},
            {590,3.5490315294230106}, {596,3.5491755091421586},
            {601,3.5493240462516904}}})
        if (std::abs(mesh.face[0][ng+boundary.first]-boundary.second) > 1e-12*boundary.second)
            throw std::invalid_argument("CCSN thin-shell plan does not match the input faces");

    std::vector<std::pair<int,int>> groups;
    for (int first=0; first<mesh.nactive[0];)
    {
        int last=first+1;
        for (const auto& group : thin_shell_groups)
            if (group.first==first) last=group.second;
        groups.emplace_back(first,last);
        first=last;
    }
    auto merged=mesh;
    merged.nactive[0]=static_cast<int>(groups.size());
    auto& faces=merged.face[0];
    faces.assign(mesh.face[0].begin(),mesh.face[0].begin()+ng+1);
    for (const auto& group : groups) faces.push_back(mesh.face[0][ng+group.second]);
    faces.insert(faces.end(),mesh.face[0].end()-ng,mesh.face[0].end());
    merged.allocate();
    merged.build_geometry();
    for (int i=0; i<ng; ++i)
    {
        merged.at({i})=mesh.at({i});
        merged.at({ng+merged.nactive[0]+i})=mesh.at({ng+mesh.nactive[0]+i});
    }
    std::array<long double,NVAR> before{}, after{};
    for (std::size_t n=0; n<groups.size(); ++n)
    {
        const auto [first,last]=groups[n];
        auto& cell=merged.at_active({static_cast<int>(n)});
        cell=mesh.at_active({first});
        std::array<long double,NVAR> sum{};
        for (int i=first; i<last; ++i)
        {
            const auto flat=mesh.flat_index({i},true);
            if (mesh.cells[flat].gamma!=cell.gamma)
                throw std::invalid_argument("Cannot merge shells with different gas gamma");
            for (int k=0; k<NVAR; ++k)
                sum[k]+=static_cast<long double>(mesh.volume_cell[flat])*mesh.cells[flat].U[k];
        }
        if (last-first>1)
        {
            const double volume=merged.volume_cell[merged.flat_index({static_cast<int>(n)},true)];
            for (int k=0; k<NVAR; ++k) cell.U[k]=static_cast<double>(sum[k]/volume);
            // Conserved E and momentum include the unresolved kinetic variance.
            // Use this energy for the new thermal state, then synchronize the
            // auxiliary internal-energy slot before the RhoE equilibrium solve.
            const double internal=cell.U[ENERGY]-cell.U.kinetic_energy();
            if (!(internal>0.0) || !std::isfinite(internal))
                throw std::runtime_error("CCSN shell merge has invalid internal energy");
            cell.U[INTERNAL_ENERGY]=internal;
            cell.dual_energy_correction=0.0;
            hd_microphysics::refresh_thermodynamics(cell);
        }
        for (int k=0; k<NVAR; ++k)
        {
            before[k]+=sum[k];
            after[k]+=static_cast<long double>(merged.volume_cell[merged.flat_index({static_cast<int>(n)},true)])*cell.U[k];
        }
    }
    merged.validate_active();
    if (!report_file.empty())
    {
        std::ofstream out(report_file);
        out << std::setprecision(17) << "{\n  \"original_cells\": " << mesh.nactive[0]
            << ",\n  \"merged_cells\": " << merged.nactive[0]
            << ",\n  \"groups_zero_based_stop_exclusive\": [[90,94],[590,596],[596,601]],"
            << "\n  \"mass_relative_change\": " << static_cast<double>((after[RHO]-before[RHO])/before[RHO])
            << ",\n  \"hydro_total_energy_relative_change\": " << static_cast<double>((after[ENERGY]-before[ENERGY])/before[ENERGY])
            << ",\n  \"first_bomb_cell_unchanged\": true,\n  \"main_H_He_interface_preserved\": true\n}\n";
        if (!out) throw std::runtime_error("Cannot write CCSN shell merge audit");
    }
    const int removed=mesh.nactive[0]-merged.nactive[0];
    mesh=std::move(merged);
    return removed;
}
}
