#include "source.h"
#include "utils/performance.h"
namespace hd_source
{
    SourceTerm make_geometric_source(bool thermodynamics_updated)
    {
        auto source = [thermodynamics_updated](
            const hd_core::MeshBlock& mesh, double time, const config::SimulationConfig& cfg,
            std::vector<hd_core::Conserved>& rhs, double& dt_limit)
        {
            geometric_source(mesh, time, cfg, rhs, dt_limit, thermodynamics_updated);
        };
        SourceTerm term{"geometric",SourceKind::General,source,true};
        term.func_selected = [](
            const hd_core::MeshBlock& mesh, double time,
            const config::SimulationConfig& cfg,
            std::vector<hd_core::Conserved>& rhs, double& dt_limit,
            const std::vector<std::size_t>& cells)
        {
            geometric_source(mesh, time, cfg, rhs, dt_limit, true, &cells);
        };
        return term;
    }

    void geometric_source(
        const hd_core::MeshBlock& mesh,
        double /*time*/,
        const config::SimulationConfig& /*cfg*/,
        std::vector<hd_core::Conserved>& rhs,
        double& /*dt_limit*/,
        bool thermodynamics_updated,
        const std::vector<std::size_t>* selected_cells
    )
    {
        const auto& cells = selected_cells? *selected_cells : mesh.active_to_storage;
        performance::Scope timer(performance::Section::Geometry);
        if(mesh.geometry==hd_core::Geometry::Spherical)
        {
            
            if(hd_core::NDIM==1)
            {
                for (const auto flat : cells)
                {
                    const auto index = mesh.coordinates(flat);
                    auto index_right = index;
                    ++index_right[0];

                    const auto& cell = mesh.cells[flat];
                    const double p = thermodynamics_updated
                        ? cell.Get_Pressure_From_Updated_State()
                        : cell.Get_Primitives()[hd_core::PRE];

                    const double A_R = mesh.face_area[0].at(index_right);
                    const double A_L = mesh.face_area[0].at(index);
                    rhs[flat][hd_core::MOMDEN(0)] +=
                        p * (A_R - A_L) / mesh.volume_cell[flat];
                }
            }
        }
    }
}
