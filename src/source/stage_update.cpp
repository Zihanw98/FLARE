#include "core.h"
#include "cell.h"
#include "mesh.h"
#include "source.h"

namespace hd_source
{

    void apply_stage_sources(
        const SourceList& sources,
        const hd_core::MeshBlock& initial,
        hd_core::MeshBlock& candidate,
        const std::vector<const hd_core::MeshBlock*>& stages,
        const std::vector<double>& stage_times,
        const std::vector<double>& stage_weights,
        const std::array<hd_core::FaceField<double>, hd_core::NDIM>& transferred_mass,
        double dt,
        const config::SimulationConfig& cfg
    )
    {
        const bool has_stage_source = std::any_of(
            sources.begin(), sources.end(),
            [](const SourceTerm& source) {
                return static_cast<bool>(source.stage_update);
            });

        if (!has_stage_source)
            return;
        //If no stage source, just exit


        if (stages.empty() ||
            stages.size() != stage_times.size() ||
            stages.size() != stage_weights.size())
        {
            throw std::invalid_argument("Inconsistent stage data for source update");
        }
        const auto cell_count = candidate.cells.size();
        
        if (initial.cells.size() != cell_count)
        {
            throw std::invalid_argument("Initial and candidate mesh sizes differ");
        }
        for (const auto* stage : stages)
        {
            if (stage == nullptr || stage->cells.size() != cell_count)
            {
                throw std::invalid_argument("Invalid mesh in source update stages");
        
            }
        }
        std::vector<hd_core::Conserved> contribution(cell_count);
        std::vector<hd_core::Conserved> total_delta(cell_count);
        for(const auto& source:sources)
        {
            if(!source.stage_update)
            {
                continue;
            }
            std::fill(contribution.begin(), contribution.end(), hd_core::Conserved{});
            source.stage_update(
                initial, candidate,
                stages, stage_times, stage_weights,
                transferred_mass, dt, cfg, contribution
            );
            if (contribution.size() != cell_count)
                throw std::logic_error("Stage source changed output size: " + source.name);

            for (const auto flat : candidate.active_to_storage)
            {
                const auto& delta = contribution[flat];

                if (delta[hd_core::RHO] != 0.0)
                    throw std::logic_error("Stage source changed density: " + source.name);

                for (double value : delta.data)
                {
                    if (!std::isfinite(value))
                        throw std::runtime_error("Non-finite stage increment: " + source.name);
                }

                total_delta[flat] += delta;
            }
        }
        for (const auto flat : candidate.active_to_storage)
        {
            candidate.cells[flat].U += total_delta[flat];
        }
    }
}