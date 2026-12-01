#pragma once

#include <algorithm>
#include <stdexcept>
#include "domain/periodic_cube.hpp"
#include "physics/lennard_jones.hpp"
#include "spatial/cell_list.hpp"


namespace atomweave::kernel
{

template <typename TReal> struct CellScalar
{
  private:
    TReal box_length_;
    TReal search_radius_;
    spatial::CellList<TReal> cell_list_;

  public:
    CellScalar(const domain::PeriodicCube<TReal> &domain,
              const physics::LennardJones<TReal> &interaction, const TReal search_radius)
        : box_length_(domain.side_length()), search_radius_(search_radius)
    {
        if (box_length_ <= 0 || search_radius_ <= 0 || search_radius < interaction.r_c)
        {
            throw std::invalid_argument("Invalid CellForce kernel parameters");
        }
        cell_list_ = spatial::CellList<TReal>{box_length_, search_radius_};
    }

    TReal evaluate(state::ParticleState<TReal> &state,
                   const domain::PeriodicCube<TReal> &domain,
                   const physics::LennardJones<TReal> &interaction)
    {
        box_length_ = domain.side_length();

        if (search_radius_ <= interaction.r_c || search_radius_ > cell_list_.cell_width())
        {
            throw std::invalid_argument("Invalid CellForce search radius");
        }

        TReal total_energy = 0.0;

        std::ranges::fill(state.force.x, 0);
        std::ranges::fill(state.force.y, 0);
        std::ranges::fill(state.force.z, 0);

        cell_list_.build(state);

        for (std::size_t cell = 0; cell < cell_list_.cell_count(); ++cell)
        {
            const auto intracell_particles = cell_list_.particles(cell);

            if (intracell_particles.size() == 0)
            {
                continue;
            }
            const auto neighbors = cell_list_.neighboring_cells(cell);

            for (std::size_t neighbor = 0; neighbor <= neighbors.size(); ++neighbor)
            {
                if (cell > neighbor)
                {
                    continue;
                }
                if (cell == neighbor)
                {
                    for (std::size_t j = 1; j < intracell_particles.size(); ++j)
                    {
                        for (std::size_t i = 0; i < j; ++i)
                        {
                            intracell_particles[j], intracell_particles[i];

                        }
                    }
                }
                if (cell < neighbor)
                {
                    const auto neighboring_particles = cell_list_.particles(neighbor);
                    for (std::size_t j = 1; j < intracell_particles.size(); ++j)
                    {
                        for (std::size_t i = 0; i < neighboring_particles.size(); ++i)
                        {
                            intracell_particles[j], neighboring_particles[i];

                        }
                    }
                }
            }
        }

        return total_energy;
    }
};


} // namespace atomweave::kernel