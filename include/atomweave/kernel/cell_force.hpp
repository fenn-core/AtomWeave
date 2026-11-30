#pragma once

#include <algorithm>
#include <stdexcept>
#include "domain/periodic_cube.hpp"
#include "physics/lennard_jones.hpp"
#include "spatial/cell_list.hpp"


namespace atomweave::kernel
{

template <typename TReal> struct CellForce
{
  private:
    TReal box_length_;
    TReal search_radius_;
    spatial::CellList<TReal> cell_list_;

  public:
    CellForce(const domain::PeriodicCube<TReal> &domain,
              const physics::LennardJones<TReal> &interaction, const TReal search_radius)
        : box_length_(domain.side_length()), search_radius_(search_radius)
    {
        if (box_length_ <= 0 || search_radius_ <= 0 || search_radius < interaction.r_c)
        {
            throw std::invalid_argument("Invalid CellForce kernel parameters");
        }
        cell_list_ = spatial::CellList<TReal>{box_length_, search_radius_};
    }

    void evaluate(state::ParticleState<TReal> &state,
                  const domain::PeriodicCube<TReal> &domain,
                  const physics::LennardJones<TReal> &interaction)
    {
        box_length_ = domain.side_length();

        if (search_radius_ <= interaction.r_c)
        {
            throw std::invalid_argument("Invalid CellForce search radius");
        }

        TReal total_energy = 0.0;

        std::ranges::fill(state.force.x, 0);
        std::ranges::fill(state.force.y, 0);
        std::ranges::fill(state.force.z, 0);

        cell_list_.build(state);

        for (std::size_t i = 0; i < cell_list_.cell_count(); ++i)
        {
            for (std::size_t j = 0;)
            {


                if (< i)
                {
                }
            }
        }
    }
};


} // namespace atomweave::kernel