#pragma once

#include <algorithm>
#include <cmath>
#include "domain/periodic_cube.hpp"
#include "physics/lennard_jones.hpp"
#include "state/particle_state.hpp"


namespace atomweave::kernel
{

template <typename TReal> struct AllPairsScalar
{
    TReal evaluate(state::ParticleState<TReal> &state,
                   const domain::PeriodicCube<TReal> &domain,
                   const physics::LennardJones<TReal> &interaction)
    {
        TReal total_energy = 0.0;

        std::ranges::fill(state.force.x, 0);
        std::ranges::fill(state.force.y, 0);
        std::ranges::fill(state.force.z, 0);


        for (std::size_t j = 1; j < state.size(); ++j)
        {
            for (std::size_t i = 0; i < j; ++i)
            {

            }
        }
        return total_energy;
    }
};


} // namespace atomweave::kernel
