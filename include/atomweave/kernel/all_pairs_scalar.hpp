#pragma once

#include <algorithm>
#include "kernel/pair_evaluation.hpp"
#include "state/particle_state.hpp"


namespace atomweave::kernel
{

template <typename TReal, typename TDomain, typename TInteraction> struct AllPairsScalar
{
    TReal evaluate(state::ParticleState<TReal> &state, const TDomain &domain,
                   const TInteraction &interaction)
    {
        TReal total_energy = 0.0;

        std::ranges::fill(state.force.x, 0);
        std::ranges::fill(state.force.y, 0);
        std::ranges::fill(state.force.z, 0);


        for (std::size_t j = 1; j < state.size(); ++j)
        {
            for (std::size_t i = 0; i < j; ++i)
            {
                total_energy += evaluate_pair_scalar(state, domain, interaction, i, j);
            }
        }
        return total_energy;
    }
};


} // namespace atomweave::kernel
