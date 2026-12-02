#pragma once

#include "state/particle_state.hpp"


namespace atomweave::dynamics
{

template <typename TReal, typename TDomain, typename TInteraction, typename TKernel>
struct VelocityVerlet
{
    TReal step(state::ParticleState<TReal> &state, const TDomain &domain,
               const TInteraction &interaction, TKernel &kernel, TReal dt, TReal mass)
    {
        TReal half_dt_inv_mass = 0.5 * dt * (1.0 / mass);

        for (std::size_t i = 0; i < state.size(); ++i)
        {
            state.velocity.x[i] += half_dt_inv_mass * state.force.x[i];
            state.velocity.y[i] += half_dt_inv_mass * state.force.y[i];
            state.velocity.z[i] += half_dt_inv_mass * state.force.z[i];

            state.position.x[i] =
                domain.wrap_coordinate(state.position.x[i] + dt * state.velocity.x[i]);
            state.position.y[i] =
                domain.wrap_coordinate(state.position.y[i] + dt * state.velocity.y[i]);
            state.position.z[i] =
                domain.wrap_coordinate(state.position.z[i] + dt * state.velocity.z[i]);
        }

        TReal energy = kernel.evaluate(state, domain, interaction);

        for (std::size_t i = 0; i < state.size(); ++i)
        {
            state.velocity.x[i] += half_dt_inv_mass * state.force.x[i];
            state.velocity.y[i] += half_dt_inv_mass * state.force.y[i];
            state.velocity.z[i] += half_dt_inv_mass * state.force.z[i];
        }

        return energy;
    }
};

} // namespace atomweave::dynamics