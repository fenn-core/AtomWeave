#pragma once

#include <array>
#include "state/particle_state.hpp"


namespace atomweave::diagnostics
{

template <typename TReal>
[[nodiscard]] TReal kinetic_energy(const state::ParticleState<TReal> &state, TReal mass)
{
    TReal total = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i)
    {
        total += (state.velocity.x[i] * state.velocity.x[i] +
                  state.velocity.y[i] * state.velocity.y[i] +
                  state.velocity.z[i] * state.velocity.z[i]);
    }
    return 0.5 * mass * total;
}

template <typename TReal>
[[nodiscard]] std::array<TReal, 3>
total_momentum(const state::ParticleState<TReal> &state, TReal mass)
{
    TReal total_x = 0.0;
    TReal total_y = 0.0;
    TReal total_z = 0.0;

    for (std::size_t i = 0; i < state.size(); ++i)
    {
        total_x += state.velocity.x[i];
        total_y += state.velocity.y[i];
        total_z += state.velocity.z[i];
    }

    std::array<TReal, 3> total_momentum = {mass * total_x, mass * total_y,
                                           mass * total_z};

    return total_momentum;
}

template <typename TReal>
[[nodiscard]] TReal temperature(TReal kinetic_energy, std::size_t particle_count)
{
    return 2 * kinetic_energy / (3 * static_cast<TReal>(particle_count) - 3);
}

template <typename TReal> struct Observables
{
    TReal kinetic_energy;
    TReal potential_energy;
    TReal total_energy;
    TReal temperature;
    std::array<TReal, 3> momentum;

    [[nodiscard]] Observables evaluate(const state::ParticleState<TReal> &state,
                                       TReal mass, TReal potential_energy_) const
    {
        const auto ke = diagnostics::kinetic_energy(state, mass);

        Observables instance{
            .kinetic_energy = ke,
            .potential_energy = potential_energy_,
            .total_energy = ke + potential_energy_,
            .temperature = diagnostics::temperature(ke, state.size()),
            .momentum = total_momentum(state, mass),
        };

        return instance;
    }
};

} // namespace atomweave::diagnostics