#pragma once

#include <stdexcept>
#include <utility>
#include "diagnostics/observables.hpp"
#include "domain/periodic_cube.hpp"
#include "dynamics/velocity_verlet.hpp"
#include "kernel/all_pairs_scalar.hpp"
#include "physics/lennard_jones.hpp"
#include "state/particle_state.hpp"


namespace atomweave::simulation
{
template <typename TReal, typename TKernel> class Simulation
{
    state::ParticleState<TReal> state_;
    domain::PeriodicCube<TReal> domain_;
    physics::LennardJones<TReal> interaction_;
    kernel::AllPairsScalar<TReal> kernel_;
    dynamics::VelocityVerlet<TReal, TKernel> integrator_;
    TReal mass_;
    TReal dt_;
    std::size_t step_count_;
    TReal potential_energy_;

  public:
    explicit Simulation(state::ParticleState<TReal> state,
                        domain::PeriodicCube<TReal> periodic_cube,
                        physics::LennardJones<TReal> interaction,
                        kernel::AllPairsScalar<TReal> kernel,
                        dynamics::VelocityVerlet<TReal, TKernel> integrator, TReal mass,
                        TReal dt)

        : state_(std::move(state)), domain_(std::move(periodic_cube)),
          interaction_(std::move(interaction)), kernel_(std::move(kernel)),
          integrator_(std::move(integrator)), mass_(mass), dt_(dt)
    {
        if (mass <= 0 || dt <= 0)
        {
            throw std::invalid_argument("Invalid simulation parameters");
        }
        if (interaction_.r_c <= 0 || interaction.r_c >= (domain_.side_length() / 2.0))
        {
            throw std::invalid_argument("Invalid domain length and/or cutoff distance");
        }

        step_count_ = 0;

        potential_energy_ = kernel_.evaluate(state_, domain_, interaction_);
    }

    void step()
    {
        potential_energy_ =
            integrator_.step(state_, domain_, interaction_, kernel_, dt_, mass_);

        ++step_count_;
    }

    [[nodiscard]] const state::ParticleState<TReal> &state() const
    {
        return state_;
    }

    [[nodiscard]] const domain::PeriodicCube<TReal> &domain() const
    {
        return domain_;
    }

    [[nodiscard]] const physics::LennardJones<TReal> &interaction() const
    {
        return interaction_;
    }

    [[nodiscard]] std::size_t step_count() const
    {
        return step_count_;
    }

    [[nodiscard]] TReal time() const
    {
        return step_count_ * dt_;
    }

    [[nodiscard]] TReal mass() const
    {
        return mass_;
    }

    [[nodiscard]] TReal dt() const
    {
        return dt_;
    }

    [[nodiscard]] TReal potential_energy() const
    {
        return potential_energy_;
    }

    [[nodiscard]] diagnostics::Observables<TReal> observables() const
    {
        diagnostics::Observables<TReal> observables;
        return observables.evaluate(state_, mass_, potential_energy_);
    }
};

} // namespace atomweave::simulation
