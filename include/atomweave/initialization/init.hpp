#pragma once

#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include "diagnostics/observables.hpp"
#include "state/particle_state.hpp"


namespace atomweave::init
{

template <typename TReal, typename TDomain>
void cubic_lattice(state::ParticleState<TReal> &state, std::size_t starting_idx,
                   const TDomain &domain, std::size_t particles_per_axis, TReal center_x,
                   TReal center_y, TReal center_z)
{
    if (!std::isfinite(center_x) || !std::isfinite(center_y) || !std::isfinite(center_z))
    {
        throw std::invalid_argument("Invalid cubic lattice center coordinates");
    }

    if (particles_per_axis == 0 || starting_idx > state.size() ||
        particles_per_axis >
            (state.size() - starting_idx) / particles_per_axis / particles_per_axis)
    {
        throw std::invalid_argument("Invalid cubic lattice dimensions");
    }

    const TReal lattice_spacing = domain.side_length() / particles_per_axis;
    const TReal offset = (static_cast<TReal>(particles_per_axis) - TReal{1}) / TReal{2};

    center_x = domain.wrap_coordinate(center_x);
    center_y = domain.wrap_coordinate(center_y);
    center_z = domain.wrap_coordinate(center_z);

    std::size_t idx = starting_idx;
    for (std::size_t i = 0; i < particles_per_axis; ++i)
    {
        const auto x = domain.wrap_coordinate(center_x + (i - offset) * lattice_spacing);

        for (std::size_t j = 0; j < particles_per_axis; ++j)
        {
            const auto y =
                domain.wrap_coordinate(center_y + (j - offset) * lattice_spacing);

            for (std::size_t k = 0; k < particles_per_axis; ++k, ++idx)
            {
                state.position.x[idx] = x;
                state.position.y[idx] = y;
                state.position.z[idx] =
                    domain.wrap_coordinate(center_z + (k - offset) * lattice_spacing);
            }
        }
    }
}

template <typename TReal, typename TDomain>
void cubic_lattice(state::ParticleState<TReal> &state, std::size_t starting_idx,
                   const TDomain &domain, std::size_t particles_per_axis)
{
    const TReal center = domain.side_length() / TReal{2};

    cubic_lattice(state, starting_idx, domain, particles_per_axis, center, center,
                  center);
}

inline std::int64_t centered_lattice_coord(std::size_t coord,
                                           std::size_t particles_per_diameter)
{
    return static_cast<std::int64_t>(2 * coord + 1) -
        static_cast<std::int64_t>(particles_per_diameter);
}

inline std::size_t spherical_lattice_count(std::size_t particles_per_diameter)
{
    std::size_t count = 0;

    for (std::size_t i = 0; i < particles_per_diameter; ++i)
    {
        for (std::size_t j = 0; j < particles_per_diameter; ++j)
        {
            for (std::size_t k = 0; k < particles_per_diameter; ++k)
            {
                const std::int64_t d_i =
                    centered_lattice_coord(i, particles_per_diameter);
                const std::int64_t d_j =
                    centered_lattice_coord(j, particles_per_diameter);
                const std::int64_t d_k =
                    centered_lattice_coord(k, particles_per_diameter);

                if (static_cast<std::size_t>(d_i * d_i + d_j * d_j + d_k * d_k) <=
                    particles_per_diameter * particles_per_diameter)
                {
                    ++count;
                }
            }
        }
    }
    return count;
}

template <typename TReal, typename TDomain>
void spherical_lattice(state::ParticleState<TReal> &state, std::size_t starting_idx,
                       const TDomain &domain, TReal radius,
                       std::size_t particles_per_diameter, TReal center_x, TReal center_y,
                       TReal center_z)
{
    if (!std::isfinite(center_x) || !std::isfinite(center_y) || !std::isfinite(center_z))
    {
        throw std::invalid_argument("Invalid spherical lattice center coordinates");
    }

    if (particles_per_diameter <= 0 || !std::isfinite(radius) || radius <= 0 ||
        2.0 * radius >= domain.side_length())
    {
        throw std::invalid_argument("Invalid spherical lattice configuration");
    }

    const auto particle_count = spherical_lattice_count(particles_per_diameter);

    if (starting_idx > state.size() || particle_count > state.size() - starting_idx)
    {
        throw std::invalid_argument("State capacity too low for spherical lattice");
    }

    const TReal half_spacing = radius / static_cast<TReal>(particles_per_diameter);

    std::size_t idx = starting_idx;

    for (std::size_t i = 0; i < particles_per_diameter; ++i)
    {
        for (std::size_t j = 0; j < particles_per_diameter; ++j)
        {
            for (std::size_t k = 0; k < particles_per_diameter; ++k)
            {
                const std::int64_t d_i =
                    centered_lattice_coord(i, particles_per_diameter);
                const std::int64_t d_j =
                    centered_lattice_coord(j, particles_per_diameter);
                const std::int64_t d_k =
                    centered_lattice_coord(k, particles_per_diameter);

                if (static_cast<std::size_t>(d_i * d_i + d_j * d_j + d_k * d_k) <=
                    particles_per_diameter * particles_per_diameter)
                {
                    state.position.x[idx] =
                        domain.wrap_coordinate(center_x + half_spacing * d_i);
                    state.position.y[idx] =
                        domain.wrap_coordinate(center_y + half_spacing * d_j);
                    state.position.z[idx] =
                        domain.wrap_coordinate(center_z + half_spacing * d_k);
                    ++idx;
                }
            }
        }
    }
}

template <typename TReal>
void gaussian_velocities(state::ParticleState<TReal> &state, std::size_t start_idx,
                         std::size_t end_idx, TReal temperature, TReal mass,
                         unsigned int seed)
{
    if (start_idx > end_idx || end_idx > state.size() || end_idx - start_idx < 2 ||
        !std::isfinite(mass) || mass <= 0 ||
        !std::isfinite(temperature) || temperature <= 0)
    {
        throw std::invalid_argument("Invalid gaussian state");
    }

    TReal stddev = std::sqrt(temperature / mass);

    std::mt19937 gen(seed);
    std::normal_distribution<TReal> dist(0.0, stddev);

    TReal total_x = 0.0;
    TReal total_y = 0.0;
    TReal total_z = 0.0;

    for (std::size_t i = start_idx; i < end_idx; ++i)
    {
        state.velocity.x[i] = dist(gen);
        total_x += state.velocity.x[i];

        state.velocity.y[i] = dist(gen);
        total_y += state.velocity.y[i];

        state.velocity.z[i] = dist(gen);
        total_z += state.velocity.z[i];
    }

    const auto particle_count = end_idx - start_idx;
    TReal mean_x = total_x / particle_count;
    TReal mean_y = total_y / particle_count;
    TReal mean_z = total_z / particle_count;

    for (std::size_t i = start_idx; i < end_idx; ++i)
    {
        state.velocity.x[i] -= mean_x;
        state.velocity.y[i] -= mean_y;
        state.velocity.z[i] -= mean_z;
    }

    TReal kinetic_energy = 0;
    for (std::size_t i = start_idx; i < end_idx; ++i)
    {
        kinetic_energy += state.velocity.x[i] * state.velocity.x[i] +
                          state.velocity.y[i] * state.velocity.y[i] +
                          state.velocity.z[i] * state.velocity.z[i];
    }
    kinetic_energy *= TReal{0.5} * mass;

    if (!std::isfinite(kinetic_energy) || kinetic_energy <= 0)
    {
        throw std::runtime_error("Non-finite or non-positive kinetic energy");
    }

    TReal scaling_factor = std::sqrt(
        temperature / diagnostics::temperature(kinetic_energy, particle_count));

    for (std::size_t i = start_idx; i < end_idx; ++i)
    {
        state.velocity.x[i] *= scaling_factor;
        state.velocity.y[i] *= scaling_factor;
        state.velocity.z[i] *= scaling_factor;
    }
}

} // namespace atomweave::init
