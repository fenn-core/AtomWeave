#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include "domain/periodic_cube.hpp"
#include "dynamics/velocity_verlet.hpp"
#include "initialization/init.hpp"
#include "io/config.hpp"
#include "io/writers.hpp"
#include "kernel/cell_scalar.hpp"
#include "physics/lennard_jones.hpp"
#include "simulation/simulation.hpp"
#include "state/particle_state.hpp"

int main(int argc, char *argv[])
{
    using namespace atomweave;

    if (argc != 2)
    {
        std::cerr << "Usage: atomweave <config.toml>\n";
        return 1;
    }

    const auto config = io::read_config<double>(argv[1]);

    if (config.precision != "double" || config.kernel != "cell_scalar" ||
        config.interaction_model != "lennard_jones")
    {
        throw std::invalid_argument("Unsupported simulation configuration");
    }

    if (config.cluster_radii.empty())
    {
        throw std::invalid_argument("At least one cluster is required");
    }

    std::size_t particle_count = 0;

    for (auto p : config.particles_per_diameter)
        particle_count += init::spherical_lattice_count(p);

    state::ParticleState<double> state(particle_count);

    physics::LennardJones lennard_jones(config.sigma, config.epsilon, config.cutoff);

    domain::PeriodicCube periodic_cube(config.box_length);

    kernel::CellScalar kernel(periodic_cube, lennard_jones, config.search_radius);

    dynamics::VelocityVerlet<double, decltype(periodic_cube), decltype(lennard_jones),
                             decltype(kernel)>
        velocity_verlet;

    std::size_t offset = 0;

    for (std::size_t i = 0; i < config.cluster_radii.size(); ++i)
    {
        if (config.cluster_types[i] != "sphere")
        {
            throw std::invalid_argument("Unsupported cluster type");
        }

        if (config.seeds[i] > std::numeric_limits<unsigned int>::max())
        {
            throw std::invalid_argument("Cluster seed exceeds supported range");
        }

        const auto p = config.particles_per_diameter[i];
        const auto count = init::spherical_lattice_count(p);
        const auto &center = config.cluster_centers[i];
        const auto &velocity = config.bulk_velocities[i];

        init::spherical_lattice(state, offset, periodic_cube, config.cluster_radii[i], p,
                                center[0], center[1], center[2]);

        init::gaussian_velocities(state, offset, offset + count, config.temperatures[i],
                                  config.mass, static_cast<unsigned int>(config.seeds[i]));

        for (std::size_t j = offset; j < offset + count; ++j)
        {
            state.set_velocity(j, state.velocity.x[j] + velocity[0],
                               state.velocity.y[j] + velocity[1],
                               state.velocity.z[j] + velocity[2]);
        }

        offset += count;
    }

    simulation::Simulation simulation_0(std::move(state), periodic_cube, lennard_jones,
                                        kernel, velocity_verlet, config.mass, config.dt);

    io::RunOutput output(std::filesystem::path(config.output_directory),
                         config.output_name, true, true, config.csv_interval,
                         config.xyz_interval);

    output.write(simulation_0);

    for (std::size_t i = 0; i < config.steps; ++i)
    {
        simulation_0.step();
        output.write(simulation_0);
    }

    return 0;
}
