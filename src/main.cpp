#include <filesystem>
#include <iostream>
#include "domain/periodic_cube.hpp"
#include "dynamics/velocity_verlet.hpp"
#include "initialization/init.hpp"
#include "io/writers.hpp"
#include "kernel/cell_scalar.hpp"
#include "physics/lennard_jones.hpp"
#include "simulation/simulation.hpp"
#include "state/particle_state.hpp"
#include "tomlplusplus/toml.hpp"


int main()
{
    using namespace atomweave;

    const std::size_t particles_per_diameter = 9;
    const double radius = 5.4;
    const double temperature = 0.25;
    const double mass = 1.0;
    const std::size_t steps = 10000;
    const std::size_t output_interval = 25;

    state::ParticleState<double> state(
        init::spherical_lattice_count(particles_per_diameter));
    physics::LennardJones lennard_jones(1.0, 1.0, 2.5);
    domain::PeriodicCube periodic_cube(24.0);
    kernel::CellScalar kernel(periodic_cube, lennard_jones, 3.0);

    dynamics::VelocityVerlet<double, decltype(periodic_cube), decltype(lennard_jones),
                             decltype(kernel)> velocity_verlet;

    const double center = periodic_cube.side_length() / 2.0;
    init::spherical_lattice(state, 0, periodic_cube, radius, particles_per_diameter,
                            center, center, center);
    init::gaussian_velocities(state, 0, state.size(), temperature, mass, 42);

    simulation::Simulation simulation_0 = simulation::Simulation(
        state, periodic_cube, lennard_jones, kernel, velocity_verlet, mass, 0.002);

    std::filesystem::path repo_root =
        std::filesystem::current_path().parent_path().parent_path();

    std::filesystem::path output_path = repo_root / "results";

    io::RunOutput output(output_path, "cool_sphere");

    for (std::size_t i = 0; i < steps; ++i)
    {
        if (i % output_interval == 0)
            output.write(simulation_0);

        simulation_0.step();
    }

    output.write(simulation_0);
}
