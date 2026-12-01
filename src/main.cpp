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


int main()
{
    using namespace atomweave;

    state::ParticleState<double> state(8000);
    physics::LennardJones lennard_jones(1.0, 1.0, 2.5);
    domain::PeriodicCube periodic_cube(24.0);
    kernel::CellScalar kernel(periodic_cube, lennard_jones, 3.0);

    dynamics::VelocityVerlet<double, kernel::CellScalar<double>> velocity_verlet;

    init::cubic_lattice(state, 24.0, 20);
    init::gaussian_velocities(state, 1.0, 1.5, 42);

    simulation::Simulation simulation_0 = simulation::Simulation(
        state, periodic_cube, lennard_jones, kernel, velocity_verlet, 1.0, 0.001);

    std::filesystem::path repo_root =
        std::filesystem::current_path().parent_path().parent_path();

    std::filesystem::path output_path = repo_root / "results";

    io::RunOutput output(output_path, "lattice_disordering");

    for (std::size_t i = 0; i < 5000; ++i)
    {
        if (i % 25 == 0)
            output.write(simulation_0);

        simulation_0.step();
    }

    output.write(simulation_0);
}