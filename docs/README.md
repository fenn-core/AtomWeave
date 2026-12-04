# AtomWeave Documentation 

This documentation describes the architecture, numerical formulations, implementation decisions and computational performance of AtomWeave.
It also discusses alternative approaches, known limitations and subjects of future investigation.


## Index

Architecture 
 
1) [Particle state representation](docs/particle_state.md) 
2) [Domain representation](docs/domain.md)


## Structure

| Section           | Description                                                                                 |
| ----------------- | ------------------------------------------------------------------------------------------- |
| Architecture      | Computational modules, data ownership, interfaces and subsystem responsibilities.           |
| Numerical methods | Physical models, mathematical formulations and numerical algorithms.                        |
| Verification      | Analytical references, regression tests and numerical correctness investigations.           |
| Benchmarking      | Benchmark methodology, experimental configurations and reproducibility.                     |
| Performance       | Algorithmic scaling, SIMD execution, memory locality and microarchitectural investigations. |


## Coverage

| Subsystem                     | Description                                          | Documented |
| ----------------------------- | ---------------------------------------------------- | ---------- |
| Particle state representation | Memory layout, precision and state invariants.       | ✓          |
| Periodic cubic domain         | Domain geometry and periodic transformations.        | ✓          |
| Lennard–Jones interaction     | Potential, force and cutoff formulation.             | —          |
| Spatial partitioning          | Cell construction, particle indexing and adjacency.  | —          |
| Force kernels                 | Pair enumeration, evaluation and force accumulation. | —          |
| Velocity Verlet               | Numerical time integration.                          | —          |
| Particle initialization       | Spatial distributions and velocity initialization.   | —          |
| Thermodynamic observables     | Energy, temperature and other diagnostics.           | —          |
| Simulation orchestration      | Computational lifecycle and subsystem coordination.  | —          |
| Output and serialization      | Simulation data and output formats.                  | —          |
