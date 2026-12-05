# AtomWeave

[![Linux CI](https://github.com/fenn-core/AtomWeave/actions/workflows/ci.yml/badge.svg)](https://github.com/fenn-core/AtomWeave/actions/workflows/ci.yml)

A high-performance molecular dynamics engine written in C++20, focusing on architecture-aware optimization. The goal is to provide a testbed for multithreading and SIMD performance investigations, including comparisons between compiler-generated vectorized code and handwritten intrinsics.

## Current State

v0.1.0 provides the computational foundations of AtomWeave.

It includes pure C++20 implementations of pair-force kernels, a force-shifted Lennard–Jones interaction model, and a periodic cubic domain with spatial partitioning.

## Repository Layout

```
.
├── include/
│   └── atomweave/     # Source templates
├── src/               # Main executable source
│   └── main.cpp
├── tests/             # Validation and correctness tests
├── plots/             # Generated plots
├── results/           # Simulation output
├── tools/
│   └── analysis/      # Python analysis and plotting tools
├── docs/              # Project documentation
├── CMakeLists.txt
├── CMakePresets.json
├── LICENSE            # MIT License
└── README.md
```

## Documentation

The docs are organized by subsystem. See the [documentation index](docs/README.md) for an overview.

## Next Objective

Implement AVX2 and AVX-512 versions of the force kernels using intrinsics, and benchmark them against the existing compiler-optimized implementations.

## Third-Party Dependencies

- [toml++](https://github.com/marzer/tomlplusplus) — TOML parsing,
  licensed under the MIT License.
  See [license](include/tomlplusplus/LICENSE).

## License

Licensed under the [MIT License](LICENSE).

