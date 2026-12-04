# Particle State Representation

The state object `ParticleState<TReal>` represents the simulated particles in memory.

## Memory Layout

A Structure of Arrays (SoA) layout is used to represent particle states in memory.

```cpp
template <typename TReal> struct VectorSoA
{
    std::vector<TReal> x;
    std::vector<TReal> y;
    std::vector<TReal> z;
};

template <typename TReal> struct ParticleState
{
    VectorSoA<TReal> position;
    VectorSoA<TReal> velocity;
    VectorSoA<TReal> force;

    // ...
}
```

This layout was preferred over the more intuitive Array of Structures (AoS) approach due to its suitability for SIMD and SIMT execution.

Storing individual vector components in contiguous arrays allows multiple values to be loaded into SIMD registers without requiring deinterleaving. It also allows individual components to be accessed without necessarily loading unrelated particle properties into the cache.

The benefits of this representation depend on the access patterns of the computational kernels. Indirect particle indexing may still require gather operations or non-contiguous memory accesses.

The Array of Structures of Arrays (AoSoA) layout was also considered. This approach divides the particle representation into smaller SoA blocks, potentially improving locality while retaining suitability for vectorization.

Comparative performance of these layouts has not yet been investigated.


## Memory Footprint

Each particle requires storage for nine floating-point values, amounting to
$`M = 9 \cdot \operatorname{sizeof}(TReal)`$, bytes.

Assuming IEEE 754 single and double precision representations:

| Particle Count | Single Precision | Double Precision |
|---:|---:|---:|
| 1 | 36 B | 72 B |
| 100 | 3,600 B | 7,200 B |
| 10,000 | 351.56 KiB | 703.13 KiB |
| 1,000,000 | 34.33 MiB | 68.66 MiB |
| 100,000,000 | 3.35 GiB | 6.71 GiB |

These values only include the particles physical state variables.


Container metadata, excess allocation capacity and others are excluded.


## Numerical Precision

Particle state is templated on `TReal`, allowing the same representation to be used with different floating point types.

This is to enable comparisons of numerical accuracy, memory consumption and computational performance across different precisions.

TReal is not yet constrained on this version, thus type safety in this regard is left to the caller.


## State Invariants

The particle state represents a fixed number of physical particles. All nine component arrays must have equal lengths, and corresponding indices must refer to the same particle.

Any operation involving particle reordering must preserve this correspondence across position, velocity and force arrays.

Initialization offsets and bookkeeping are managed externally by the initialization subsystem. The particle state itself does not distinguish between allocated and occupied particle slots.


## Public Interface

### ` explicit ParticleState(std::size_t count) ` 
Constructor for the type, allocates enough space for `count` particles.

### `[[nodiscard]] std::size_t size() const` 
Returns the size of in amount of particles.

### `void set_*(std::size_t index, TReal x, TReal y, TReal z)`
Sets the position, velocity, or force components of the particle at index to (x, y, z), respectively, depending on the setter invoked.