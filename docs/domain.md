# Domain Representation 

The domain object `PeriodicCube<TReal>` is a non-owning geometric object parametrized by a 
side length `L`

providing coordinate and displacement transformations under periodic boundary conditions.  

## Domain Geometry 

For our 3D domain, let us define a canonical coordinate space $\Omega \subset \mathbb{R}^3$ 
such that:

$`\Omega=[0,L)^3`$

Define a periodic extension:

$`x \sim x+L n, \ n \in \mathbb{Z}^3`$

The periodically extended space is mathematically equivalent to a three-dimensional torus:

$`\mathbb{T}_L^3=\mathbb{R}^3/L\mathbb{Z}^3`$

## Domain Wrapping Behavior

### Coordinate Wrapping 

Using our previously defined periodic expansion, we define the mapping $w$: 

$`w(x) = x - L \left\lfloor \frac{x}{L} \right \rfloor`$

This mapping is used by the `PeriodicCube<TReal>` object to map arbitrary coordiantes into
the canonical domain.

### Minimum Image Convention 

Mapping relative displacements to their nearest periodic image:

$`m(d)=d-L\operatorname{round}\left(\frac{d}{L}\right)`$

Despite their mathematical similarity, these are two distinct transformations with different
purposes.

## Domain Invariants 

Domain side length $L$ must always be a finite positive value.

Wrapping coordinates and displacements is the callers responsibility,
domain only functions to compute the aforementioned values, it doesn't modify them. 




## Public Interface

### `explicit PeriodicCube(TReal L)`

Constructor for the type.

A valid $L$ value such that $L > 0 : L \in \mathbb{R}$ is required.

### `TReal wrap_coordinate(TReal x) const`

Wraps the given coordinate into the domain.

### `TReal minimum_image(TReal dx) const`

Wraps the given relative displacement value into its nearest periodic image.


### `TReal side_length() const`

Returns the domain side length $L$

### `TReal volume() const`

Returns the volume of the cubic domain $L^3$ 