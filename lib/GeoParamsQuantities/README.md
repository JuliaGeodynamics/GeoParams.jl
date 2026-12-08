# GeoParamsQuantities.jl

`GeoParamsQuantities` provides units and nondimensionalization for
[`GeoParams.jl`](https://github.com/JuliaGeodynamics/GeoParams.jl) over a choice of unit
backends. Unitful is the default backend and ships with the package; DynamicQuantities support
is loaded by an extension when `DynamicQuantities` is available.

A single `GeoUnit{T, U}` serves both backends. The unit type `U` identifies the backend, so
values from either can flow through the same generic code without conversion.

## Quick start

```julia
import GeoParamsQuantities as Q

scales = Q.GEO_units(;
    length = 1000 * Q.km,
    temperature = 1000 * Q.C,
    stress = 10 * Q.MPa,
    viscosity = 1.0e20 * Q.Pas,
)

velocity = 3 * Q.cm / Q.yr
velocity_nd = Q.nondimensionalize(velocity, scales)
velocity_again = Q.dimensionalize(velocity_nd, Q.cm / Q.yr, scales)
```

`GEO_units`, `SI_units`, and `NO_units` construct characteristic scales. `GeoUnit` retains a
value's physical dimensions while it is nondimensional, allowing `dimensionalize` to restore it
later. Scalar, array, tuple, arithmetic, display, and `@unpack_val`/`@unpack_units` workflows are
supported.

The exported unit constants (`km`, `MPa`, ...) are Unitful values, and `GEO_units()` and
`SI_units()` return Unitful-backed scales unless a backend is passed explicitly.

## Development

From the repository root:

```sh
julia --project=lib/GeoParamsQuantities --startup-file=no -e 'using Pkg; Pkg.test()'
```

The package is independently versioned under `lib/GeoParamsQuantities`, requires Julia 1.10 or
later, and is tested independently in the repository CI.
