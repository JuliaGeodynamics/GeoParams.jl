# RheologyCalculator.jl

[RheologyCalculator.jl](https://github.com/JuliaGeodynamics/RheologyCalculator.jl) solves
the local nonlinear systems of composite rheologies (series and parallel combinations of
viscous, elastic and plastic elements) with Newton iterations. GeoParams rheologies can be
solved with it once the package is loaded:

```julia
using GeoParams, RheologyCalculator
```

This activates a package extension that provides [`to_rcmodel`](@ref) and
[`compute_τII_rc`](@ref). The GeoParams computational routines (`compute_τII`,
`compute_εII`, …) are unchanged and remain available alongside.

## Conversion

[`to_rcmodel`](@ref) converts a GeoParams rheology into a RheologyCalculator model:

| GeoParams | RheologyCalculator |
|---|---|
| creep laws (`DislocationCreep`, `DiffusionCreep`, `PeierlsCreep`, `LinearViscous`, …, `CustomRheology`) | wrapped viscous element that evaluates the GeoParams flow law |
| `ConstantElasticity` with `ν = 0.5` | `IncompressibleElasticity(G)` |
| `ConstantElasticity` with `ν < 0.5` | `Elasticity(G, Kb)` |
| `DruckerPrager` | `DruckerPrager(C, ϕ, Ψ, 0)` (no regularization) |
| `DruckerPrager_regularised` | `DruckerPrager(C, ϕ, Ψ, η_vp)` |
| `DruckerPragerCap` | `DruckerPragerCap(; C, ϕ, ψ = Ψ, η_vp, Pt = pT)` |
| `CompositeRheology` | `SeriesModel` |
| `Parallel` | `ParallelModel` |
| `MaterialParams` | its `CompositeRheology` |

Creep laws keep their GeoParams implementation, including the `Apparatus` correction of
laboratory data. Strain softening is evaluated at conversion time from `args.EII`. Any
other type throws an `ArgumentError`.

## Computing stresses

[`compute_τII_rc`](@ref) takes the same arguments as `compute_τII`. GeoParams' `τII_old`
and `P_old` become the stress and pressure history of the elastic elements:

```@example rc
using GeoParams, RheologyCalculator

dislocation = SetDislocationCreep(GeoParams.Dislocation.dry_olivine_Hirth_2003)
maxwell = CompositeRheology(dislocation, ConstantElasticity())
args = (; T = 1400.0, P = 1.0e9, dt = 1.0e11, τII_old = 1.0e6)

compute_τII_rc(maxwell, 1.0e-15, args), compute_τII(maxwell, 1.0e-15, args)
```

Keyword arguments are passed to `RheologyCalculator.solve` (for instance `atol`, `rtol`,
`itermax`). For full control, including tensor inputs and tangent operators, build the
model with [`to_rcmodel`](@ref) and use the RheologyCalculator API directly.

```@docs
to_rcmodel
compute_τII_rc
```
