# If you want to add a new method here, feel free to do so.
# Remember to also export the function name in GeoParams.jl (in addition to here)

"""
    AbstractElasticity{T} <: AbstractConstitutiveLaw{T}

Supertype of elastic constitutive laws (e.g. [`ConstantElasticity`](@ref)).
"""
abstract type AbstractElasticity{T} <: AbstractConstitutiveLaw{T} end

export compute_εII, # calculation routines
    compute_εII!,
    compute_τII,
    compute_τII!,
    dεII_dτII,
    dτII_dεII,
    compute_εvol,
    compute_εvol!,
    compute_p,
    compute_p!,
    dεvol_dp,
    dp_dεvol,
    param_info,
    ConstantElasticity, # constant
    SetConstantElasticity, # helper function
    AbstractElasticity,
    isvolumetric,
    iselastic,
    effective_εII, effective_ε

# ConstantElasticity  -------------------------------------------------------
"""
    ConstantElasticity(G, ν, K, E)

Structure that holds parameters for constant, isotropic, linear elasticity.

The constructor throws an `ArgumentError` unless the moduli `G`, `Kb` and `E` are positive and `-1 < ν ≤ 1/2`.
Incompressible elasticity, `ν = 1/2`, has `Kb = Inf`.
"""
@with_kw_noshow struct ConstantElasticity{T, U, U1} <: AbstractElasticity{T}
    G::GeoUnit{T, U} = 5.0e10Pa                                             # Elastic shear modulus
    ν::GeoUnit{T, U1} = 0.5NoUnits                                         # Poisson ratio
    Kb::GeoUnit{T, U} = 2 * G * (1 + ν) / (3 * (1 - 2 * ν))                          # Elastic bulk modulus
    E::GeoUnit{T, U} = 2 * G * (1 + ν)                                  # Elastic Young's modulus

    function ConstantElasticity{T, U, U1}(G, ν, Kb, E) where {T, U, U1}
        p = new{T, U, U1}(G, ν, Kb, E)
        -1 < NumValue(p.ν) <= 0.5 || throw_parameter(p, :ν, "-1 < ν ≤ 1/2")
        for name in (:G, :Kb, :E)
            NumValue(getfield(p, name)) > 0 || throw_parameter(p, name, "$name > 0")
        end
        return p
    end
end

ConstantElasticity(args...) = promote_construct(ConstantElasticity, args...)


# Add multiple dispatch here to allow specifying combinations of 2 elastic parameters (say ν & E), to compute the others
"""
    SetConstantElasticity(; G=nothing, ν=nothing, E=nothing, Kb=nothing)

This allows setting elastic parameters by specifying 2 out of the 4 elastic parameters `G` (Elastic shear modulus), `ν` (Poisson's ratio), `E` (Young's modulus), or `Kb` (bulk modulus).
Supported pairs are (G, ν), (Kb, ν), (E, ν) and (Kb, G). With no arguments, `G = 26 GPa` and `ν = 0.4`.
The given moduli must be positive and `-1 < ν ≤ 1/2`; `ν = 1/2` gives `Kb = Inf` and needs `G` or `E`, and
`Kb = Inf` with `G` gives `ν = 1/2`. Anything else throws an `ArgumentError`.
"""
function SetConstantElasticity(; G = nothing, ν = nothing, E = nothing, Kb = nothing)
    given = count(!isnothing, (G, ν, E, Kb))
    if given == 0
        G, ν = 26.0e9Pa, 0.4
    elseif given != 2
        throw(ArgumentError("SetConstantElasticity needs exactly 2 of G, ν, E, Kb; got $given"))
    end
    if (!isnothing(G) && !isnothing(ν))
        Kb = 2 * G * (1 + ν) / (3 * (1 - 2 * ν))     # Bulk modulus
        E = 2 * G * (1 + ν)                        # Youngs modulus
    elseif (!isnothing(Kb) && !isnothing(ν))
        G = (3 * Kb * (1 - 2 * ν)) / (2 * (1 + ν))
        E = 9 * Kb * G / (3 * Kb + G)              # Youngs modulus
    elseif (!isnothing(E) && !isnothing(ν))
        Kb = E / (3 * (1 - 2 * ν))              # Bulk modulus
        G = E / (2 * (1 + ν))                # Shear modulus
    elseif (!isnothing(Kb) && !isnothing(G))
        GK = G / Kb                              # zero for Kb = Inf
        E = 9 * G / (3 + GK)
        ν = (3 - 2 * GK) / (2 * (3 + GK))        # Poisson's ratio
    else
        throw(ArgumentError("SetConstantElasticity does not support the pair (G, E) or (E, Kb); give ν, or both G and Kb"))
    end

    if !isa(G, Quantity)
        G = G * Pa
    end
    if !isa(ν, Quantity)
        ν = ν * NoUnits
    end
    if !isa(E, Quantity)
        E = E * Pa
    end
    if !isa(Kb, Quantity)
        Kb = Kb * Pa
    end
    Kb, E = uconvert(unit(G), Kb), uconvert(unit(G), E)

    return ConstantElasticity(GeoUnit(G), GeoUnit(ν), GeoUnit(Kb), GeoUnit(E))
end

function param_info(s::ConstantElasticity) # info about the struct
    return MaterialParamsInfo(; Equation = L"Constant elasticity")
end

@inline function isvolumetric(a::ConstantElasticity)
    @unpack_val ν = a
    return ν == 0.5 ? false : true
end

"""
    iselastic(v) -> Bool

Returns `true` if `v` is an elastic constitutive law (an [`AbstractElasticity`](@ref)), and `false`
otherwise.
"""
@inline iselastic(v::AbstractElasticity) = true
@inline iselastic(v) = false

# extractor methods
# @extractors(ConstantElasticity, :Elasticity)

# Calculation routines
"""
    compute_εII(s::ConstantElasticity{_T}, τII; τII_old, dt)

Computes elastic strainrate given the deviatoric stress at the current (`τII`) and old timestep (`τII_old`), for a timestep `dt`:
```math
     \\dot{\\varepsilon}^{el} = \\frac{1}{2 G} \\frac{D \\tau_{II}}{Dt} \\approx \\frac{1}{2 G} \\frac{\\tau_{II} - \\tilde{\\tau}_{II}^{old}}{dt}
```
Note that we here solve the scalar equation, which is sufficient for isotropic cases. In tensor form, it would be

```math
    \\dot{\\varepsilon}^{el}_{ij} = \\frac{1}{2 G} \\frac{\\tau_{ij} - \\tilde{\\tau_{ij}}^{old}}{dt}
```
here ``\\tilde{{\\tau_{ij}}}^{old}`` is the rotated old deviatoric stress tensor to ensure objectivity (this can be done with Jaumann derivative, or also by using the full rotational formula).

"""
@inline function compute_εII(
        a::ConstantElasticity, τII; τII_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(τII)
    τII_old, dt = convert_precision(Tc, τII_old), convert_precision(Tc, dt)
    @unpack_val Tc G = a
    ε_el = (τII - τII_old) / (2 * G * dt)
    return ε_el
end

@inline function dεII_dτII(
        a::ConstantElasticity, τII; τII_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(τII)
    τII_old, dt = convert_precision(Tc, τII_old), convert_precision(Tc, dt)
    @unpack_val Tc G = a
    return inv(2 * G * dt)
end

@inline function compute_τII(
        a::ConstantElasticity, εII; τII_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(εII)
    τII_old, dt = convert_precision(Tc, τII_old), convert_precision(Tc, dt)
    @unpack_val Tc G = a
    τII = 2 * G * dt * εII + τII_old

    return τII
end

@inline function dτII_dεII(
        a::ConstantElasticity, εII; τII_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(εII)
    dt = convert_precision(Tc, dt)
    @unpack_val Tc G = a
    return 2 * G * dt
end

"""
    compute_εII!(ε_el::AbstractArray{_T,N}, s::ConstantElasticity{_T}; τII::AbstractArray{_T,N}, τII_old::AbstractArray{_T,N}, dt::_T, kwargs...)

In-place computation of the elastic shear strainrate for given deviatoric stress invariants at the previous (`τII_old`) and new (`τII`) timestep, as well as the timestep `dt`

```math
     \\dot{\\varepsilon}^{el} = \\frac{1}{2 G} \\frac{D \\tau_{II}}{Dt} \\approx \\frac{1}{2 G} \\frac{\\tau_{II} - \\tau_{II}^{old}}{dt}
```

"""
function compute_εII!(
        ε_el::AbstractArray{T, N},
        p::ConstantElasticity,
        τII::AbstractArray;
        τII_old::AbstractArray{T1, N},
        dt::T,
        kwargs...,
    ) where {N, T, T1}
    for i in each_argument_index(ε_el, τII, τII_old)
        ε_el[i] = compute_εII(p, convert_precision(T, τII[i]); τII_old = argument_at(τII_old, i), dt = dt)
    end
    return nothing
end

"""
    compute_τII!(τII::AbstractArray{_T,N}, s::ConstantElasticity{_T}. ε_el::AbstractArray{_T,N}; τII_old::AbstractArray{_T,N}, dt::_T, kwargs...)

In-place update of the elastic stress for given deviatoric strainrate invariants and stres invariant at the old (`τII_old`) timestep, as well as the timestep `dt`

```math
    \\tau_{II} = 2 G dt \\dot{\\varepsilon}^{el} + \\tau_{II}^{old}
```

"""
function compute_τII!(
        τII::AbstractArray{T, N},
        p::ConstantElasticity,
        ε_el::AbstractArray;
        τII_old::AbstractArray{T1, N},
        dt,
        kwargs...,
    ) where {N, T, T1}
    for i in each_argument_index(τII, ε_el, τII_old)
        τII[i] = compute_τII(p, convert_precision(T, ε_el[i]); τII_old = argument_at(τII_old, i), dt = dt)
    end
    return nothing
end

# Print info
function show(io::IO, g::ConstantElasticity)
    return print(
        io,
        "Linear elasticity with shear modulus: G = $(UnitValue(g.G)), Poisson's ratio: ν = $(UnitValue(g.ν)), bulk modulus: Kb = $(UnitValue(g.Kb)) and Young's module: E=$(UnitValue(g.E))",
    )
end

"""
    compute_εvol(s::ConstantElasticity{_T}, P; P_old, dt)

Computes elastic volumetric strainrate given the pressure at the current (`P`) and old timestep (`P_old`), for a timestep `dt`:
```math
     \\dot{\\vartheta}^{el} = -\\frac{1}{Kb} \\frac{D P}{Dt} \\approx -\\frac{1}{Kb} \\frac{P - \\tilde{P}^{old}}{dt}
```

"""
@inline function compute_εvol(
        a::ConstantElasticity, P; P_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(P)
    P_old, dt = convert_precision(Tc, P_old), convert_precision(Tc, dt)
    @unpack_val Tc Kb = a
    εvol_el = - (P - P_old) / (Kb * dt)
    return εvol_el
end

"""
    dεvol_dp(a::ConstantElasticity, P; P_old, dt, kwargs...)

Returns the derivative of the elastic volumetric strain with respect to pressure, `∂εvol/∂P = -1/(Kb·dt)`,
for the elasticity `a` over time step `dt`.
"""
@inline function dεvol_dp(
        a::ConstantElasticity, P; P_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(P)
    P_old, dt = convert_precision(Tc, P_old), convert_precision(Tc, dt)
    @unpack_val Tc Kb = a
    return - inv(Kb * dt)
end

"""
    compute_p(v, εvol, args)

Returns the pressure produced by the volumetric strain `εvol` for the rheology `v`. For elasticity
`P = -Kb·dt·εvol + P_old`; for a [`Parallel`](@ref) assembly the pressures of the elements are summed.
"""
@inline function compute_p(
        a::ConstantElasticity, εvol; P_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(εvol)
    P_old, dt = convert_precision(Tc, P_old), convert_precision(Tc, dt)
    @unpack_val Tc Kb = a
    P = - Kb * dt * εvol + P_old

    return P
end

"""
    dp_dεvol(a::ConstantElasticity, args)

Returns the derivative of pressure with respect to the volumetric strain, `∂P/∂εvol = -Kb·dt`, for
the elasticity `a` over time step `dt`.
"""
@inline function dp_dεvol(
        a::ConstantElasticity, εvol; P_old = zero(precision(a)), dt = one(precision(a)), kwargs...
    )
    Tc = precision_of(εvol)
    dt = convert_precision(Tc, dt)
    @unpack_val Tc Kb = a
    return -Kb * dt
end

"""
    compute_εvol!(s::ConstantElasticity{_T}, P; P_old, dt)

    In-place computation of the elastic volumetric strainrate given the pressure at the current (`P`) and old timestep (`P_old`), for a timestep `dt`:
```math
    \\dot{\\vartheta}^{el} = -\\frac{1}{Kb} \\frac{D P}{Dt} \\approx -\\frac{1}{Kb} \\frac{P - \\tilde{P}^{old}}{dt}
```

"""
function compute_εvol!(
        εvol_el::AbstractArray{T, N},
        a::ConstantElasticity,
        P::AbstractArray;
        P_old::AbstractArray{T1, N},
        dt,
        kwargs...,
    ) where {N, T, T1}
    for i in each_argument_index(εvol_el, P, P_old)
        εvol_el[i] = compute_εvol(a, convert_precision(T, P[i]); P_old = argument_at(P_old, i), dt = dt)
    end
    return nothing
end

"""
    compute_p!(p::AbstractArray{_T,N}, s::ConstantElasticity{_T}. εvol_el::AbstractArray{_T,N}; P_old::AbstractArray{_T,N}, dt::_T, kwargs...)

In-place update of the elastic pressure for given volumetric strainrate and pressure at the old (`P_old`) timestep, as well as the timestep `dt`

```math
    P = -Kb dt \\dot{\\vartheta}^{el} + P^{old}
```

"""
function compute_p!(
        P::AbstractArray{T, N},
        a::ConstantElasticity,
        εvol_el::AbstractArray;
        P_old::AbstractArray{T2, N},
        dt,
        kwargs...,
    ) where {N, T, T2}
    for i in each_argument_index(P, εvol_el, P_old)
        P[i] = compute_p(a, convert_precision(T, εvol_el[i]); P_old = argument_at(P_old, i), dt = dt)
    end
    return nothing
end

#-------------------------------------------------------------------------

# Computational routines needed for computations with the MaterialParams structure
function compute_εII(s::AbstractMaterialParamsStruct, args)
    if isempty(s.Elasticity)
        return isempty(args) ? 0.0 : zero(typeof(args).types[1])  # return zero if not specified
    else
        return compute_εII(s.Elasticity[1], args.τII; args...)
    end
end

function compute_εvol(s::AbstractMaterialParamsStruct, args)
    if isempty(s.Elasticity)
        return isempty(args) ? 0.0 : zero(typeof(args).types[1])  # return zero if not specified
    else
        return compute_εvol(s.Elasticity[1], args.P; args...)
    end
end

## EFFECTIVE STRAIN RATE (Eij_eff = Eij + Tij/(2 G dt) )

# Single material phase
@inline function _elastic_ε(v::ConstantElasticity, τij_old, dt)
    _T = precision_of(τij_old)
    @unpack_val _T G = v
    return τij_old / (2 * G * dt)
end
@inline _elastic_ε(v, τij_old, dt) = zero(precision_of(τij_old))

@inline effective_ε(εij, v, τij_old, dt) = εij + elastic_ε(v, τij_old, dt)

# Method for staggered grids
@inline function effective_ε(
        εij::NTuple{N, Union{T, NTuple{4, T}}}, v, τij_old::NTuple{N, Union{T1, NTuple{4, T1}}}, dt
    ) where {N, T, T1}
    return ntuple(Val(N)) do i
        Base.@_inline_meta
        @inbounds effective_ε(εij[i], v, τij_old[i], dt)
    end
end

@inline function effective_ε(
        εij::NTuple{N, T}, v, τij_old::NTuple{N, T1}, dt
    ) where {N, T, T1}
    return ntuple(i -> effective_ε(εij[i], v, τij_old[i], dt), Val(N))
end

# 2D wrapper
function effective_ε(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt)
    return effective_ε((εxx, εyy, εxy), v, (τxx_old, τyy_old, τxy_old), dt)
end

"""
    effective_εII(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt)

Returns the second invariant of the effective (visco-elastic) strain rate, which augments the
deviatoric strain-rate components with the stress-rate contribution of the old stresses
`(τxx_old, τyy_old, τxy_old)` for the elasticity in `v` over time step `dt`. The 3D form takes the
full six components.
"""
function effective_εII(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt)
    εxx, εyy, εxy = effective_ε(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt)
    εII = second_invariant(εxx, εyy, εxy)
    return εII
end

# 3D wrapper
function effective_ε(
        εxx,
        εyy,
        εzz,
        εyz,
        εxz,
        εxy,
        v,
        τxx_old,
        τyy_old,
        τzz_old,
        τyz_old,
        τxz_old,
        τxy_old,
        dt,
    )
    return effective_ε(
        (εxx, εyy, εzz, εyz, εxz, εxy),
        v,
        (τxx_old, τyy_old, τzz_old, τyz_old, τxz_old, τxy_old),
        dt,
    )
end

function effective_εII(
        εxx,
        εyy,
        εzz,
        εyz,
        εxz,
        εxy,
        v,
        τxx_old,
        τyy_old,
        τzz_old,
        τyz_old,
        τxz_old,
        τxy_old,
        dt,
    )
    εxx, εyy, εzz, εyz, εxz, εxy = effective_ε(
        εxx,
        εyy,
        εzz,
        εyz,
        εxz,
        εxy,
        v,
        τxx_old,
        τyy_old,
        τzz_old,
        τyz_old,
        τxz_old,
        τxy_old,
        dt,
    )
    εII = second_invariant(εxx, εyy, εzz, εyz, εxz, εxy)
    return εII
end

# Multiple material phases (collocated grid)

@inline effective_ε(εij, v, τij_old, dt, phase::Int64) = εij + elastic_ε(v, τij_old, dt, phase)

# Method for staggered grids
@inline function effective_ε(
        εij::NTuple{N, Union{T, NTuple{4, T}}}, v, τij_old::NTuple{N, Union{T1, NTuple{4, T1}}}, dt, phase::Int64
    ) where {N, T, T1}
    return ntuple(Val(N)) do i
        Base.@_inline_meta
        @inbounds effective_ε(εij[i], v, τij_old[i], dt, phase)
    end
end

@inline function effective_ε(
        εij::NTuple{N, T}, v, τij_old::NTuple{N, T1}, dt, phase::Int64
    ) where {N, T, T1}
    return ntuple(i -> effective_ε(εij[i], v, τij_old[i], dt, phase), Val(N))
end

# 2D wrapper
function effective_ε(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt, phase)
    return effective_ε((εxx, εyy, εxy), v, (τxx_old, τyy_old, τxy_old), dt, phase)
end

function effective_εII(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt, phase)
    εxx, εyy, εxy = effective_ε(εxx, εyy, εxy, v, τxx_old, τyy_old, τxy_old, dt, phase)
    εII = second_invariant(εxx, εyy, εxy)
    return εII
end

# 3D wrapper
function effective_ε(
        εxx,
        εyy,
        εzz,
        εyz,
        εxz,
        εxy,
        v,
        τxx_old,
        τyy_old,
        τzz_old,
        τyz_old,
        τxz_old,
        τxy_old,
        dt,
        phase
    )
    return effective_ε(
        (εxx, εyy, εzz, εyz, εxz, εxy),
        v,
        (τxx_old, τyy_old, τzz_old, τyz_old, τxz_old, τxy_old),
        dt,
        phase
    )
end

function effective_εII(
        εxx,
        εyy,
        εzz,
        εyz,
        εxz,
        εxy,
        v,
        τxx_old,
        τyy_old,
        τzz_old,
        τyz_old,
        τxz_old,
        τxy_old,
        dt,
        phase
    )
    εxx, εyy, εzz, εyz, εxz, εxy = effective_ε(
        εxx,
        εyy,
        εzz,
        εyz,
        εxz,
        εxy,
        v,
        τxx_old,
        τyy_old,
        τzz_old,
        τyz_old,
        τxz_old,
        τxy_old,
        dt,
        phase
    )
    εII = second_invariant(εxx, εyy, εzz, εyz, εxz, εxy)
    return εII
end

## Expand methods for multiple phases in staggered grids
@inline function effective_ε(
        εij::NTuple{N, Union{Any, NTuple{4}}}, v, τij_old::NTuple{N, Union{Any, NTuple{4}}}, dt, phases::NTuple{N, Union{Integer, NTuple{4, Integer}}}
    ) where {N}
    return ntuple(Val(N)) do i
        Base.@_inline_meta
        @inbounds effective_ε(εij[i], v, τij_old[i], dt, phases[i])
    end
end

@inline function effective_ε(
        εij::NTuple{N}, v, τij_old::NTuple{N}, dt, phases::NTuple{N, Union{Integer, NTuple{4, Integer}}}
    ) where {N}
    return ntuple(i -> effective_ε(εij[i], v, τij_old[i], dt, phases[i]), Val(N))
end
