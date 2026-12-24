module Density

# This implements different methods to compute density
#
# If you want to add a new method here, feel free to do so.
# Remember to also export the function name in GeoParams.jl (in addition to here)

using Adapt
using Parameters, Unitful, LaTeXStrings, MuladdMacro
using ForwardDiff: Dual, value, partials
using ..Units
using ..PhaseDiagrams
using GeoParams: AbstractMaterialParam, AbstractMaterialParamsStruct, @extractors, add_extractor_functions, AbstractPhaseDiagramsStruct
using GeoParams: fastpow, pow_check, @pow
import ..Units: isdimensional
using ..MaterialParameters: No_MaterialParam, MaterialParamsInfo
import Base.show, GeoParams.param_info
using GeoParams: LinearInterpolator, interpolate, interpolate_field

include("../Computations.jl")

"""
    AbstractDensity{T} <: AbstractMaterialParam

Supertype of density parameterizations (e.g. [`ConstantDensity`](@ref), [`PT_Density`](@ref)).
"""
abstract type AbstractDensity{T} <: AbstractMaterialParam end

"""
    ConduitDensity{T} <: AbstractDensity{T}

Supertype of density parameterizations for volcanic conduit flow.
"""
abstract type ConduitDensity{T} <: AbstractDensity{T} end

# Parameter check, called on the new law by the inner constructors so that every way of building
# or copying a law passes through it.
function check_positive(p, names::Vararg{Symbol})
    for name in names
        v = getfield(p, name)
        0 < NumValue(v) < Inf ||
            throw(ArgumentError("$(nameof(typeof(p))) requires $name > 0; got $name = $(UnitValue(v))"))
    end
    return nothing
end

function check_nonnegative(p, name::Symbol)
    v = getfield(p, name)
    0 <= NumValue(v) < Inf ||
        throw(ArgumentError("$(nameof(typeof(p))) requires a finite $name ≥ 0; got $name = $(UnitValue(v))"))
    return nothing
end

# Outside [0, 1] a mixture has a negative amount of one of its constituents.
function check_fraction(p, names::Vararg{Symbol})
    for name in names
        v = getfield(p, name)
        0 <= NumValue(v) <= 1 ||
            throw(ArgumentError("$(nameof(typeof(p))) requires 0 ≤ $name ≤ 1; got $name = $(UnitValue(v))"))
    end
    return nothing
end

# Zero density of the type that a law gives for the pressure and temperature in `args`, which is a
# dual number if one of them is, in the widest precision of the three. `ρ` sets the unit.
@inline function zero_density(ρ, args)
    P, T = get(args, :P, 0), get(args, :T, 0)
    Tc = precision_of((ρ, P, T))
    return zero(ρ) * convert_precision(Tc, one(P)) * convert_precision(Tc, one(T))
end

export compute_density, # calculation routines
    compute_density!, # in place calculation
    compute_density_ratio,
    param_info, # info about the parameters
    AbstractDensity,
    ConduitDensity,
    ConstantDensity, # constant
    PT_Density, # P & T dependent density
    Compressible_Density, # Compressible density
    T_Density, # T dependent density
    Vector_Density, # Vector with density
    MeltDependent_Density, # Melt dependent density
    BubbleFlow_Density, # Bubble flow density
    GasPyroclast_Density, # Gas-Pyroclast mixture density
    RedlichKwong_Density, # Modified Redlich-Kwong gas EOS (Huber et al. 2010)
    IdealGas_Density, # Ideal-gas EOS
    HalbachChatterjee_Density, # H2O gas, empirical Redlich-Kwong EOS (Halbach & Chatterjee 1982)
    ThreePhase_Density, # melt + crystal + gas mixture density
    Melt_DensityX,
    get_α

# Define "empty" computational routines in case nothing is defined
function compute_density!(
        rho, s::No_MaterialParam{_T}; P::_T1 = 0.0e0, T::_T2 = 0.0e0
    ) where {_T, _T1, _T2}
    return zero(_T)
end
function compute_density(s::No_MaterialParam{_T}; P::_T1 = 0.0e0, T::_T2 = 0.0e0) where {_T, _T1, _T2}
    return zero(_T)
end

# Constant Density -------------------------------------------------------
"""
    ConstantDensity(ρ=2900kg/m^3)

Set a constant density:
```math
    \\rho  = cst
```
where ``\\rho`` is the density [``kg/m^3``].
"""
@with_kw_noshow struct ConstantDensity{_T, U} <: AbstractDensity{_T}
    ρ::GeoUnit{_T, U} = 2900.0kg / m^3 # density
end
ConstantDensity(args...) = promote_construct(ConstantDensity, args...)
isdimensional(s::ConstantDensity) = isdimensional(s.ρ)

@inline function (ρ::ConstantDensity)(; P = 0, T = 0, args...)
    (P isa Quantity || T isa Quantity) && return UnitValue(ρ.ρ)
    return convert_precision(precision_of((; P, T)), ρ.ρ.val)
end
@inline (ρ::ConstantDensity)(args) = ρ(; args...)
@inline compute_density(s::ConstantDensity{_T}, args) where {_T} = s(; args...)
@inline compute_density(s::ConstantDensity{_T}) where {_T} = s()

# This assumes that density always has a single parameter. If that is not the case, we will have to extend this (to be done)
function param_info(s::ConstantDensity) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho = cst")
end

# Calculation routines
function compute_density!(rho::AbstractArray, s::ConstantDensity; kwargs...)
    Tc = precision_of(rho)
    @unpack_val Tc ρ = s
    rho[:] .= ρ
    return nothing
end

function compute_density!(rho::AbstractArray, s::ConstantDensity, args)
    return compute_density!(rho, s; args...)
end

# Print info
function show(io::IO, g::ConstantDensity)
    return print(io, "Constant density: ρ=$(UnitValue(g.ρ))")
end
#-------------------------------------------------------------------------

# Pressure & Temperature dependent density -------------------------------
"""
    PT_Density(ρ0=2900kg/m^3, α=3e-5/K, β=1e-9/Pa, T0=0C, P0=0MPa)

Set a pressure and temperature-dependent density:
```math
    \\rho  = \\rho_0 (1.0 - \\alpha (T-T_0) + \\beta  (P-P_0) )
```
where ``\\rho_0`` is the density [``kg/m^3``] at reference temperature ``T_0`` and pressure ``P_0``,
``\\alpha`` is the temperature dependence of density and ``\\beta`` the pressure dependence.
The law is linear and has no lower bound: the density is negative where ``\\alpha (T-T_0) > 1 + \\beta (P-P_0)``.
"""
@with_kw_noshow struct PT_Density{_T, U1, U2, U3, U4, U5} <: AbstractDensity{_T}
    ρ0::GeoUnit{_T, U1} = 2900.0kg / m^3 # density
    α::GeoUnit{_T, U2} = 3.0e-5 / K       # T-dependence of density
    β::GeoUnit{_T, U3} = 1.0e-9 / Pa      # P-dependence of density
    T0::GeoUnit{_T, U4} = 0.0C           # Reference temperature
    P0::GeoUnit{_T, U5} = 0.0MPa         # Reference pressure
end
PT_Density(args...) = promote_construct(PT_Density, args...)
isdimensional(s::PT_Density) = isdimensional(s.ρ0)

function param_info(s::PT_Density) # info
    return MaterialParamsInfo(;
        Equation = L"\rho = \rho_0(1.0-\alpha (T-T_0) + \beta (P-P_0))"
    )
end

# Calculation routine
@inline function (ρ::PT_Density)(; P::Number = 0.0e0, T::Number = 0.0e0, kwargs...)
    Tc = precision_of(P)
    T = convert_precision(Tc, T)
    @unpack_like T Tc ρ0, α, β, P0, T0 = ρ

    return @muladd ρ0 * (1 - α * (T - T0) + β * (P - P0))
end

@inline (ρ::PT_Density)(args) = ρ(; args...)
@inline compute_density(s::PT_Density, args) = s(args)

# Print info
function show(io::IO, g::PT_Density)
    return print(
        io,
        "P/T-dependent density: ρ0=$(UnitValue(g.ρ0)), α=$(UnitValue(g.α)), β=$(UnitValue(g.β)), T0=$(UnitValue(g.T0)), P0=$(UnitValue(g.P0))",
    )
end
#-------------------------------------------------------------------------

# Pressure-dependent density -------------------------------
"""
    Compressible_Density(ρ0=2900kg/m^3, β=1e-9/Pa, P0=0MPa)

Set a pressure-dependent density:
```math
    \\rho  = \\rho_0 \\exp(β*(P - P\\_0))
```
where ``\\rho_0`` is the density [``kg/m^3``] at reference pressure ``P_0`` and ``\\beta`` the pressure dependence.
"""
@with_kw_noshow struct Compressible_Density{_T, U1, U2, U3} <: AbstractDensity{_T}
    ρ0::GeoUnit{_T, U1} = 2900.0kg / m^3 # density
    β::GeoUnit{_T, U2} = 1.0e-9 / Pa     # P-dependence of density
    P0::GeoUnit{_T, U3} = 0.0MPa         # Reference pressure
end
Compressible_Density(args...) = promote_construct(Compressible_Density, args...)
isdimensional(s::Compressible_Density) = isdimensional(s.ρ0)

function param_info(s::Compressible_Density) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho = \rho_0\exp(\beta*(P-P_0))")
end

function (s::Compressible_Density)(; P = 0.0e0, kwargs...)
    Tc = precision_of(P)
    @unpack_like P Tc ρ0, β, P0 = s

    return ρ0 * exp(β * (P - P0))
end

@inline (s::Compressible_Density)(args) = s(; args...)
@inline compute_density(s::Compressible_Density, args) = s(args)

# Print info
function show(io::IO, g::Compressible_Density)
    return print(
        io,
        "Compressible density: ρ0=$(UnitValue(g.ρ0)), β=$(UnitValue(g.β)), P0=$(UnitValue(g.P0))",
    )
end
#-------------------------------------------------------------------------

# Temperature-dependent density -------------------------------
"""
    T_Density(ρ0=2900kg/m^3, α=3e-5/K, T0=273.15K)

Set a temperature-dependent density:
```math
    \\rho  = \\rho_0 (1 - \\alpha * (T - T\\_0) )
```
where ``\\rho_0`` is the density [``kg/m^3``] at reference temperature ``T_0`` and ``\\alpha`` the temperature dependence.
"""
@with_kw_noshow struct T_Density{_T, U1, U2, U3} <: AbstractDensity{_T}
    ρ0::GeoUnit{_T, U1} = 2900.0kg / m^3 # density
    α::GeoUnit{_T, U2} = 3.0e-5 / K       # T-dependence of density
    T0::GeoUnit{_T, U3} = 273.15K        # Reference temperature
end
T_Density(args...) = promote_construct(T_Density, args...)
isdimensional(s::T_Density) = isdimensional(s.ρ0)

function param_info(s::T_Density) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho = \rho_0*(1 - \alpha*(T-T_0))")
end

function (s::T_Density)(; T = 0.0e0, kwargs...)
    Tc = precision_of(T)
    @unpack_like T Tc ρ0, α, T0 = s

    return @muladd ρ0 * (1 - α * (T - T0))
end

@inline (s::T_Density)(args) = s(; args...)
@inline compute_density(s::T_Density, args) = s(args)

# Print info
function show(io::IO, g::T_Density)
    return print(
        io,
        "Temperature dependent density:  ρ = $(UnitValue(g.ρ0))(1 - $(UnitValue(g.α))(T-$(UnitValue(g.T0))))",
    )
end
#-------------------------------------------------------------------------

# Melt-dependent density -------------------------------------------------
"""
    MeltDependent_Density(ρsolid=ConstantDensity(), ρmelt=ConstantDensity())

If we use a single phase code the average density of a partially molten rock is
```math
    \\rho  = \\phi \\rho_{\\textrm{melt}} + (1-\\phi) \\rho_{\\textrm{solid}}
```
where ``\\rho`` is the average density [``kg/m^3``], ``\\rho_{\\textrm{melt}}`` the melt density, ``\\rho_{\\textrm{solid}} `` the solid density and ``\\phi`` the melt fraction.

Note that any density formulation can be used for melt and solid.
"""
@with_kw_noshow struct MeltDependent_Density{_T, U, S1 <: AbstractDensity, S2 <: AbstractDensity} <: AbstractDensity{_T}
    ρsolid::S1 = ConstantDensity(ρ = 2900kg / m^3) # density of the solid
    ρmelt::S2 = ConstantDensity(ρ = 2200kg / m^3)  # density of the melt
    ρ::GeoUnit{_T, U} = 2900.0kg / m^3          # to keep track on whether this struct is dimensional or not
end

MeltDependent_Density(args...) = promote_construct(MeltDependent_Density, args...)
isdimensional(s::MeltDependent_Density) = isdimensional(s.ρsolid)

# This assumes that density always has a single parameter. If that is not the case, we will have to extend this (to be done)
function param_info(s::MeltDependent_Density) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho =  \phi \rho_{\textrm{melt}} + (1-\phi) \rho_{\textrm{solid}}")
end

# Calculation routines
function (rho::MeltDependent_Density{_T})(; ϕ = 0.0e0, kwargs...) where {_T}
    ρsolid = compute_density(rho.ρsolid, kwargs)
    ρmelt = compute_density(rho.ρmelt, kwargs)

    return @muladd ϕ * ρmelt + (1 - ϕ) * ρsolid
end

@inline (s::MeltDependent_Density)(args) = s(; args...)
@inline compute_density(s::MeltDependent_Density, args) = s(args)

# Print info
function show(io::IO, g::MeltDependent_Density)
    return print(io, "Melt dependent density: ρ = (1-ϕ)*ρsolid + ϕ*ρmelt; ρsolid=$(g.ρsolid); ρmelt=$(g.ρmelt)")
end
#-------------------------------------------------------------------------

# Conduit densities -------------------------------------------------
"""
    BubbleFlow_Density(ρmelt=ConstantDensity(ρ=2200kg/m^3), ρgas=ConstantDensity(ρ=1kg/m^3), c0=0.0, a=4.1e-6Pa^(-1//2))

Defines the BubbleFlow_Density as described in Slezin (2003) with a default gas solubility constant of 0.0041MPa``^{-1/2}`` used in e.g. Sparks et al. (1978)
```math
    \\rho = \\frac{1}{\\frac{c_0 - c}{\\rho_g} + \\frac{1-(c_0-c)}{\\rho_m}}
```
with
```math
c =
\\begin{cases}
   aP^{1/2} & \\text{for } P < \\frac{c_0^2}{a^2} \\\\
    c_0 & \\text{for } P \\geq \\frac{c_0^2}{a^2}
\\end{cases}
```
# Arguments
- `ρmelt`: Density of the melt
- `ρgas`: Density of the gas
- `c0`: Total volatile content, a mass fraction between 0 and 1
- `a`: Gas solubility constant (default: 4.1e-6Pa``^{-1/2}``) (after Sparks et al., 1978)

Possible values for a are 3.2e-6-6.4e-6Pa``^{-1/2}`` where the lower value corresponds to mafic magmas at rather large pressures (400-600MPa) and the higher value to felsic magmas at low pressures (0 to 100-200MPa) (after Slezin (2003))

`ρmelt` and `ρgas` receive the same arguments as the mixture, so an equation of state is evaluated at its `P` and
`T`. Both densities must be positive there. `ρgas` is only evaluated if there is free gas, `c < c0`: from the cutoff
on the density is that of the melt, whatever the gas law returns.

The law is stated for `P ≥ 0`. `a` must not be negative; with `a = 0` all volatiles are free gas at any pressure.
A call with a plain number for `P` uses the stored value of `a` as given, so `a` must then be in SI units
(`4.1e-6Pa^(-1//2)`, not `0.0041MPa^(-1//2)`) or the law nondimensionalized.

# Example
```jldoctest
julia> rheology = SetMaterialParams(;
           Phase = 1,
           CreepLaws = (PowerlawViscous(), LinearViscous(; η = 1e21Pa * s)),
           Gravity = ConstantGravity(; g = 9.81m / s^2),
           Density = BubbleFlow_Density(;
               ρmelt = ConstantDensity(ρ = 2900kg / m^3),
               ρgas = ConstantDensity(ρ = 1kg / m^3),
               c0 = 0.0,
               a = 0.0041MPa^(-1 // 2),
           ),
       );

julia> rheology.Density[1]
Bubble flow density: ρ = 1/((c0-c)/ρgas + (1-(c0-c))/ρmelt); ρmelt=Constant density: ρ=2900.0 kg m⁻³·⁰; ρgas=Constant density: ρ=1.0 kg m⁻³·⁰; c0=0.0; a=0.0041 MPa⁻⁰·⁵
```

# References
- Slezin, Yu. B. (2003), The mechanism of volcanic eruptions (a steady state approach), Journal of Volcanology and Geothermal Research, 122, 7-50, https://doi.org/10.1016/S0377-0273(02)00464-X
- Sparks, R. S. J.(1978), The dynamics of bubble formation and growth in magmas: A review and analysis, Journal of Volcanology and Geothermal Research, 3, 1-37, https://doi.org/10.1016/0377-0273(78)90002-1
"""
@with_kw_noshow struct BubbleFlow_Density{_T, U1, U2, U3, S1 <: AbstractDensity, S2 <: AbstractDensity} <: ConduitDensity{_T}
    ρmelt::S1 = ConstantDensity(ρ = 2200kg / m^3)   # density of the melt
    ρgas::S2 = ConstantDensity(ρ = 1kg / m^3)       # density of the gas
    c0::GeoUnit{_T, U1} = 0.0e0 * NoUnits         # total volatile content
    a::GeoUnit{_T, U2} = 4.1e-6Pa^(-1 // 2)         # gas solubility constant
    ρ::GeoUnit{_T, U3} = 2900.0kg / m^3          # to keep track on whether this struct is dimensional or not

    function BubbleFlow_Density{_T, U1, U2, U3, S1, S2}(ρmelt, ρgas, c0, a, ρ) where {_T, U1, U2, U3, S1, S2}
        p = new{_T, U1, U2, U3, S1, S2}(ρmelt, ρgas, c0, a, ρ)
        check_fraction(p, :c0)
        check_nonnegative(p, :a)
        return p
    end
end

BubbleFlow_Density(args...) = promote_construct(BubbleFlow_Density, args...)
isdimensional(s::BubbleFlow_Density) = isdimensional(s.ρmelt)

function param_info(s::BubbleFlow_Density) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho = 1/((c_0-c)/\rho_g + (1-(c_0-c))/\rho_m)")
end

# Calculation routines
@inline function (rho::BubbleFlow_Density)(; P = 0.0e0, kwargs...)
    Tc = precision_of(P)
    args = (; P, kwargs...)
    ρmelt = compute_density(rho.ρmelt, args)
    @unpack_like P Tc c0, a = rho

    if iszero(a)
        c = zero(c0)   # the cutoff is infinite, and the slope of a * sqrt(P) at P = 0 would be NaN
    elseif P < c0^2 / a^2
        c = a * sqrt(abs(P))
    else
        c = c0
    end

    # Without free gas the density must not depend on ρgas, which can be zero or NaN at this state.
    # The typed zero gives all branches one type when P or T is a dual number.
    ρ0 = zero_density(ρmelt, args)
    iszero(c0 - c) && return ρmelt + ρ0
    ρgas = compute_density(rho.ρgas, args)
    return inv((c0 - c) / ρgas + (1 - (c0 - c)) / ρmelt) + ρ0
end

@inline (s::BubbleFlow_Density)(args) = s(; args...)
@inline compute_density(s::BubbleFlow_Density, args) = s(args)

# Print info
function show(io::IO, g::BubbleFlow_Density)
    return print(io, "Bubble flow density: ρ = 1/((c0-c)/ρgas + (1-(c0-c))/ρmelt); ρmelt=$(g.ρmelt); ρgas=$(g.ρgas); c0=$(UnitValue(g.c0)); a=$(UnitValue(g.a))")
end

# Gas-Pyroclast mixture density
"""
    GasPyroclast_Density(ρmelt=ConstantDensity(ρ=2200kg/m^3), ρgas=ConstantDensity(ρ=1kg/m^3), δ=0.0, β=0.0)

Defines the GasPyroclast_Density as described in Slezin (2003) with a default volume fraction of free gas in the flow of 0.0
This is also used to model partly destroyed foam in the conduit.

```math
    \\rho = \\rho_g\\delta + \\rho_p(1 - \\delta)
```
with
```math
    \\rho_p = \\rho_m(1 - \\beta) + \\rho_g\\beta \\approx \\rho_m(1 - \\beta)
```
The law uses the approximation, which neglects the mass of the enclosed gas. The density is therefore too low by
``\\rho_g\\beta(1 - \\delta)``, and it is below ``\\rho_g`` where ``\\beta > 1 - \\rho_g/\\rho_m``.

# Arguments
- `ρmelt`: Density of the melt
- `ρgas`: Density of the gas
- `δ`: Volume fraction of free gas in the flow, between 0 and 1
- `β`: Gas volume fraction enclosed within the particles, between 0 and 1

# Example
```jldoctest
julia> rheology = SetMaterialParams(;
           Phase = 1,
           CreepLaws = (PowerlawViscous(), LinearViscous(; η = 1e21Pa * s)),
           Gravity = ConstantGravity(; g = 9.81m / s^2),
           Density = GasPyroclast_Density(;
               ρmelt = ConstantDensity(ρ = 2900kg / m^3),
               ρgas = ConstantDensity(ρ = 1kg / m^3),
               δ = 0.0,
               β = 0.0,
           ),
       );

julia> rheology.Density[1]
Gas-Pyroclast mixture density: ρ = ρgas*δ + ρmelt*(1-β)*(1-δ); ρmelt=Constant density: ρ=2900.0 kg m⁻³·⁰; ρgas=Constant density: ρ=1.0 kg m⁻³·⁰; δ=0.0; β=0.0
```

# References
- Slezin, Yu. B. (2003), The mechanism of volcanic eruptions (a steady state approach), Journal of Volcanology and Geothermal Research, 122, 7-50, https://doi.org/10.1016/S0377-0273(02)00464-X
"""
@with_kw_noshow struct GasPyroclast_Density{_T, U1, U2, U3, S1 <: AbstractDensity, S2 <: AbstractDensity} <: ConduitDensity{_T}
    ρmelt::S1 = ConstantDensity(ρ = 2200kg / m^3)   # density of the melt
    ρgas::S2 = ConstantDensity(ρ = 1kg / m^3)      # density of the gas
    δ::GeoUnit{_T, U1} = 0.0e0 * NoUnits          # volume fraction of free gas in flow
    β::GeoUnit{_T, U2} = 0.0e0 * NoUnits          # gas volume fraction enclosed within the particles
    ρ::GeoUnit{_T, U3} = 2900.0kg / m^3         # to keep track on whether this struct is dimensional or not

    function GasPyroclast_Density{_T, U1, U2, U3, S1, S2}(ρmelt, ρgas, δ, β, ρ) where {_T, U1, U2, U3, S1, S2}
        p = new{_T, U1, U2, U3, S1, S2}(ρmelt, ρgas, δ, β, ρ)
        check_fraction(p, :δ, :β)
        return p
    end
end

GasPyroclast_Density(args...) = promote_construct(GasPyroclast_Density, args...)
isdimensional(s::GasPyroclast_Density) = isdimensional(s.ρmelt)

function param_info(s::GasPyroclast_Density) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho = \rho_g\delta + \rho_p(1 - \delta)")
end


# Calculation routines
@inline function (rho::GasPyroclast_Density{_T})(; kwargs...) where {_T}
    Tc = precision_of(values(kwargs))
    ρmelt = compute_density(rho.ρmelt, kwargs)
    ρgas = compute_density(rho.ρgas, kwargs)
    @unpack_val Tc δ, β = rho

    return @muladd ρgas * δ + ρmelt * (1 - β) * (1 - δ)
end

@inline (s::GasPyroclast_Density)(args) = s(; args...)
@inline compute_density(s::GasPyroclast_Density, args) = s(args)

# Print info
function show(io::IO, g::GasPyroclast_Density)
    return print(io, "Gas-Pyroclast mixture density: ρ = ρgas*δ + ρmelt*(1-β)*(1-δ); ρmelt=$(g.ρmelt); ρgas=$(g.ρgas); δ=$(UnitValue(g.δ)); β=$(UnitValue(g.β))")
end

# Gas equation-of-state densities -----------------------------------------
"""
    RedlichKwong_Density(; coeffs=(-112.528, 127.811, 112.04), T0=273.15K, Tref=1K, Pref=1e5Pa, ρref=1e3kg/m^3)

H2O gas density from the fit of Huber et al. (2010, eq. 7, Fig. 4) to the modified Redlich–Kwong equation of
Halbach & Chatterjee (1982), as used by Degruyter & Huber (2014); the fit avoids solving the cubic equation and is
stated for 600–900 °C and 30–400 MPa:
```math
    \\rho_g = \\rho_{ref}\\left(a_1\\,\\tau^{-0.381} + a_2\\,\\varpi^{-1.135}
             + a_3\\,\\tau^{-0.411}\\varpi^{0.033}\\right),
    \\quad \\tau = \\frac{T - T_0}{T_{ref}},\\ \\varpi = \\frac{P}{P_{ref}}
```
The fit's specific units (°C, bar) enter through the reference quantities: with
`T0=273.15K`, `Tref=1K` the group ``\\tau`` equals ``T`` in °C, and with
`Pref=1e5Pa` (1 bar) ``\\varpi`` equals ``P`` in bar. Because ``\\tau`` and
``\\varpi`` are ratios of like-dimensioned quantities, the expression is
dimensionally homogeneous and nondimensionalizes cleanly: only the reference
`GeoUnit`s scale, the fitted dimensionless `coeffs` do not. The parameterisation
ignores gas composition (pseudo-pure H2O), matching the reference.

Against IAPWS-95 (Wagner & Pruß 2002) the fit is within 10 % only above about 120 MPa. At the lower end of its
stated range, 30 MPa, it is off by +36 % at 600 °C and −35 % at 850 °C; outside that range it is off by −80 % at
30 MPa and 1000 °C, negative at 1200 °C, and grows without bound as ``P \\to 0``.
[`HalbachChatterjee_Density`](@ref) evaluates the equation that the fit approximates, in closed form, and is
within 0.8 % for 0.1–400 MPa and 600–1200 °C.

Returns `NaN` for `T ≤ 273.15K` or `P ≤ 0` (`τ ≤ 0` or `ω ≤ 0`), since
`τ^(-0.381)`/`τ^(-0.411)` and `ω^(-1.135)` require a positive base: raising to
those exponents would otherwise throw an opaque low-level `DomainError` about
complex exponentiation.

A call with plain numbers for `P` and `T` uses the stored parameter values as given, so the parameters must then be
in SI units (`Pref = 1e5Pa`, not `0.1MPa`) or the law nondimensionalized.

# References
- Huber C., Bachmann O. , Manga M., Two Competing Effects of Volatiles on Heat Transfer in Crystal-rich Magmas: Thermal Insulation vs Defrosting, Journal of Petrology, 847–867, https://doi.org/10.1093/petrology/egq003
- Degruyter, W., Huber, C. (2014), A model for the eruption frequency of upper crustal silicic magma chambers, EPSL 403, 117-130, https://doi.org/10.1016/j.epsl.2014.06.047
- Wagner W., Pruß A. (2002), The IAPWS formulation 1995 for the thermodynamic properties of ordinary water substance for general and scientific use, J. Phys. Chem. Ref. Data 31, 387-535, https://doi.org/10.1063/1.1461829
"""
struct RedlichKwong_Density{T, U1, U2, U3} <: AbstractDensity{T}
    coeffs::NTuple{3, T}      # dimensionless fit coefficients (Huber et al. 2010)
    T0::GeoUnit{T, U1}        # Kelvin -> Celsius reference offset
    Tref::GeoUnit{T, U1}      # temperature scale of the fit (1 K)
    Pref::GeoUnit{T, U2}      # pressure scale of the fit (1 bar)
    ρref::GeoUnit{T, U3}      # density scale of the fit (1e3 kg/m³)

    function RedlichKwong_Density(;
            coeffs = (-112.528, 127.811, 112.04),
            T0 = 273.15K, Tref = 1.0K, Pref = 1.0e5Pa, ρref = 1.0e3kg / m^3
        )
        T0U = convert(GeoUnit, T0)
        TrefU = convert(GeoUnit, Tref)
        PrefU = convert(GeoUnit, Pref)
        ρrefU = convert(GeoUnit, ρref)
        T = typeof(ρrefU).types[1]
        U1 = typeof(T0U).types[2]
        U2 = typeof(PrefU).types[2]
        U3 = typeof(ρrefU).types[2]
        p = new{T, U1, U2, U3}(T.(coeffs), T0U, TrefU, PrefU, ρrefU)
        all(isfinite, p.coeffs) ||
            throw(ArgumentError("RedlichKwong_Density requires finite coeffs; got coeffs = $(p.coeffs)"))
        isfinite(NumValue(p.T0)) ||
            throw(ArgumentError("RedlichKwong_Density requires a finite T0; got T0 = $(UnitValue(p.T0))"))
        check_positive(p, :Tref, :Pref, :ρref)
        return p
    end
    RedlichKwong_Density(coeffs, T0, Tref, Pref, ρref) = RedlichKwong_Density(; coeffs, T0, Tref, Pref, ρref)
end
isdimensional(s::RedlichKwong_Density) = isdimensional(s.ρref)

function param_info(s::RedlichKwong_Density)
    return MaterialParamsInfo(; Equation = L"\rho_g = \rho_{ref}(a_1 \tau^{-0.381} + a_2 \varpi^{-1.135} + a_3 \tau^{-0.411} \varpi^{0.033})")
end

@inline function (rho::RedlichKwong_Density)(; P = 0.0e0, T = 0.0e0, kwargs...)
    Tc = precision_of(P)
    T = convert_precision(Tc, T)
    a1, a2, a3 = convert_precision(Tc, rho.coeffs)
    @unpack_like P Tc T0, Tref, Pref, ρref = rho
    τ = (T - T0) / Tref            # ∝ T in °C
    ω = P / Pref                   # ∝ P in bar
    # τ^(-0.381)/ω^(-1.135) undefined otherwise. No physically sensible clamp
    # exists for a fitted gas density, so it NaN's
    τ > 0 && ω > 0 || return ρref * oftype(ustrip(ρref), NaN)
    e1, e2, e3, e4 = -Tc(0.381), -Tc(1.135), -Tc(0.411), Tc(0.033)
    return @muladd @pow (a1 * τ^e1 + a2 * ω^e2 + a3 * τ^e3 * ω^e4) * ρref
end
@inline (s::RedlichKwong_Density)(args) = s(; args...)
@inline compute_density(s::RedlichKwong_Density, args) = s(args)

function show(io::IO, g::RedlichKwong_Density)
    return print(io, "Redlich-Kwong gas density (Huber et al. 2010): ρgas = ρref*(a1*τ^-0.381 + a2*ω^-1.135 + a3*τ^-0.411*ω^0.033)")
end

"""
    IdealGas_Density(; Rs=461.5J/kg/K)

Ideal-gas density
```math
    \\rho_g = \\frac{P}{R_s T}
```
with specific gas constant `Rs`; the default, 461.5 J/kg/K, is ``R/M_w`` of water vapor
rounded to four digits. Like [`RedlichKwong_Density`](@ref) this is dimensionally
homogeneous, so it nondimensionalizes cleanly. It serves as the analytic derivative
check for the Redlich–Kwong fit.

`P` and `T` are not checked: for `T > 0` the density is `0` at `P = 0` and negative for `P < 0`.

A call with plain numbers for `P` and `T` uses the stored value of `Rs` as given, so `Rs` must
then be in SI units (`461.5J/kg/K`, not `0.4615kJ/kg/K`) or the law nondimensionalized.
"""
@with_kw_noshow struct IdealGas_Density{_T, U1} <: AbstractDensity{_T}
    Rs::GeoUnit{_T, U1} = 461.5J / kg / K   # specific gas constant

    function IdealGas_Density{_T, U1}(Rs) where {_T, U1}
        p = new{_T, U1}(Rs)
        check_positive(p, :Rs)
        return p
    end
end
IdealGas_Density(args...) = promote_construct(IdealGas_Density, args...)
isdimensional(s::IdealGas_Density) = isdimensional(s.Rs)

function param_info(s::IdealGas_Density)
    return MaterialParamsInfo(; Equation = L"\rho_g = P/(R_s T)")
end

@inline function (rho::IdealGas_Density)(; P = 0.0e0, T = 0.0e0, kwargs...)
    Tc = precision_of(P)
    T = convert_precision(Tc, T)
    if P isa Quantity
        @unpack_units Tc Rs = rho
        return uconvert(kg / m^3, P / (Rs * T))   # P/(Rs*T) reduces to kg*Pa/J otherwise
    end
    @unpack_val Tc Rs = rho
    return P / (Rs * T)
end
@inline (s::IdealGas_Density)(args) = s(; args...)
@inline compute_density(s::IdealGas_Density, args) = s(args)

function show(io::IO, g::IdealGas_Density)
    return print(io, "Ideal-gas density: ρgas = P/(Rs*T); Rs=$(UnitValue(g.Rs))")
end

"""
    HalbachChatterjee_Density()

H2O gas density from the empirical Redlich–Kwong equation of state of Halbach &
Chatterjee (1982, eq. 3),
```math
    P = \\frac{R T}{V - b(P)} - \\frac{a(T)}{\\sqrt{T}\\, V (V + b(P))},
```
with ``a(T) = 1.616 \\times 10^8 - 4.989 \\times 10^4\\, T - 7.358 \\times 10^9 / T``
(eqs. 8, 14) and ``b(P) = (1 + 3.4505 \\times 10^{-4} P + 3.8980 \\times 10^{-9} P^2 - 2.7756 \\times 10^{-15} P^3)
/ (6.3944 \\times 10^{-2} + 2.3776 \\times 10^{-5} P + 4.5717 \\times 10^{-10} P^2)`` (eqs. 9, 15),
where ``T`` is in K, ``P`` in bar, ``V`` in cm³/mol and ``R = 83.143`` cm³ bar/(mol K).
The equation is solved in closed form as the cubic
``Z^3 - Z^2 + (A - B - B^2) Z - A B = 0`` for the compressibility ``Z = PV/(RT)``,
with ``A = aP/(R^2 T^{2.5})`` and ``B = bP/(RT)``, and returns ``\\rho = M P/(Z R T)``
with ``M = 18.0153`` g/mol. The largest root is taken; below the critical
temperature (647 K) it is the vapor branch even where liquid water is stable.

Against IAPWS-95 (Wagner & Pruß 2002) the density is within 0.8 % for
0.1–400 MPa and 600–1200 °C (fitted to data at 100–1000 °C and 0.002–5 GPa), and it
tends to the ideal-gas density as ``P \\to 0``. Below the critical temperature it deviates
up to ~10 % from IAPWS-95 (e.g. 370 °C and 15 MPa). The cubic has three positive roots up to
694 K, where they merge at 32.2 MPa: between 647 and 690 K at ~13–31 MPa the largest root is
up to 60 % below IAPWS-95 (650 K, 24 MPa), and the density jumps where the vapor-like root
vanishes (at 673 K from 208 to 481 kg/m³ between 27.7 and 27.8 MPa). Invalid inputs
(``P \\le 0`` or ``T \\le 0``) give `NaN`.

Pressures above the fitted 5 GPa are extrapolated without a warning. Far above, ``b(P)`` falls to
zero at 148.8 GPa, where the density diverges, and the density is negative at higher pressure.

The fit's units enter through the reference quantities `Tref = 1K`, `Pref = 1e5Pa`
(1 bar) and `ρref = 1e3kg/m^3` (1 g/cm³), so the law nondimensionalizes like
[`RedlichKwong_Density`](@ref); they are not material parameters. A call with plain numbers for
`P` and `T` uses their stored values as given, so they must then be in SI units (`Pref = 1e5Pa`,
not `0.1MPa`) or the law nondimensionalized.

# References
- Halbach H., Chatterjee N.D. (1982), An empirical Redlich-Kwong-type equation of state for water to 1,000 °C and 200 kbar, Contributions to Mineralogy and Petrology 79, 337-345, https://doi.org/10.1007/BF00371526
- Wagner W., Pruß A. (2002), The IAPWS formulation 1995 for the thermodynamic properties of ordinary water substance for general and scientific use, J. Phys. Chem. Ref. Data 31, 387-535, https://doi.org/10.1063/1.1461829
"""
@with_kw_noshow struct HalbachChatterjee_Density{_T, U1, U2, U3} <: AbstractDensity{_T}
    Tref::GeoUnit{_T, U1} = 1.0K                # temperature unit of the fit
    Pref::GeoUnit{_T, U2} = 1.0e5Pa             # pressure unit of the fit (1 bar)
    ρref::GeoUnit{_T, U3} = 1.0e3kg / m^3       # density unit of M/V (1 g/cm³)

    function HalbachChatterjee_Density{_T, U1, U2, U3}(Tref, Pref, ρref) where {_T, U1, U2, U3}
        p = new{_T, U1, U2, U3}(Tref, Pref, ρref)
        check_positive(p, :Tref, :Pref, :ρref)
        return p
    end
end
HalbachChatterjee_Density(args...) = promote_construct(HalbachChatterjee_Density, args...)
isdimensional(s::HalbachChatterjee_Density) = isdimensional(s.ρref)

function param_info(s::HalbachChatterjee_Density)
    return MaterialParamsInfo(; Equation = L"P = RT/(V - b(P)) - a(T)/(\sqrt{T} V (V + b(P))),\ \rho = M/V")
end

# Largest real root of Z³ - Z² + c Z - d = 0, written as t³ + s t + q = 0 with Z = t + 1/3
@inline function largest_cubic_root(c, d)
    Tc = precision_of(c)
    s = c - Tc(1 / 3)
    q = c / 3 - d - Tc(2 / 27)
    Δ = (q / 2)^2 + (s / 3)^3
    t = if Δ > 0
        # Cardano; u is the larger-magnitude cube root, so u - s/(3u) does not cancel
        u = cbrt(-q / 2 + copysign(sqrt(Δ), -q / 2))
        u - s / (3u)
    elseif iszero(s)   # triple root
        zero(s)
    else
        r = sqrt(-s / 3)
        2r * cos(acos(clamp(-q / (2r^3), -1, 1)) / 3)
    end
    return t + Tc(1 / 3)
end

# Implicit derivative of the root. The closed form has infinite intermediate derivatives at Δ = 0,
# which rounding reaches at low pressure, where the root itself is smooth.
@inline function largest_cubic_root(c::Dual{Tag}, d::Dual{Tag}) where {Tag}
    c0, d0 = value(c), value(d)
    Z = largest_cubic_root(c0, d0)
    return Dual{Tag}(Z, (partials(d) - Z * partials(c)) / (3Z^2 - 2Z + c0))
end

@inline function (rho::HalbachChatterjee_Density)(; P = 0.0e0, T = 0.0e0, kwargs...)
    Tc = precision_of(P)
    T = convert_precision(Tc, T)
    @unpack_like P Tc Tref, Pref, ρref = rho
    θ = NoUnits(T / Tref)          # T in K
    p = NoUnits(P / Pref)          # P in bar
    θ > 0 && p > 0 || return ρref * oftype(ustrip(ρref), NaN)
    R, M = Tc(83.143), Tc(18.0153)
    a = Tc(1.616e8) - Tc(4.989e4) * θ - Tc(7.358e9) / θ
    b = (1 + p * (Tc(3.4505e-4) + p * (Tc(3.898e-9) - Tc(2.7756e-15) * p))) /
        (Tc(6.3944e-2) + p * (Tc(2.3776e-5) + Tc(4.5717e-10) * p))
    A = a * p / (R^2 * θ^2 * sqrt(θ))
    B = b * p / (R * θ)
    Z = largest_cubic_root(A - B - B^2, A * B)
    return ρref * (M * p / (Z * R * θ))
end
@inline (s::HalbachChatterjee_Density)(args) = s(; args...)
@inline compute_density(s::HalbachChatterjee_Density, args) = s(args)

function show(io::IO, g::HalbachChatterjee_Density)
    return print(io, "H2O gas density, empirical Redlich-Kwong EOS (Halbach & Chatterjee 1982)")
end

# Three-phase (melt + crystal + gas) mixture density ----------------------
"""
    ThreePhase_Density(; ρmelt=ConstantDensity(ρ=2300kg/m^3), ρsolid=ConstantDensity(ρ=2600kg/m^3), ρgas=IdealGas_Density(), ρ=2400kg/m^3)

Volume-fraction mixture density of a melt + crystal + gas magma (Degruyter &
Huber 2014):
```math
    \\rho = \\varepsilon_m \\rho_m + \\varepsilon_g \\rho_g + \\varepsilon_x \\rho_x,
    \\qquad \\varepsilon_m = 1 - \\varepsilon_x - \\varepsilon_g
```
The gas and crystal volume fractions `ϕ_gas`, `ϕ_x` are inputs (from the solver's
ODE state / a melting law), passed through `args`; the sub-densities receive the
same `args` (e.g. `P`, `T`) so an equation-of-state gas density is evaluated in
place. `ρ` is a dimensional-tracking sentinel.

`ρgas` is only evaluated when `ϕ_gas != 0`: a cell with no exsolved gas never
depends on the gas closure at all, so a gas law that returns `NaN` for invalid
inputs (e.g. `P ≤ 0`) cannot poison a `ϕ_gas=0` cell.

# Arguments
- `ρmelt`: melt-phase density
- `ρsolid`: crystal-phase density
- `ρgas`: gas-phase density (e.g. [`HalbachChatterjee_Density`](@ref) for H2O)

# References
- Degruyter, W., Huber, C. (2014), A model for the eruption frequency of upper crustal silicic magma chambers, EPSL 403, 117-130, https://doi.org/10.1016/j.epsl.2014.06.047
"""
@with_kw_noshow struct ThreePhase_Density{_T, U, S1 <: AbstractDensity, S2 <: AbstractDensity, S3 <: AbstractDensity} <: AbstractDensity{_T}
    ρmelt::S1 = ConstantDensity(ρ = 2300kg / m^3)   # melt
    ρsolid::S2 = ConstantDensity(ρ = 2600kg / m^3)      # crystals
    ρgas::S3 = IdealGas_Density()               # gas
    ρ::GeoUnit{_T, U} = 2400.0kg / m^3              # dimensional-tracking sentinel
end
ThreePhase_Density(args...) = promote_construct(ThreePhase_Density, args...)
isdimensional(s::ThreePhase_Density) = isdimensional(s.ρ)

function param_info(s::ThreePhase_Density)
    return MaterialParamsInfo(; Equation = L"\rho = \varepsilon_m \rho_m + \varepsilon_g \rho_g + \varepsilon_x \rho_x")
end

@inline function (rho::ThreePhase_Density)(; ϕ_gas = 0, ϕ_x = 0, kwargs...)
    ρmelt = compute_density(rho.ρmelt, kwargs)
    ρsolid = compute_density(rho.ρsolid, kwargs)
    # Skip the gas EOS entirely when no gas is present: a zero-weighted term
    # must not depend on ρgas's domain restrictions (RedlichKwong_Density and
    # HalbachChatterjee_Density return NaN for P ≤ 0, IdealGas_Density for P = T = 0).
    # The typed zero gives both branches one type when P or T is a dual number.
    ρ0 = zero_density(ρmelt, values(kwargs))
    ρgas = iszero(ϕ_gas) ? ρ0 : compute_density(rho.ρgas, kwargs) + ρ0
    ϕ_m = 1 - ϕ_x - ϕ_gas
    return @muladd ϕ_m * ρmelt + ϕ_gas * ρgas + ϕ_x * ρsolid
end
@inline (s::ThreePhase_Density)(args) = s(; args...)
@inline compute_density(s::ThreePhase_Density, args) = s(args)

function show(io::IO, g::ThreePhase_Density)
    return print(io, "Three-phase density: ρ = ϕ_m*ρmelt + ϕ_gas*ρgas + ϕ_x*ρsolid; ρmelt=$(g.ρmelt); ρsolid=$(g.ρsolid); ρgas=$(g.ρgas)")
end
#-------------------------------------------------------------------------
# Melt_DensityX density depending on Oxide composition
"""
    Melt_DensityX(; oxd_wt = oxd_wt)

Set a density depending on the oxide composition after the python script by Iacovino K & Till C (2019)

## Arguments
- `oxd_wt::NTuple{9, T}`: Melt composition as 9-element Tuple containing concentrations
             in [wt%] of the following oxides ordered in the exact sequence \n
             (SiO2 TiO2 Al2O3 FeO MgO CaO Na2O K2O H2O) \n
             Default values are for a hydrous N-MORB composition.
             They must be nonnegative with a positive sum, and are normalized to 100 %

- `MW`, `MV`, `dVdT`, `dVdP`, `Tref`: molar weights, partial molar volumes at `Tref` and `P0`, their temperature and
             pressure derivatives, and the reference temperatures of the nine oxides. `MW` and `MV` must be positive
- `P0`: reference pressure of `MV`

The constructor computes `norm_MP` (mole fractions) and `sum_XMW` (mean molar weight) from `oxd_wt` and `MW` and
ignores values passed for these two keywords. The density does not use the fields `ρ0`, `α`, `β` and `sum_Vliq`.

The density is `sum_XMW` divided by the volume of one mole of melt, which is linear in `P` and `T`. The law is
calibrated up to 1,627 °C and 30 kbar and does not check the state. Far beyond that the volume of the default law
falls to zero (at about 17 GPa for 1473 K), and the density is negative at higher pressure, such as 20 GPa.

The callable also accepts an `mH2O` keyword that overrides the struct's own water content for that call. `100 * mH2O`
takes the place of `oxd_wt[9]`, in the units of the other contents, and the nine contents are then normalized by their
sum. The resulting water mass fraction is `mH2O / (sum(oxd_wt[1:8]) / 100 + mH2O)`, which equals `mH2O` only if the
nine contents then add up to 100. The default dry contents add up to 98.97, so `mH2O = 0.05` gives 4.81 % water.
The density is `NaN` for `mH2O < 0`, and for `mH2O = 0` if `oxd_wt[1:8]` are all zero, which leaves no melt.
GeoParams does not check `mH2O` for consistency with any `Solubility` or other closure's dissolved-water output: that
is the caller's/solver's responsibility.

A call with plain numbers for `P` and `T` uses the stored parameter values as given, so the parameters must then be in
SI units (`MW` in kg/mol, not g/mol) or the law nondimensionalized.

## References
- Iacovino K & Till C (2019). DensityX: A program for calculating the densities of magmatic liquids up to 1,627 °C and 30 kbar. Volcanica 2(1), p 1-10. [doi:10.30909/vol.02.01.0110](https://dx.doi.org/10.30909/vol.02.01.0110)
"""
struct Melt_DensityX{T, T1, T2, T3, T4, T5, T6, U, U1, U2, U3, U4, U5} <: AbstractDensity{T}
    oxd_wt::NTuple{9, T} # Oxide weight percent
    MW::NTuple{9, T1}    # Molar weights in kg/mol
    MV::NTuple{9, T2}    # Partial molar volumes
    dVdT::NTuple{9, T3}  # Temperature derivatives of the partial molar volumes
    dVdP::NTuple{9, T4}  # Pressure derivatives of the partial molar volumes
    Tref::NTuple{9, T5} # Reference temperature in K
    norm_MP::NTuple{9, T6} # Normalized molar proportions
    P0::GeoUnit{T, U}    # Pressure
    ρ0::GeoUnit{T, U1}
    α::GeoUnit{T, U2}
    β::GeoUnit{T, U3}
    sum_XMW::GeoUnit{T, U4}
    sum_Vliq::GeoUnit{T, U5}

    function Melt_DensityX(;
            oxd_wt = (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0),
            MW = (0.0600855, 0.07988, 0.10196, 0.07185, 0.0403, 0.05608, 0.06198, 0.0942, 0.01802) .* (kg / mol), # Molar weights kg/mol
            MV = (2.686e-5, 2.832e-5, 3.742e-5, 1.268e-5, 1.202e-5, 1.69e-5, 2.965e-5, 4.728e-5, 2.29e-5) .* (m^3 / mol), # Partial molar volumes
            dVdT = (0.0, 7.24e-9, 2.62e-9, 3.69e-9, 3.27e-9, 3.74e-9, 7.68e-9, 1.208e-8, 9.5e-9) .* (m^3 / (mol * K)),
            dVdP = (-1.89e-15, -2.31e-15, -2.26e-15, -4.5e-16, 2.7e-16, 3.4e-16, -2.4e-15, -6.75e-15, -3.2e-15) .* (m^3 / (mol * Pa)),
            Tref = (1773.15, 1773.15, 1773.15, 1723.15, 1773.15, 1773.15, 1773.15, 1773.15, 1273.15) .* K, # Reference temperature in K
            norm_MP = (0.511, 0.012, 0.09, 0.083, 0.117, 0.123, 0.028, 0.001, 0.034) .* NoUnits,
            P0 = 1.0e5Pa,
            ρ0 = 2900.0kg / m^3,
            α = 2.266e-4 / K,
            β = 6.319e-11 / Pa,
            sum_XMW = 0.0kg / mol,
            sum_Vliq = 0.0m^3 / mol
        )

        oxd_wt = float.(promote(oxd_wt...))
        all(x -> 0 <= x < Inf, oxd_wt) && sum(oxd_wt) > 0 ||
            throw(ArgumentError("Melt_DensityX requires oxd_wt ≥ 0 with a positive sum; got oxd_wt = $oxd_wt"))
        all(x -> 0 < ustrip(UnitValue(convert(GeoUnit, x))) < Inf, MW) ||
            throw(ArgumentError("Melt_DensityX requires MW > 0; got MW = $MW"))
        all(x -> 0 < ustrip(UnitValue(convert(GeoUnit, x))) < Inf, MV) ||
            throw(ArgumentError("Melt_DensityX requires MV > 0; got MV = $MV"))
        sum_XMW, norm_MP = compute_XMW_norm_MP(oxd_wt, MW)

        MWU = ntuple(i -> convert(GeoUnit, MW[i]), Val(9))
        MVU = ntuple(i -> convert(GeoUnit, MV[i]), Val(9))
        dVdTU = ntuple(i -> convert(GeoUnit, dVdT[i]), Val(9))
        dVdPU = ntuple(i -> convert(GeoUnit, dVdP[i]), Val(9))
        TrefU = ntuple(i -> convert(GeoUnit, Tref[i]), Val(9))
        norm_MPU = ntuple(i -> convert(GeoUnit, norm_MP[i]), Val(9))
        P0U = convert(GeoUnit, P0)
        ρ0U = convert(GeoUnit, ρ0)
        αU = convert(GeoUnit, α)
        βU = convert(GeoUnit, β)
        sum_XMWU = convert(GeoUnit, sum_XMW)
        # Molar weights as small as 1e-38 overflow the sum over oxd_wt ./ MW in Float32.
        0 < NumValue(sum_XMWU) < Inf ||
            throw(ArgumentError("Melt_DensityX cannot compute the mean molar weight in $(eltype(oxd_wt)) from MW = $(map(NumValue, MWU)); use a wider type, or other characteristic units"))
        sum_VliqU = convert(GeoUnit, sum_Vliq)

        T = eltype(oxd_wt)
        T1 = eltype(MWU)
        T2 = eltype(MVU)
        T3 = eltype(dVdTU)
        T4 = eltype(dVdPU)
        T5 = eltype(TrefU)
        T6 = eltype(norm_MPU)
        U = typeof(P0U).types[2]
        U1 = typeof(ρ0U).types[2]
        U2 = typeof(αU).types[2]
        U3 = typeof(βU).types[2]
        U4 = typeof(sum_XMWU).types[2]
        U5 = typeof(sum_VliqU).types[2]


        return new{T, T1, T2, T3, T4, T5, T6, U, U1, U2, U3, U4, U5}(oxd_wt, MWU, MVU, dVdTU, dVdPU, TrefU, norm_MPU, P0U, ρ0U, αU, βU, sum_XMWU, sum_VliqU)
    end

    function Melt_DensityX(oxd_wt, MW, MV, dVdT, dVdP, Tref, norm_MP, P0, ρ0, α, β, sum_XMW, sum_Vliq)
        return Melt_DensityX(;
            oxd_wt = oxd_wt, MW = MW, MV = MV, dVdT = dVdT, dVdP = dVdP, Tref = Tref, norm_MP = norm_MP, P0 = P0, ρ0 = ρ0, α = α, β = β, sum_XMW = sum_XMW, sum_Vliq = sum_Vliq,
        )
    end
end

isdimensional(g::Melt_DensityX) = isdimensional(g.ρ0)

function param_info(s::Melt_DensityX) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho from an oxide composition")
end

function compute_XMW_norm_MP(oxd_wt, MW)

    tmp = ntuple(i -> oxd_wt[i], Val(9))
    # Normalize original wt% values to 100% sum
    norm_WP = tmp ./ sum(tmp) .* 100

    # Divide normalized wt% values by molecular weights
    part_MP = norm_WP ./ MW
    sum_MP = sum(part_MP)

    # Convert to mol fraction
    norm_MP = part_MP ./ sum_MP

    # Calculate partial X*MW
    part_XMW = norm_MP .* MW
    sum_XMW = sum(part_XMW)

    return sum_XMW, norm_MP
end

function (s::Melt_DensityX)(; P::Number = 0.0e0, T::Number = 0.0e0, mH2O = s.oxd_wt[9] / 100, kwargs...)
    Tc = precision_of(P)
    T, mH2O = convert_precision(Tc, T), convert_precision(Tc, mH2O)
    # mH2O overrides the struct's own frozen water content for this call; the
    # water-dependent aggregates (sum_XMW, norm_MP) are only recomputed when
    # it actually differs, which keeps the default path fast.
    P0, ρ0, sum_XMW, sum_Vliq, MV, dVdT, Tref, norm_MP, dVdP = if P isa Quantity
        (; MV, dVdT, dVdP, Tref, norm_MP) = s
        @unpack_units Tc P0, ρ0, sum_XMW, sum_Vliq = s
        unpack(x) = map(y -> convert_precision(Tc, y), unpack_units(x))
        norm_MPv = unpack(norm_MP)
        if mH2O != s.oxd_wt[9] / 100
            oxd_wt = convert_precision(Tc, s.oxd_wt[1:8])..., 100 * mH2O
            sum_XMW, norm_MPv = compute_XMW_norm_MP(oxd_wt, unpack(s.MW))
        end
        P0, ρ0, sum_XMW, sum_Vliq, unpack(MV), unpack(dVdT), unpack(Tref), norm_MPv, unpack(dVdP)

    else
        (; MV, dVdT, dVdP, Tref, norm_MP) = s
        @unpack_val Tc P0, ρ0, sum_XMW, sum_Vliq = s
        norm_MPv = unpack_vals(Tc, norm_MP)
        if mH2O != convert_precision(Tc, s.oxd_wt[9] / 100)
            oxd_wt = convert_precision(Tc, s.oxd_wt[1:8])..., 100 * mH2O
            sum_XMW, norm_MPv = compute_XMW_norm_MP(oxd_wt, unpack_vals(Tc, s.MW))
        end
        P0, ρ0, sum_XMW, sum_Vliq, unpack_vals(Tc, MV), unpack_vals(Tc, dVdT), unpack_vals(Tc, Tref), norm_MPv, unpack_vals(Tc, dVdP)
    end

    sum_Vliq = @muladd (MV[1] + (dVdT[1] * (T - Tref[1])) + (dVdP[1] * (P - P0))) * norm_MP[1]
    Base.@nexprs 8 i -> sum_Vliq += @muladd (MV[i + 1] + dVdT[i + 1] * (T - Tref[i + 1]) + dVdP[i + 1] * (P - P0)) * norm_MP[i + 1]

    ρ = sum_XMW / sum_Vliq
    # A negative water content is outside the domain, but normalizes to a finite density
    return mH2O >= 0 ? ρ : ρ * oftype(ustrip(ρ), NaN)
end

@inline (s::Melt_DensityX)(args) = s(; args...)
@inline compute_density(s::Melt_DensityX, args) = s(args)

# Print info
function show(io::IO, g::Melt_DensityX)
    return print(io, "Density from oxide composition with Oxide comp.: $(g.oxd_wt)")
end

# MAGEMin DB density -------------------------------
"""
    Vector_Density(_T)

Stores a vector with density data that can be retrieved by providing an `index`
"""
struct Vector_Density{_T, V <: AbstractVector} <: AbstractDensity{_T}
    rho::V       # Density
end
Adapt.@adapt_structure Vector_Density
Vector_Density(rho::AbstractVector) = Vector_Density{eltype(rho), typeof(rho)}(rho)
Vector_Density(; rho = Vector{Float64}()) = Vector_Density(rho)

# This assumes that density always has a single parameter. If that is not the case, we will have to extend this (to be done)
function param_info(s::Vector_Density) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho from a precomputed vector")
end

# Calculation routine
@inline function (s::Vector_Density)(; index::Int64, kwargs...)
    return s.rho[index]
end

@inline (s::Vector_Density)(args) = s(; args...)

"""
    compute_density(s::Vector_Density; index::Int64, kwargs...)

Pointwise calculation of density from a vector where `index` is the index of the point
"""
@inline compute_density(s::Vector_Density, args) = s(args)

# Print info
function show(io::IO, g::Vector_Density)
    return print(io, "Density from precomputed vector with $(length(g.rho)) entries.")
end
#-------------------------------------------------------------------------

#-------------------------------------------------------------------------
# Phase diagrams
function param_info(s::AbstractPhaseDiagramsStruct) # info about the struct
    return MaterialParamsInfo(; Equation = L"\rho = f_{PhaseDiagram}(T,P))")
end

# """
#     compute_density(P,T, s::AbstractPhaseDiagramsStruct)
# Interpolates density as a function of `T,P` from a lookup table
# """
# @inline function compute_density(s::AbstractPhaseDiagramsStruct; P, T, kwargs...)
#     fn = s.Rho
#     return fn(T, P)
# end
# @inline compute_density(s::AbstractPhaseDiagramsStruct, args) = compute_density(s; args...)
"""
    compute_density(P,T, s::AbstractPhaseDiagramsStruct)
Interpolates density as a function of `T,P` from a lookup table
"""
@inline function compute_density(s::AbstractPhaseDiagramsStruct; P = 0.0e0, T = 0.0e0, kwargs...)
    (; coefs, T0, dT, numT, Tmax, P0, dP, numP, Pmax) = s.Rho

    rho = interpolate_field(T0, dT, numT, Tmax, P0, dP, numP, Pmax, coefs, T, P)
    return rho
end
@inline compute_density(s::AbstractPhaseDiagramsStruct, args) = compute_density(s; args...)

"""
    compute_density!(rho::AbstractArray{<:AbstractFloat}, P::AbstractArray{<:AbstractFloat},T::AbstractArray{<:AbstractFloat}, s::AbstractPhaseDiagramsStruct)
In-place computation of density as a function of `T,P`, in case we are using a lookup table.
"""
# function compute_density!(rho::AbstractArray{_T}, s::AbstractPhaseDiagramsStruct; P::AbstractArray{_T}=[zero(_T)],T::AbstractArray{_T}=[zero(_T)], kwargs...) where _T end

#------------------------------------------------------------------------------------------------------------------#
# Computational routines needed for computations with the MaterialParams structure
function compute_density(s::AbstractMaterialParamsStruct, args)
    return compute_density(s.Density[1], args)
end
#-------------------------------------------------------------------------------------------------------------

"""
    compute_density!(rho::AbstractArray{_T, ndim}, MatParam::NTuple{N,AbstractMaterialParamsStruct}, Phases::AbstractArray{_I, ndim}; P=nothing, T=nothing) where {ndim,N,_T,_I<:Integer}

In-place computation of density `rho` for the whole domain and all phases, in case a vector with phase properties `MatParam` is provided, along with `P` and `T` arrays.
This assumes that the `Phase` of every point is specified as an Integer in the `Phases` array.
# Example
```jldoctest
julia> MatParam = (
           SetMaterialParams(Name = "Mantle", Phase = 1,
               CreepLaws = (PowerlawViscous(), LinearViscous(η = 1e23Pa * s)),
               Density = PT_Density()),
           SetMaterialParams(Name = "Crust", Phase = 2,
               CreepLaws = (PowerlawViscous(), LinearViscous(η = 1e23Pa * s)),
               Density = ConstantDensity(ρ = 2900kg / m^3)),
       );

julia> Phases = ones(Int64, 2, 4); Phases[:, 3:end] .= 2;

julia> rho = zeros(size(Phases));

julia> args = (P = ones(size(Phases)) * 10, T = ones(size(Phases)) * 273.15);

julia> compute_density!(rho, MatParam, Phases, args)

julia> rho
2×4 Matrix{Float64}:
 2900.0  2900.0  2900.0  2900.0
 2900.0  2900.0  2900.0  2900.0
```

The routine is made to minimize allocations:
```julia
using BenchmarkTools
@btime compute_density!(\$rho, \$MatParam, \$Phases, P = \$P, T = \$T)
```
_________________________________________________________________________________________________________

    compute_density!(rho::AbstractArray{_T, N}, MatParam::NTuple{K,AbstractMaterialParamsStruct}, PhaseRatios::AbstractArray{_T, M}, P=nothing, T=nothing)

In-place computation of density `rho` for the whole domain and all phases, in case a vector with phase properties `MatParam` is provided, along with `P` and `T` arrays.
This assumes that the `PhaseRatio` of every point is specified as an Integer in the `PhaseRatios` array, which has one dimension more than the data arrays (and has a phase fraction between 0-1)
"""
@inline compute_density!(args::Vararg{Any, N}) where {N} = compute_param!(compute_density, args...) #Multiple dispatch to rest of routines found in Computations.jl
@inline compute_density(MatParam, arg, args::Vararg{Any, N}) where {N} = compute_param(compute_density, MatParam, arg, args...)
"""
    compute_density_ratio(phase_ratios, MatParam, args)

Returns the phase-fraction-weighted average density at a point, summing each phase's density
([`compute_density`](@ref)) times its fraction in `phase_ratios`. The fractions must add up to 1; they are not
normalized.
"""
@inline compute_density_ratio(args::Vararg{Any, N}) where {N} = compute_param_times_frac(compute_density, args...)

# extractor methods
for type in (ConstantDensity, PT_Density, Compressible_Density, T_Density, MeltDependent_Density, Vector_Density, BubbleFlow_Density, GasPyroclast_Density, RedlichKwong_Density, IdealGas_Density, HalbachChatterjee_Density, ThreePhase_Density, Melt_DensityX)
    @extractors(type, :Density)
end

import GeoParams.get_α

function get_α(rho::MeltDependent_Density; ϕ::T = 0.0, kwargs...) where {T}
    αsolid = rho.ρsolid.α.val
    αmelt = rho.ρmelt.α.val
    return @muladd ϕ * αmelt + (1 - ϕ) * αsolid
end

get_α(rho::MeltDependent_Density, args) = get_α(rho; args...)

function get_α(rho::BubbleFlow_Density; P::T = 0.0, kwargs...) where {T}
    Tc = precision_of(P)
    αmelt = rho.ρmelt.α.val
    αgas = rho.ρgas.α.val
    @unpack_like P Tc c0, a = rho

    cutoff = c0^2 / a^2

    if P < cutoff
        c = a * sqrt(abs(P))
    else
        c = c0
    end

    return inv((c0 - c) / αgas + (1 - (c0 - c)) / αmelt)
end

get_α(rho::BubbleFlow_Density, args) = get_α(rho; args...)

function get_α(rho::GasPyroclast_Density; kwargs...)
    αmelt = rho.ρmelt.α.val
    αgas = rho.ρgas.α.val

    @unpack_val δ, β = rho

    return @muladd αgas * δ + αmelt * (1 - β) * (1 - δ)
end

get_α(rho::GasPyroclast_Density, args) = get_α(rho; args...)

end
