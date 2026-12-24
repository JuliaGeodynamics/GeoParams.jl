module Permeability

using Parameters, Unitful, LaTeXStrings, MuladdMacro
using ..Units
using ..PhaseDiagrams
using GeoParams: AbstractMaterialParam, AbstractMaterialParamsStruct, @extractors, add_extractor_functions
using GeoParams: fastpow, pow_check, @pow
import ..Units: isdimensional
using ..MaterialParameters: No_MaterialParam, MaterialParamsInfo
import Base.show, GeoParams.param_info

include("../Computations.jl")

"""
    AbstractPermeability{T} <: AbstractMaterialParam

Supertype of permeability parameterizations (e.g. [`ConstantPermeability`](@ref),
[`CarmanKozenyPermeability`](@ref)).
"""
abstract type AbstractPermeability{T} <: AbstractMaterialParam end

export compute_permeability, # calculation routines
    compute_permeability!, # in place calculation
    compute_permeability_ratio, # calculation with phase ratios
    param_info, # info about the parameters
    AbstractPermeability,
    ConstantPermeability, # constant
    HazenPermeability, # Hazen equation
    PowerLawPermeability, # Power-law permeability
    CarmanKozenyPermeability    # Carman-Kozeny permeability

# Parameter checks for the inner constructors, which every way of building or copying a law passes through.
function check_nonnegative(law, names::Vararg{Symbol})
    for name in names
        v = getfield(law, name)
        0 <= NumValue(v) < Inf ||
            throw(ArgumentError("$(nameof(typeof(law))) requires a finite $name ≥ 0; got $name = $(UnitValue(v))"))
    end
    return nothing
end

function check_positive(law, name::Symbol)
    v = getfield(law, name)
    0 < NumValue(v) < Inf ||
        throw(ArgumentError("$(nameof(typeof(law))) requires a finite $name > 0; got $name = $(UnitValue(v))"))
    return nothing
end

# Define "empty" computational routines in case nothing is defined
compute_permeability(::No_MaterialParam{_T}; kwargs...) where {_T} = zero(_T)
compute_permeability(s::No_MaterialParam, args) = compute_permeability(s; args...)
function compute_permeability!(k::AbstractArray, ::No_MaterialParam; kwargs...)
    fill!(k, zero(eltype(k)))
    return nothing
end
compute_permeability!(k::AbstractArray, s::No_MaterialParam, args) = compute_permeability!(k, s; args...)

# Constant Permeability
"""
    ConstantPermeability(k = 1e-12m^2)

Defines a constant permeability value for a given material.

# Arguments
- `k`: The permeability value in square meters (m^2). Default is `1e-12 m^2`.

# Example
```jldoctest
julia> rheology = SetMaterialParams(;
           Phase = 1,
           CreepLaws = (PowerlawViscous(), LinearViscous(; η = 1e21Pa * s)),
           Gravity = ConstantGravity(; g = 9.81m / s^2),
           Density = MeltDependent_Density(),
           Permeability = ConstantPermeability(; k = 1e-12m^2),
       );

julia> rheology.Permeability[1]
Constant permeability: k=1.0e-12 m²·⁰
```
"""
@with_kw_noshow struct ConstantPermeability{_T, U} <: AbstractPermeability{_T}
    k::GeoUnit{_T, U} = 1.0e-12m^2 # permeability
end
ConstantPermeability(args...) = promote_construct(ConstantPermeability, args...)
isdimensional(s::ConstantPermeability) = isdimensional(s.k)

@inline (s::ConstantPermeability)(; args...) =
    convert_precision(precision_of(values(args)), s.k.val)
@inline (s::ConstantPermeability)(args) = s(; args...)
@inline compute_permeability(s::ConstantPermeability{_T}, args) where {_T} = s(; args...)
@inline compute_permeability(s::ConstantPermeability{_T}) where {_T} = s()

function param_info(s::ConstantPermeability)
    return MaterialParamsInfo(; Equation = L"k = cst")
end

function compute_permeability!(k::AbstractArray, s::ConstantPermeability; kwargs...)
    k_val = s.k.val
    k[:] .= k_val
    return nothing
end

function compute_permeability!(k::AbstractArray, s::ConstantPermeability, args)
    return compute_permeability!(k, s; args...)
end

function show(io::IO, g::ConstantPermeability)
    return print(io, "Constant permeability: k=$(UnitValue(g.k))")
end

# Hazen Permeability
"""
    HazenPermeability(C = 1.0 * NoUnits, D10 = 1e-4m)

Defines the Hazen permeability equation for a given material.
```math
    k = C \\cdot D_{10}^2
```

# Arguments
- `C`: The Hazen constant. Default is `1.0`.
- `D10`: The effective grain size. Default is `1e-4 m`.

The permeability does not depend on the porosity. The constructor throws an `ArgumentError` unless
both parameters are finite and not negative.

# Example
```jldoctest
julia> rheology = SetMaterialParams(;
           Phase = 1,
           CreepLaws = (PowerlawViscous(), LinearViscous(; η = 1e21Pa * s)),
           Gravity = ConstantGravity(; g = 9.81m / s^2),
           Density = MeltDependent_Density(),
           Permeability = HazenPermeability(; C = 1.0, D10 = 1e-4m),
       );

julia> rheology.Permeability[1]
Hazen permeability: k = C * D10^2; C=1.0; D10=0.0001
```
"""
@with_kw_noshow struct HazenPermeability{_T, U1, U2} <: AbstractPermeability{_T}
    C::GeoUnit{_T, U1} = 1.0 * NoUnits # Hazen constant
    D10::GeoUnit{_T, U2} = 1.0e-4 * m    # Effective grain size

    function HazenPermeability{_T, U1, U2}(C, D10) where {_T, U1, U2}
        s = new{_T, U1, U2}(C, D10)
        check_nonnegative(s, :C, :D10)
        return s
    end
end
HazenPermeability(args...) = promote_construct(HazenPermeability, args...)
isdimensional(s::HazenPermeability) = isdimensional(s.D10)

function param_info(s::HazenPermeability)
    return MaterialParamsInfo(; Equation = L"k = C \cdot D_{10}^2")
end

function (s::HazenPermeability)(; kwargs...)
    Tc = precision_of(values(kwargs))
    @unpack_val Tc C, D10 = s

    return C * D10^2
end

@inline (s::HazenPermeability)(args) = s(; args...)
@inline compute_permeability(s::HazenPermeability, args) = s(args)


function show(io::IO, g::HazenPermeability)
    return print(io, "Hazen permeability: k = C * D10^2; C=$(g.C); D10=$(g.D10)")
end

# Power-law Permeability
"""
    PowerLawPermeability(c = 1.0, k0 = 1e-12m^2, ϕ = 1e-2, n = 3)

Defines the power-law permeability equation for a given material.
```math
    k = c \\cdot k_0 \\cdot \\phi^{n}
```
where the porosity `ϕ` is a keyword or an entry of `args`, and `0.01` if it is not given.

# Arguments
- `c`: The power-law constant. Default is `1.0`.
- `k0`: The reference permeability, reached for `c = 1` at `ϕ = 1`. Default is `1e-12 m^2`.
- `ϕ`: A reference porosity that is stored but does not enter the permeability. Default is `1e-2`.
  Use [`CarmanKozenyPermeability`](@ref) for a law normalized by a reference porosity.
- `n`: The exponent. Default is `3`.

The constructor throws an `ArgumentError` unless `c`, `k0` and `n` are finite and not negative.

# Example
```jldoctest
julia> rheology = SetMaterialParams(;
           Phase = 1,
           CreepLaws = (PowerlawViscous(), LinearViscous(; η = 1e21Pa * s)),
           Gravity = ConstantGravity(; g = 9.81m / s^2),
           Density = MeltDependent_Density(),
           Permeability = PowerLawPermeability(; c = 1.0, k0 = 1e-12m^2, ϕ = 1e-2, n = 3),
       );

julia> rheology.Permeability[1]
Power-law permeability: k = c* k0 * ϕ^n; c = 1.0, k0=1.0e-12; n=3.0
```
"""
@with_kw_noshow struct PowerLawPermeability{_T, U1, U2, U3, U4} <: AbstractPermeability{_T}
    c::GeoUnit{_T, U1} = 1.0 * NoUnits  # Power-law constant
    k0::GeoUnit{_T, U2} = 1.0e-12 * m^2    # reference permeability
    ϕ::GeoUnit{_T, U3} = 1.0e-2 * NoUnits # reference porosity, not used by the law
    n::GeoUnit{_T, U4} = 3 * NoUnits    # exponent

    function PowerLawPermeability{_T, U1, U2, U3, U4}(c, k0, ϕ, n) where {_T, U1, U2, U3, U4}
        s = new{_T, U1, U2, U3, U4}(c, k0, ϕ, n)
        check_nonnegative(s, :c, :k0, :n)
        return s
    end
end
PowerLawPermeability(args...) = promote_construct(PowerLawPermeability, args...)
isdimensional(s::PowerLawPermeability) = isdimensional(s.k0)

function param_info(s::PowerLawPermeability)
    return MaterialParamsInfo(; Equation = L"k = c \cdot k_0 \cdot \phi^n")
end

function (s::PowerLawPermeability)(; ϕ = 1.0e-2, kwargs...)
    Tc = precision_of(ϕ)
    @unpack_like ϕ Tc c, k0, n = s

    return c * k0 * fastpow(ϕ, n)
end

@inline (s::PowerLawPermeability)(args) = s(; args...)
@inline compute_permeability(s::PowerLawPermeability, args) = s(args)

function show(io::IO, g::PowerLawPermeability)
    return print(io, "Power-law permeability: k = c* k0 * ϕ^n; c = $(g.c), k0=$(g.k0); n=$(g.n)")
end

# Carman-Kozeny Permeability
"""
    CarmanKozenyPermeability(c = 1.0m^2, ϕ0 = 0.01, n = 3)

Defines the Carman-Kozeny permeability equation for a given material.
```math
    k = c \\left(\\frac{\\phi}{\\phi_0}\\right)^n
```
where the porosity `ϕ` is a keyword or an entry of `args`, and `0.01` if it is not given.

# Arguments
- `c`: The Carman-Kozeny constant, the permeability at `ϕ = ϕ0`. Default is `1.0 m^2`.
- `ϕ0`: The reference porosity. Default is `0.01`.
- `n`: The exponent. Default is `3`.

The constructor throws an `ArgumentError` unless `ϕ0` is positive, `c` and `n` are not negative and
all three are finite.

# Example
```jldoctest
julia> rheology = SetMaterialParams(;
           Phase = 1,
           CreepLaws = (PowerlawViscous(), LinearViscous(; η = 1e21Pa * s)),
           Gravity = ConstantGravity(; g = 9.81m / s^2),
           Density = MeltDependent_Density(),
           Permeability = CarmanKozenyPermeability(; c = 1.0m^2, ϕ0 = 0.01, n = 3),
       );

julia> rheology.Permeability[1]
Carman-Kozeny permeability: k = c * (ϕ / ϕ0)^n; c=1.0; ϕ0=0.01; n=3.0
```
"""
@with_kw_noshow struct CarmanKozenyPermeability{_T, U1, U2, U3} <: AbstractPermeability{_T}
    c::GeoUnit{_T, U1} = 1.0 * m^2       # Carman-Kozeny constant
    ϕ0::GeoUnit{_T, U2} = 0.01 * NoUnits # reference porosity
    n::GeoUnit{_T, U3} = 3 * NoUnits    # exponent

    function CarmanKozenyPermeability{_T, U1, U2, U3}(c, ϕ0, n) where {_T, U1, U2, U3}
        s = new{_T, U1, U2, U3}(c, ϕ0, n)
        check_nonnegative(s, :c, :n)
        check_positive(s, :ϕ0)
        return s
    end
end
CarmanKozenyPermeability(args...) = promote_construct(CarmanKozenyPermeability, args...)
isdimensional(s::CarmanKozenyPermeability) = isdimensional(s.c)

function param_info(s::CarmanKozenyPermeability)
    return MaterialParamsInfo(; Equation = L"k = c \left(\frac{\phi}{\phi_0}\right)^n")
end

function (s::CarmanKozenyPermeability)(; ϕ = 1.0e-2, kwargs...)
    Tc = precision_of(ϕ)
    @unpack_like ϕ Tc c, ϕ0, n = s

    return @pow c * (ϕ / ϕ0)^n
end

@inline (s::CarmanKozenyPermeability)(args) = s(; args...)
@inline compute_permeability(s::CarmanKozenyPermeability, args) = s(args)

function show(io::IO, g::CarmanKozenyPermeability)
    return print(io, "Carman-Kozeny permeability: k = c * (ϕ / ϕ0)^n; c=$(g.c); ϕ0=$(g.ϕ0); n=$(g.n)")
end

#------------------------------------------------------------------------------------------------------------------#
# Computational routines needed for computations with the MaterialParams structure
"""
    compute_permeability(s::AbstractPermeability, args)
    compute_permeability(s::AbstractMaterialParamsStruct, args)

Permeability of the law `s`, or of the permeability law of the phase `s`. `args` is a `NamedTuple` that
holds the porosity `ϕ`; other entries are ignored. A phase without a permeability law throws an
`ArgumentError`.
"""
function compute_permeability(s::AbstractMaterialParamsStruct, args)
    isempty(s.Permeability) && throw_no_permeability()
    return compute_permeability(s.Permeability[1], args)
end
# The message is constant, so that the method compiles for GPUs.
@noinline throw_no_permeability() =
    throw(ArgumentError("a phase has no permeability law; set `Permeability` in `SetMaterialParams`"))
#-------------------------------------------------------------------------------------------------------------

"""
    compute_permeability!(k::AbstractArray, s::AbstractPermeability, args)
    compute_permeability!(k::AbstractArray, MatParam::NTuple{N, AbstractMaterialParamsStruct}, Phases::AbstractArray, args)

In-place computation of the permeability `k` for a single law `s`, or for the phases `MatParam`. `Phases`
holds the phase number of every point as an `Int64`, or the fraction of every phase in an array with one
dimension more than `k`. `args` is a `NamedTuple` of arrays of the size of `k`,
among them the porosity `ϕ`.
"""
@inline compute_permeability!(args::Vararg{Any, N}) where {N} = compute_param!(compute_permeability, args...)
@inline compute_permeability(MatParam, arg, args::Vararg{Any, N}) where {N} = compute_param(compute_permeability, MatParam, arg, args...)
"""
    compute_permeability_ratio(phase_ratios, MatParam, args)

Returns the phase-fraction-weighted average permeability at a point, summing each phase's
permeability ([`compute_permeability`](@ref)) times its fraction in `phase_ratios`.
"""
@inline compute_permeability_ratio(args::Vararg{Any, N}) where {N} = compute_param_times_frac(compute_permeability, args...)

# extractor methods
for type in (ConstantPermeability, HazenPermeability, PowerLawPermeability, CarmanKozenyPermeability)
    @extractors(type, :Permeability)
end

end
