module RadioactiveHeat

# If you want to add a new method here, feel free to do so.
# Remember to also export the function name in GeoParams.jl (in addition to here)

using Parameters, LaTeXStrings, Unitful
using ..Units
using GeoParams: AbstractMaterialParam, @extractors, add_extractor_functions
using ..Density: check_positive
using ..MaterialParameters: MaterialParamsInfo
import Base.show, GeoParams.param_info

abstract type AbstractRadioactiveHeat{T} <: AbstractMaterialParam end

export compute_radioactive_heat, # calculation routines
    compute_radioactive_heat!,
    param_info,
    ConstantRadioactiveHeat, # constant
    ExpDepthDependentRadioactiveHeat

include("../Computations.jl")
#include("../Utils.jl")
# Constant  -------------------------------------------------------
"""
    ConstantRadioactiveHeat(H_r=1e-6Watt/m^3)

Set a constant radioactive heat:
```math
    H_r  = cst
```
where ``H_r`` is the radioactive heat source [``Watt/m^3``].
"""
@with_kw_noshow struct ConstantRadioactiveHeat{T, U} <: AbstractRadioactiveHeat{T}
    H_r::GeoUnit{T, U} = 1.0e-6Watt / m^3
end
ConstantRadioactiveHeat(args...) = promote_construct(ConstantRadioactiveHeat, args...)

function param_info(s::ConstantRadioactiveHeat) # info about the struct
    return MaterialParamsInfo(; Equation = L"H_r = cst")
end

# Calculation routine
function (s::ConstantRadioactiveHeat)(; kwargs...)
    Tc = precision_of(values(kwargs))
    @unpack_val Tc H_r = s

    return H_r
end

compute_radioactive_heat(s::ConstantRadioactiveHeat; kwargs...) = s(; kwargs...)

function (s::ConstantRadioactiveHeat)(I::Integer...)
    @unpack_val H_r = s

    return fill(H_r, I...)
end

# Print info
function show(io::IO, g::ConstantRadioactiveHeat)
    return print(io, "Constant radioactive heat: H_r=$(Value(g.H_r))")
end
#-------------------------------------------------------------------------

# Exponential Depth-dependent  -------------------------------------------------------
"""
    ExpDepthDependentRadioactiveHeat(H_0=1e-6Watt/m^3, h_r=10e3m, z_0=0m)

Sets an exponential depth-dependent radioactive
```math
    H_r  = H_0 \\exp \\left( -\\frac{z - z_0}{h_r} \\right)
```
where ``H_0`` is the radioactive heat source [``Watt/m^3``] at ``z=z_0`` which decays with depth over a characteristic distance ``h_r``, which must be
positive. ``z`` increases with depth. `h_r` and `z_0` must both have length units, or both be
plain numbers; if their units differ, both are stored in m.
"""
@with_kw_noshow struct ExpDepthDependentRadioactiveHeat{T, U, U1} <:
    AbstractRadioactiveHeat{T}
    H_0::GeoUnit{T, U} = 1.0e-6Watt / m^3
    h_r::GeoUnit{T, U1} = 10.0e3m
    z_0::GeoUnit{T, U1} = 0m

    function ExpDepthDependentRadioactiveHeat{T, U, U1}(H_0, h_r, z_0) where {T, U, U1}
        p = new{T, U, U1}(H_0, h_r, z_0)
        check_positive(p, :h_r)
        return p
    end
end
_quantity(x::Number) = x
_quantity(x::GeoUnit) = Value(x)

# `h_r` and `z_0` share one unit type: lengths in the same unit are left alone, others are converted to m
function _same_unit(h_r, z_0)
    a, b = _quantity(h_r), _quantity(z_0)
    dimension(a) == dimension(b) && dimension(a) in (NoDims, dimension(m)) ||
        throw(ArgumentError("ExpDepthDependentRadioactiveHeat requires that h_r and z_0 both have length units or both be plain numbers; got h_r = $a, z_0 = $b"))
    # a nondimensional GeoUnit cannot be converted by its unit
    scaled = any(x -> x isa GeoUnit && !isdimensional(x), (h_r, z_0))
    return unit(a) == unit(b) || scaled ? (h_r, z_0) : promote(a, b)
end
ExpDepthDependentRadioactiveHeat(H_0, h_r, z_0) =
    promote_construct(ExpDepthDependentRadioactiveHeat, H_0, _same_unit(h_r, z_0)...)

function param_info(s::ExpDepthDependentRadioactiveHeat) # info about the struct
    return MaterialParamsInfo(; Equation = L"H_r = H_0 \exp(-(z-z_0)/h_r)")
end

# Calculation routines
function (s::ExpDepthDependentRadioactiveHeat)(; z = 0, kwargs...)
    Tc = precision_of(z)
    @unpack_like z Tc H_0, z_0, h_r = s

    H_r = H_0 * exp(-(z - z_0) / h_r)

    return H_r
end

compute_radioactive_heat(s::ExpDepthDependentRadioactiveHeat; kwargs...) = s(; kwargs...)

# Calculation routine
function (s::ExpDepthDependentRadioactiveHeat)(
        z::AbstractArray{_T, N}; kwargs...
    ) where {_T, N}
    return map(zi -> s(; z = zi), z)
end

function (s::ExpDepthDependentRadioactiveHeat)(
        z::AbstractArray{_T, N}, args...
    ) where {_T, N}
    return s(z)
end
function compute_radioactive_heat(
        s::ExpDepthDependentRadioactiveHeat, z::AbstractArray{_T, N}, args...
    ) where {_T, N}
    return s(z)
end

# Print info
function show(io::IO, g::ExpDepthDependentRadioactiveHeat)
    return print(
        io,
        "Exponential depth-dependent radioactive heat: H_r=$(Value(g.H_0)) exp(-(z-$(Value(g.z_0)))/$(Value(g.h_r)))",
    )
end
#-------------------------------------------------------------------------

# Computational routines needed for computations with the MaterialParams structure
function compute_radioactive_heat(s::AbstractMaterialParamsStruct, args::Vararg{Any, N}) where {N}
    if isempty(s.RadioactiveHeat)
        return isempty(args) ? 0.0 : zero(precision_of(first(args)))  # return zero if not specified
    else
        return compute_radioactive_heat(s.RadioactiveHeat[1], args...)
    end
end

# Help info for the calculation routines
"""
    H_r = compute_radioactive_heat(s::AbstractRadioactiveHeat)

Returns the radioactive heat `H_r`

"""
#compute_radioactive_heat()

"""
    compute_radioactive_heat!(H_r, s::AbstractRadioactiveHeat, z)

In-place computation of radioactive heat `H_r`

"""
#compute_radioactive_heat!()

# add methods programmatically
for myType in (:ExpDepthDependentRadioactiveHeat, :ConstantRadioactiveHeat)
    @eval begin
        (s::$(myType))(args) = s(; args...)
        compute_radioactive_heat(s::$(myType), args) = s(args)
    end
end

"""
    compute_radioactive_heat(s::AbstractRadioactiveHeat, args)

Returns the radioactive heat production for the parameterization `s` (which may depend on depth `z`).
"""
compute_radioactive_heat(MatParam, arg, args::Vararg{Any, N}) where {N} = compute_param(compute_radioactive_heat, MatParam, arg, args...)

"""
    compute_radioactive_heat!(H_r, s, args)

In-place version of [`compute_radioactive_heat`](@ref) that fills the array `H_r` for the whole domain.
"""
compute_radioactive_heat!(args::Vararg{Any, N}) where {N} = compute_param!(compute_radioactive_heat, args...)

# extractor methods
for type in (ConstantRadioactiveHeat, ExpDepthDependentRadioactiveHeat)
    @extractors(type, :RadioactiveHeat)
end

end
