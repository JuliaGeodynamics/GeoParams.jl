module Shearheating

# This implements different methods to specify Shearheating of rocks
#
# If you want to add a new method here, feel free to do so.
# Remember to also export the function name in GeoParams.jl (in addition to here)

using Parameters, LaTeXStrings, Unitful
using ..Units
using GeoParams: AbstractMaterialParam, AbstractMaterialParamsStruct
import Base.show, GeoParams.param_info
using ..MaterialParameters: MaterialParamsInfo

abstract type AbstractShearheating{T} <: AbstractMaterialParam end

export ConstantShearheating, # constant
    compute_shearheating, # calculation routines
    compute_shearheating!,
    param_info

include("../Computations.jl")
# Constant Shearheating -------------------------------------------------------
"""
    ConstantShearheating(Χ=0.0NoUnits)

Set the shear heating efficiency [0-1] parameter
```math
Χ  = cst
```
where ``\\Chi`` is the shear heating efficiency [NoUnits]. The constructor throws an `ArgumentError` unless
``0 \\le \\Chi \\le 1``.

Shear heating is computed as
```math
H_s = \\Chi \\cdot \\tau_{ij}(\\dot{\\varepsilon}_{ij} - \\dot{\\varepsilon}^{el}_{ij})
```

"""
@with_kw_noshow struct ConstantShearheating{T, U} <: AbstractShearheating{T}
    Χ::GeoUnit{T, U} = 0.0 * NoUnits

    function ConstantShearheating{T, U}(Χ) where {T, U}
        p = new{T, U}(Χ)
        0 ≤ NumValue(p.Χ) ≤ 1 ||
            throw(ArgumentError("ConstantShearheating requires 0 ≤ Χ ≤ 1; got Χ = $(UnitValue(p.Χ))"))
        return p
    end
end
ConstantShearheating(args...) = promote_construct(ConstantShearheating, args...)

function param_info(s::ConstantShearheating) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"H_s = \Chi \tau_{ij}(\dot{\varepsilon}_{ij} - \dot{\varepsilon}^{el}_{ij})",
    )
end

# In-place routine
const TensorFields = Tuple{Vararg{AbstractArray}}   # one array per component

function compute_shearheating!(
        H_s::AbstractArray, s::Union{ConstantShearheating, AbstractMaterialParamsStruct},
        τ::TensorFields, ε::TensorFields, ε_el::Union{Nothing, TensorFields} = nothing
    )
    return _compute_shearheating!(i -> (s,), H_s, τ, ε, ε_el)
end

# `law(i)` holds the leading arguments of `compute_shearheating` at point `i`
@inline function _compute_shearheating!(law::F, H_s, τ, ε, ε_el) where {F}
    check_components(τ, ε, ε_el)
    @inline f(x, i) = map(y -> y[i], x)
    @inline f(::Nothing, i) = nothing

    for i in eachindex(H_s)
        H_s[i] = compute_shearheating(law(i)..., f(τ, i), f(ε, i), f(ε_el, i))
    end
    return
end

# Calculation routine
@inline function compute_shearheating(s::ConstantShearheating, τ, ε, ε_el)
    Tc = precision_of(τ)
    @unpack_val Tc Χ = s
    H_s = Χ * _compute_shearheating(τ, ε, ε_el)
    return H_s
end

# Full contraction of tensors given with all components
@inline function _compute_shearheating(τ, ε, ε_el)
    check_components(τ, ε, ε_el)
    return _contract(τ, ε, ε_el)
end

# Symmetric tensors in Voigt notation: `(xx, yy, xy)` in 2D and `(xx, yy, zz, yz, xz, xy)` in 3D. The entries may
# differ in type, as they do for a dual number among floats, which `NTuple` would not match.
const Voigt2D = Tuple{Any, Any, Any}
const Voigt3D = Tuple{Any, Any, Any, Any, Any, Any}
@inline _full_tensor(x::Voigt2D) = (x..., x[3])
@inline _full_tensor(x::Voigt3D) = (x..., x[4], x[5], x[6])
@inline _full_tensor(::Nothing) = nothing
@inline _compute_shearheating(τ::Voigt2D, ε::Voigt2D, ε_el::Union{Nothing, Voigt2D}) =
    _contract(_full_tensor(τ), _full_tensor(ε), _full_tensor(ε_el))
@inline _compute_shearheating(τ::Voigt3D, ε::Voigt3D, ε_el::Union{Nothing, Voigt3D}) =
    _contract(_full_tensor(τ), _full_tensor(ε), _full_tensor(ε_el))

@inline _contract(τ, ε, ::Nothing) = sum(τi * εi for (τi, εi) in zip(τ, ε))
@inline _contract(τ, ε, ε_el) = sum(τi * (εi - εi_el) for (τi, εi, εi_el) in zip(τ, ε, ε_el))
# `+` of splatted tuples is inferred also if their entries differ in type
@inline _contract(τ::Tuple, ε::Tuple, ::Nothing) = +(map(*, τ, ε)...)
@inline _contract(τ::Tuple, ε::Tuple, ε_el::Tuple) = +(map((τi, εi, εi_el) -> τi * (εi - εi_el), τ, ε, ε_el)...)

# `zip` and `map` stop at the shortest argument
@inline function check_components(τ, ε, ε_el)
    nτ, nε, nel = length(τ), length(ε), isnothing(ε_el) ? length(ε) : length(ε_el)
    nτ == nε == nel || throw(
        DimensionMismatch(lazy"shear heating requires the same number of components in τ, ε and ε_el; got $nτ, $nε and $nel")
    )
    return nothing
end

# Print info
function show(io::IO, g::ConstantShearheating)
    return print(io, "Shear heating: H_s = $(UnitValue(g.Χ)) τ_ij*(ε_ij - ε^el_ij)")
end
#-------------------------------------------------------------------------

# Help info for the calculation routines
"""
    H_s = compute_shearheating(s::AbstractShearheating, τ, ε, ε_el)

Computes the shear heating source term

```math
H_s = \\Chi \\cdot \\tau_{ij} ( \\dot{\\varepsilon}_{ij} - \\dot{\\varepsilon}^{el}_{ij})
```

# Parameters
- ``\\Chi`` : The efficiency of shear heating (between 0-1)
- ``\\tau_{ij}`` : The full deviatoric stress tensor [4 components in 2D; 9 in 3D]
- ``\\dot{\\varepsilon}_{ij}`` : The full deviatoric strainrate tensor
- ``\\dot{\\varepsilon}^{el}_{ij}`` : The full elastic deviatoric strainrate tensor

A symmetric tensor can also be given in Voigt notation, as the tuple `(xx, yy, xy)` in 2D or `(xx, yy, zz, yz, xz, xy)`
in 3D; each shear component then counts twice. This applies if all arguments are tuples of 3 or 6 entries, whatever
the types of the entries. Anything else, such as a `Vector` or an `SVector`, is summed entry by entry and must hold all
4 or 9 components. Arguments with different numbers of components throw a `DimensionMismatch`.

"""
compute_shearheating(s::AbstractShearheating, τ, ε, ε_el)

"""
    H_s = ComputeShearheating(s::AbstractShearheating, τ, ε)

Computes the shear heating source term when there is no elasticity

```math
H_s = \\Chi \\cdot \\tau_{ij}  \\dot{\\varepsilon}_{ij}
```

# Parameters
- ``\\Chi`` : The efficiency of shear heating (between 0-1)
- ``\\tau_{ij}`` : The full deviatoric stress tensor [4 components in 2D; 9 in 3D]
- ``\\dot{\\varepsilon}_{ij}`` : The full deviatoric strainrate tensor
"""
@inline function compute_shearheating(s::AbstractShearheating{_T}, τ::Any, ε::Any) where {_T}
    return compute_shearheating(s, τ, ε, nothing)
end

"""
    compute_shearheating!(H_s, s::AbstractShearheating,  τ, ε, ε_el)

Computes the shear heating source term in-place

```math
H_s = \\Chi \\cdot \\tau_{ij} ( \\dot{\\varepsilon}_{ij} - \\dot{\\varepsilon}^{el}_{ij})
```

# Parameters
- ``\\Chi`` : The efficiency of shear heating (between 0-1)
- ``\\tau_{ij}`` : The full deviatoric stress tensor [4 components in 2D; 9 in 3D]
- ``\\dot{\\varepsilon}_{ij}`` : The full deviatoric strainrate tensor
- ``\\dot{\\varepsilon}^{el}_{ij}`` : The full elastic deviatoric strainrate tensor

*NOTE:*
The shear heating terms require the full deviatoric stress & strain rate tensors, i.e.:

```math
2D: \\tau_{ij} = \\left(
                \\begin{matrix}
                    \\tau_{xx} & \\tau_{xz} \\\\
                    \\tau_{zx} & \\tau_{zz}
                \\end{matrix}
            \\right)
```
Since ``\\tau_{zx}=\\tau_{xz}``, most geodynamic codes only take one of the terms into account; shear heating requires all components to be used,
or a tuple of 3 or 6 arrays in the Voigt notation described in [`compute_shearheating`](@ref)!
"""
compute_shearheating!(H_s, s::AbstractShearheating, τ, ε, ε_el)

"""
    compute_shearheating!(H_s, s::AbstractShearheating, τ, ε)

Computes the shear heating source term `H_s` in-place when there is no elasticity

```math
H_s = \\Chi \\cdot \\tau_{ij}  \\dot{\\varepsilon}_{ij}
```

# Parameters
- ``\\Chi`` : The efficiency of shear heating (between 0-1)
- ``\\tau_{ij}`` : The full deviatoric stress tensor [4 components in 2D; 9 in 3D]
- ``\\dot{\\varepsilon}_{ij}`` : The full deviatoric strainrate tensor
"""
compute_shearheating!(H_s, s::AbstractShearheating, τ, ε)

"""
    compute_shearheating!(H_s, MatParam::AbstractMaterialParamsStruct, τ, ε, [ε_el])
    compute_shearheating!(H_s, MatParam, Phases, τ, ε, [ε_el])

Computes the shear heating source term in-place from the `ShearHeat` law of a material, or from those of several
materials. A material without such a law does not heat.

`Phases` holds the phase number of every point. A floating-point array with one more dimension than `H_s` holds phase
ratios instead, with the ratio of the `k`-th material at point `I` in `Phases[I, k]`.
"""
function compute_shearheating!(
        H_s::AbstractArray, MatParam::NTuple{K, AbstractMaterialParamsStruct}, Phases::AbstractArray{<:Integer},
        τ::TensorFields, ε::TensorFields, ε_el::Union{Nothing, TensorFields} = nothing
    ) where {K}
    return _compute_shearheating!(i -> (MatParam, Int(Phases[i])), H_s, τ, ε, ε_el)
end

function compute_shearheating!(
        H_s::AbstractArray{<:Any, N}, MatParam::NTuple{K, AbstractMaterialParamsStruct}, PhaseRatios::AbstractArray{<:AbstractFloat, M},
        τ::TensorFields, ε::TensorFields, ε_el::Union{Nothing, TensorFields} = nothing
    ) where {N, M, K}
    M == N + 1 || throw(DimensionMismatch("the phase ratios must have one dimension more than H_s"))
    size(PhaseRatios, M) >= K ||
        throw(DimensionMismatch(lazy"phase ratios of $(size(PhaseRatios, M)) materials; got $K materials"))
    points = CartesianIndices(H_s)
    return _compute_shearheating!(i -> (MatParam, ntuple(k -> PhaseRatios[points[i], k], Val(K))), H_s, τ, ε, ε_el)
end

function compute_shearheating!(
        H_s::AbstractArray, MatParam::AbstractVector{<:AbstractMaterialParamsStruct}, Phases::AbstractArray,
        τ::TensorFields, ε::TensorFields, ε_el::Union{Nothing, TensorFields} = nothing
    )
    return compute_shearheating!(H_s, Tuple(MatParam), Phases, τ, ε, ε_el)
end

function compute_shearheating(s::AbstractMaterialParamsStruct, args::Vararg{Any, N}) where {N}
    if isempty(s.ShearHeat)
        return 0.0e0  # return zero if not specified
    else
        return compute_shearheating(s.ShearHeat[1], args...)
    end
end

# `τ` and `ε` are the least this can be called with: a shorter call would dispatch
# back here through `compute_param`, since no `compute_shearheating(s, args)` exists.
compute_shearheating(MatParam, τ, ε, args::Vararg{Any, N}) where {N} = compute_param(compute_shearheating, MatParam, τ, ε, args...)

end
