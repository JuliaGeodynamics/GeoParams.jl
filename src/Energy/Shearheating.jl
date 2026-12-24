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
        Equation = L"\H_s = \Chi \tau_{ij}(\dot{\varepsilon}_{ij} - \dot{\varepsilon}^{el}_{ij})",
    )
end

# In-place routine
function compute_shearheating!(H_s::AbstractArray, s::ConstantShearheating, τ::NTuple{N, AbstractArray}, ε::NTuple{N, AbstractArray}, ε_el::Union{Nothing, NTuple{N, AbstractArray}}) where {N}
    V = Val(N)

    @inline f(x, i) = ntuple(j -> x[j][i], V)
    @inline f(::Nothing, i) = nothing

    for i in eachindex(H_s)
        τ_i = f(τ, i)
        ε_i = f(ε, i)
        ε_el_i = f(ε_el, i)
        H_s[i] = compute_shearheating(s, τ_i, ε_i, ε_el_i)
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

@inline _compute_shearheating(τ, ε, ::Nothing) = sum(τi * εi for (τi, εi) in zip(τ, ε))
@inline _compute_shearheating(τ, ε, ε_el) = sum(τi * (εi - εi_el) for (τi, εi, εi_el) in zip(τ, ε, ε_el))
@inline _compute_shearheating(τ::NTuple, ε::NTuple, ε_el::NTuple) = @.(τ * (ε - ε_el)) |> sum
@inline _compute_shearheating(τ::NTuple, ε::NTuple, ::Nothing) = @.(τ * ε) |> sum
# Symmetric 2D tensors (assuming Voigts notations)
@inline _compute_shearheating(τ::NTuple{3}, ε::NTuple{3}, ε_el::NTuple{3}) = _compute_shearheating((τ..., τ[end]), (ε..., ε[end]), (ε_el..., ε_el[end]))
@inline _compute_shearheating(τ::NTuple{3}, ε::NTuple{3}, ::Nothing) = _compute_shearheating((τ..., τ[end]), (ε..., ε[end]), nothing)
# Symmetric 3D tensors (assuming Voigts notations)
@inline _compute_shearheating(τ::NTuple{6}, ε::NTuple{6}, ε_el::NTuple{6}) = _compute_shearheating((τ..., τ[4:end]...), (ε..., ε[4:end]...), (ε_el..., ε_el[4:end]...))
@inline _compute_shearheating(τ::NTuple{6}, ε::NTuple{6}, ::Nothing) = _compute_shearheating((τ..., τ[4:end]...), (ε..., ε[4:end]...), nothing)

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
in 3D; each shear component then counts twice. This applies only if all arguments are tuples of 3 or 6 numbers, and
the numbers within each tuple have the same type. Anything else, such as a `Vector`, an `SVector` or the tuple
`(1.0, 2.0, 3)`, is summed entry by entry, and must hold all 4 or 9 components.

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
or a tuple of 3 or 6 arrays of the same element type in the Voigt notation described in [`compute_shearheating`](@ref)!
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
@inline function compute_shearheating!(H_s, s::AbstractShearheating, τ, ε)
    return compute_shearheating!(H_s, s, τ, ε, nothing)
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
compute_shearheating!(args::Vararg{Any, N}) where {N} = compute_param!(compute_shearheating!, args...)

end
