export DruckerPrager_regularised

# DruckerPrager_regularised  -------------------------------------------------------
"""
    DruckerPrager_regularised(ϕ=30, Ψ=0, C=10e6Pa, η_vp=1e20Pa*s)

Sets parameters for regularized Drucker-Prager plasticity, where the yield stress ``\\sigma_{y}`` is computed by
```math
    \\sigma_{y} = (P-P_f)\\sin(ϕ) + C\\cos(ϕ) + 2 \\eta_{vp} \\dot{\\varepsilon}^{pl}_{II}
```
with ``\\phi`` being the friction angle (in degrees), ``C`` cohesion, ``P`` dynamic pressure, ``P_f`` the fluid pressure (both positive under compression), ``\\eta_{vp}`` the regularization viscosity and ``\\dot{\\varepsilon}^{pl}_{II} = \\dot{\\lambda}/2`` the invariant of the plastic strain rate.

*Yielding* occurs when the second invariant of the deviatoric stress tensor, ``\\tau_{II}=(0.5\\tau_{ij}\\tau_{ij})^{0.5}`` touches the yield stress.
This can be computed with the yield function ``F`` and the plastic flow potential ``Q``, which are respectively given by
```math
    F = \\tau_{II} - \\cos(ϕ)C - \\sin(ϕ)(P-P_f) - 2 \\eta_{vp} \\dot{\\varepsilon}^{pl}_{II}
```
```math
    Q = \\tau_{II} - \\sin(Ψ)(P-P_f)
```
Here, Ψ is the dilation angle, which must be zero for incompressible setups.

Plasticity is activated when ``F(\\tau_{II}^{trial})`` (the yield function computed with a trial stress) is >0. In that case, plastic strainrate ``\\dot{\\varepsilon}^{pl}_{ij}`` is computed by:
```math
    \\dot{\\varepsilon}^{pl}_{ij} = \\dot{\\lambda} \\frac{\\partial Q}{\\partial \\sigma_{ij}}
```
where ``\\dot{\\lambda}`` is a (scalar) that is nonzero and chosen such that the resulting stress gives ``F(\\tau_{II}^{final})=0``, and ``\\sigma_{ij}=-P + \\tau_{ij}`` denotes the total stress tensor.

The constructor throws an `ArgumentError` unless ``0 ≤ ϕ < 90``, `Ψ` is finite, `C` is not `NaN`, and `η_vp` is finite
and not negative. If `softening_ϕ` is a [`LinearSoftening`](@ref), [`NonLinearSoftening`](@ref) or
[`DecaySoftening`](@ref), the friction angles that it gives at any accumulated strain must lie in the same range. If
`softening_C` is one of these laws, it must not give a cohesion below zero. The range of other softening laws is not
known to the constructor. The fields `sinϕ`, `cosϕ`, `sinΨ` and `cosΨ` are computed
from the angles, and giving other values throws an `ArgumentError`.

# Example
```jldoctest
julia> pl = DruckerPrager_regularised(ϕ=30, C=10e6Pa, η_vp=1e20Pa*s)
Regularized Drucker-Prager plasticity with: C = 1.0e7 Pa, ϕ = 30.0ᵒ, Ψ = 0.0ᵒ, η_vp=1.0e20 Pa s
```
"""
@with_kw_noshow struct DruckerPrager_regularised{T, U, U1, U2, S1 <: AbstractSoftening, S2 <: AbstractSoftening} <: AbstractPlasticity{T}
    softening_ϕ::S1 = NoSoftening()
    softening_C::S2 = NoSoftening()
    ϕ::GeoUnit{T, U} = 30NoUnits         # Friction angle
    Ψ::GeoUnit{T, U} = 0NoUnits          # Dilation angle
    sinϕ::GeoUnit{T, U} = sind(ϕ)NoUnits # Friction angle
    cosϕ::GeoUnit{T, U} = cosd(ϕ)NoUnits # Friction angle
    sinΨ::GeoUnit{T, U} = sind(Ψ)NoUnits # Dilation angle
    cosΨ::GeoUnit{T, U} = cosd(Ψ)NoUnits # Dilation angle
    C::GeoUnit{T, U1} = 10.0e6Pa           # Cohesion
    η_vp::GeoUnit{T, U2} = 1.0e20Pa * s      # regularisation viscosity

    function DruckerPrager_regularised{T, U, U1, U2, S1, S2}(
            softening_ϕ, softening_C, ϕ, Ψ, sinϕ, cosϕ, sinΨ, cosΨ, C, η_vp
        ) where {T, U, U1, U2, S1 <: AbstractSoftening, S2 <: AbstractSoftening}
        s = new{T, U, U1, U2, S1, S2}(softening_ϕ, softening_C, ϕ, Ψ, sinϕ, cosϕ, sinΨ, cosΨ, C, η_vp)
        check_angles(s)
        check_cohesion(s)
        require_nonnegative(s, :η_vp)
        return s
    end
end

DruckerPrager_regularised(args...) = promote_construct(DruckerPrager_regularised, args...)
DruckerPrager_regularised(softening_ϕ::AbstractSoftening, softening_C::AbstractSoftening, args::Vararg{GeoUnit, N}) where {N} = promote_construct(DruckerPrager_regularised, softening_ϕ, softening_C, args...)

function isvolumetric(s::DruckerPrager_regularised)
    @unpack_val Ψ = s
    return Ψ == 0 ? false : true
end

function param_info(s::DruckerPrager_regularised) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"F = \tau_{II} - \cos(ϕ)C - \sin(ϕ)(P-P_f) - 2\eta_{vp}\dot{\varepsilon}^{pl}_{II}; Q=\tau_{II} - \sin(Ψ)(P-P_f)",
    )
end

# Calculation routines
function (s::DruckerPrager_regularised)(;
        P = 0.0, τII = 0.0, Pf = 0.0, λ = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    )
    Tc = precision_of(P)
    τII, Pf, λ, EII, perturbation_C = convert_precision(Tc, (τII, Pf, λ, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C, η_vp = s
    ϕ = s.softening_ϕ(EII, ϕ)
    C = s.softening_C(EII, C)
    C *= perturbation_C

    cosϕ, sinϕ = iszero(EII) ? (cosϕ, sinϕ) : (cosd(ϕ), sind(ϕ))
    ε̇II_pl = λ * ∂Q∂τII(s, τII)  # plastic strainrate

    F = τII - cosϕ * C - sinϕ * (P - Pf) - 2 * η_vp * ε̇II_pl # with fluid pressure (set to zero by default)
    return F
end

function (s::DruckerPrager_regularised{_T, U, U1, U2, NoSoftening, S2})(;
        P = 0.0, τII = 0.0, Pf = 0.0, λ = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    ) where {_T, U, U1, U2, S2 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, λ, EII, perturbation_C = convert_precision(Tc, (τII, Pf, λ, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C, η_vp = s
    C = s.softening_C(EII, C)
    C *= perturbation_C

    ε̇II_pl = λ * ∂Q∂τII(s, τII)  # plastic strainrate
    F = τII - cosϕ * C - sinϕ * (P - Pf) - 2 * η_vp * ε̇II_pl # with fluid pressure (set to zero by default)
    return F
end

function (s::DruckerPrager_regularised{_T, U, U1, U2, S1, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, λ = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    ) where {_T, U, U1, U2, S1 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, λ, EII, perturbation_C = convert_precision(Tc, (τII, Pf, λ, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C, η_vp = s
    ϕ = s.softening_ϕ(EII, ϕ)
    C *= perturbation_C

    sinϕ, cosϕ = iszero(EII) ? (sinϕ, cosϕ) : sincosd(ϕ)
    ε̇II_pl = λ * ∂Q∂τII(s, τII)  # plastic strainrate

    F = τII - cosϕ * C - sinϕ * (P - Pf) - 2 * η_vp * ε̇II_pl # with fluid pressure (set to zero by default)
    return F
end

function (s::DruckerPrager_regularised{_T, U, U1, U2, NoSoftening, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, λ = 0.0, perturbation_C = 1.0, kwargs...
    ) where {_T, U, U1, U2}
    Tc = precision_of(P)
    τII, Pf, λ, perturbation_C = convert_precision(Tc, (τII, Pf, λ, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C, η_vp = s
    C *= perturbation_C
    ε̇II_pl = λ * ∂Q∂τII(s, τII)  # plastic strainrate
    F = τII - cosϕ * C - sinϕ * (P - Pf) - 2 * η_vp * ε̇II_pl # with fluid pressure (set to zero by default)
    # F = fma(-cosϕ, C, τII) - fma(sinϕ, (P - Pf),  -2.0 * η_vp * ε̇II_pl) # with fluid pressure (set to zero by default)
    return F
end


"""
    compute_yieldfunction(s::DruckerPrager_regularised; P, τII, Pf, λ, kwargs...)

Computes the plastic yield function `F` for a given second invariant of the deviatoric stress tensor `τII`,  `P` pressure, and `Pf` fluid pressure.
"""
function compute_yieldfunction(
        s::DruckerPrager_regularised; P = 0.0, τII = 0.0, Pf = 0.0, λ = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    )
    return s(; P = P, τII = τII, Pf = Pf, λ = λ, EII = EII, perturbation_C = perturbation_C)
end

"""
    compute_yieldfunction!(F, s::DruckerPrager_regularised; P, τII, Pf=0, λ=0, EII=0, perturbation_C=1, kwargs...)

Computes the plastic yield function `F` for Drucker-Prager plasticity in an in-place manner.
Required input arrays are pressure `P` and the second invariant of the deviatoric stress tensor `τII` at every point.
The fluid pressure `Pf`, the plastic multiplier `λ`, the accumulated plastic strain `EII` and the factor
`perturbation_C` on the cohesion are optional, each a number or an array.
"""
function compute_yieldfunction!(
        F::AbstractArray,
        s::DruckerPrager_regularised;
        P::AbstractArray,
        τII::AbstractArray,
        Pf = zero(eltype(P)),
        λ = zero(eltype(P)),
        EII = zero(eltype(P)),
        perturbation_C = one(eltype(P)),
        kwargs...,
    )
    for i in each_argument_index(F, P, τII, Pf, λ, EII, perturbation_C)
        F[i] = compute_yieldfunction(
            s;
            P = P[i], τII = τII[i], Pf = argument_at(Pf, i), λ = argument_at(λ, i), EII = argument_at(EII, i),
            perturbation_C = argument_at(perturbation_C, i),
        )
    end

    return nothing
end

# Plastic Potential

# Derivatives w.r.t pressure
@inline ∂Q∂P(p::DruckerPrager_regularised, args; kwargs...) = -convert_precision(precision_of(args), NumValue(p.sinΨ))

# Derivatives of yield function
@inline ∂F∂τII(p::DruckerPrager_regularised, τII::_T; kwargs...) where {_T} = _T(1)
@inline ∂F∂P(p::DruckerPrager_regularised, P; EII = 0.0, kwargs...) = -_softened_sinϕ(p, precision_of(P), EII)
@inline ∂F∂λ(p::DruckerPrager_regularised, τII::_T; P = zero(_T), kwargs...) where {_T} = -2 * convert_precision(precision_of(τII), NumValue(p.η_vp)) * ∂Q∂τII(p, τII, P = P)

# Derivatives w.r.t stress tensor

# Hard-coded partial derivatives of the plastic potential Q
for t in (:NTuple, :SVector)
    @eval begin
        ## 3D derivatives
        @inline ∂Q∂τxx(::DruckerPrager_regularised, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[1], 2 * τII)
        @inline ∂Q∂τyy(::DruckerPrager_regularised, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[2], 2 * τII)
        @inline ∂Q∂τzz(::DruckerPrager_regularised, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[3], 2 * τII)
        @inline ∂Q∂τyz(::DruckerPrager_regularised, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[4], τII)
        @inline ∂Q∂τxz(::DruckerPrager_regularised, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[5], τII)
        @inline ∂Q∂τxy(::DruckerPrager_regularised, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[6], τII)
        ## 2D derivatives
        @inline ∂Q∂τxx(::DruckerPrager_regularised, τij::$(t){3, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[1], 2 * τII)
        @inline ∂Q∂τyy(::DruckerPrager_regularised, τij::$(t){3, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[2], 2 * τII)
        @inline ∂Q∂τxy(::DruckerPrager_regularised, τij::$(t){3, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[3], τII)
    end
end

@inline ∂Q∂τII(p::DruckerPrager_regularised, τII::_T; P = zero(_T), kwargs...) where {_T} = one(_T) / 2

"""
    compute_εII(p::DruckerPrager_regularised, λdot::_T, τII::_T, args::NamedTuple)

Returns the invariant ``\\dot{\\lambda}/2`` of the plastic strain rate for a given ``λdot``, or zero unless the
yield function is positive at the stress `τII`, the multiplier `λdot` and the remaining state `args`, such as `P`.
A `τII` or `λ` in `args` is ignored.
"""
function compute_εII(p::DruckerPrager_regularised, λdot::_T, τII::_T, args::NamedTuple = NamedTuple()) where {_T}
    F = compute_yieldfunction(p, merge(args, (; τII, λ = λdot)))
    return F > 0 ? λdot * ∂Q∂τII(p, τII) : zero(_T)
end

# Print info
function show(io::IO, g::DruckerPrager_regularised)
    return print(
        io,
        "Regularized Drucker-Prager plasticity with: C = $(UnitValue(g.C)), ϕ = $(UnitValue(g.ϕ))ᵒ, Ψ = $(UnitValue(g.Ψ))ᵒ, η_vp=$(UnitValue(g.η_vp))",
    )
end
#-------------------------------------------------------------------------
