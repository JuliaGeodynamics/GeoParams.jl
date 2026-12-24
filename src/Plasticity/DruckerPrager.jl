export DruckerPrager

# DruckerPrager  -------------------------------------------------------
"""
    DruckerPrager(ϕ=30, Ψ=0, C=10e6Pa)

Sets parameters for Drucker-Prager plasticity, where the yield stress ``\\sigma_{y}`` is computed by
```math
    \\sigma_{y} = (P-P_f)\\sin(ϕ) + C\\cos(ϕ)
```
with ``\\phi`` being the friction angle (in degrees), ``C`` cohesion, ``P`` dynamic pressure and ``P_f`` the fluid pressure (both positive under compression).
In plane strain this is the Mohr-Coulomb criterion: ``\\tau_{II}`` exceeds ``\\sigma_{y}`` when, on some plane, the shear stress exceeds ``C + \\sigma_n\\tan(ϕ)``, with ``\\sigma_n`` the effective normal stress on that plane.

*Yielding* occurs when the second invariant of the deviatoric stress tensor, ``\\tau_{II}=(0.5\\tau_{ij}\\tau_{ij})^{0.5}`` touches the yield stress.
This can be computed with the yield function ``F`` and the plastic flow potential ``Q``, which are respectively given by
```math
    F = \\tau_{II} - \\cos(ϕ)C - \\sin(ϕ)(P-P_f)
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

The constructor throws an `ArgumentError` unless ``0 ≤ ϕ < 90``, `Ψ` is finite and `C` is not `NaN`. If
`softening_ϕ` is a [`LinearSoftening`](@ref), [`NonLinearSoftening`](@ref) or [`DecaySoftening`](@ref), the friction
angles that it gives at any accumulated strain must lie in the same range. If `softening_C` is one of these laws, it must
not give a cohesion below zero. The range of other softening laws is not known to the constructor. The fields `sinϕ`, `cosϕ`, `sinΨ` and `cosΨ` are computed from the angles, and giving other
values throws an `ArgumentError`.

# Example
```jldoctest
julia> pl = DruckerPrager(ϕ=30, C=10e6Pa)
Drucker-Prager plasticity with: C = 1.0e7 Pa, ϕ = 30.0ᵒ, Ψ = 0.0ᵒ
```
"""
@with_kw_noshow struct DruckerPrager{T, U, U1, S1 <: AbstractSoftening, S2 <: AbstractSoftening} <: AbstractPlasticity{T}
    softening_ϕ::S1 = NoSoftening()
    softening_C::S2 = NoSoftening()
    ϕ::GeoUnit{T, U} = 30NoUnits # Friction angle
    Ψ::GeoUnit{T, U} = 0NoUnits # Dilation angle
    sinϕ::GeoUnit{T, U} = sind(ϕ)NoUnits # Friction angle
    cosϕ::GeoUnit{T, U} = cosd(ϕ)NoUnits # Friction angle
    sinΨ::GeoUnit{T, U} = sind(Ψ)NoUnits # Dilation angle
    cosΨ::GeoUnit{T, U} = cosd(Ψ)NoUnits # Dilation angle
    C::GeoUnit{T, U1} = 10.0e6Pa # Cohesion

    function DruckerPrager{T, U, U1, S1, S2}(
            softening_ϕ, softening_C, ϕ, Ψ, sinϕ, cosϕ, sinΨ, cosΨ, C
        ) where {T, U, U1, S1 <: AbstractSoftening, S2 <: AbstractSoftening}
        s = new{T, U, U1, S1, S2}(softening_ϕ, softening_C, ϕ, Ψ, sinϕ, cosϕ, sinΨ, cosΨ, C)
        check_angles(s)
        check_cohesion(s)
        return s
    end
end

DruckerPrager(args...) = promote_construct(DruckerPrager, args...)
DruckerPrager(softening_ϕ::AbstractSoftening, softening_C::AbstractSoftening, args...) = promote_construct(DruckerPrager, softening_ϕ, softening_C, args...)

function isvolumetric(s::DruckerPrager)
    @unpack_val Ψ = s
    return Ψ == 0 ? false : true
end

function param_info(s::DruckerPrager) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"F = \tau_{II} - \cos(ϕ)C - \sin(ϕ)(P-P_f); Q=\tau_{II} - \sin(Ψ)(P-P_f)",
    )
end

# Calculation routines
function (s::DruckerPrager)(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    )
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C = s
    ϕ = s.softening_ϕ(EII, ϕ)
    C = s.softening_C(EII, C)
    C *= perturbation_C

    cosϕ, sinϕ = iszero(EII) ? (cosϕ, sinϕ) : (cosd(ϕ), sind(ϕ))

    F = τII - cosϕ * C - sinϕ * (P - Pf)   # with fluid pressure (set to zero by default)
    return F
end


function (s::DruckerPrager{_T, U, U1, NoSoftening, S2})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    ) where {_T, U, U1, S2 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C = s
    C = s.softening_C(EII, C)
    C *= perturbation_C

    F = τII - cosϕ * C - sinϕ * (P - Pf)   # with fluid pressure (set to zero by default)
    return F
end

function (s::DruckerPrager{_T, U, U1, S1, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    ) where {_T, U, U1, S1 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C = s
    ϕ = s.softening_ϕ(EII, ϕ)
    C *= perturbation_C

    cosϕ, sinϕ = iszero(EII) ? (cosϕ, sinϕ) : (cosd(ϕ), sind(ϕ))

    F = τII - cosϕ * C - sinϕ * (P - Pf)   # with fluid pressure (set to zero by default)
    return F
end

function (s::DruckerPrager{_T, U, U1, NoSoftening, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, perturbation_C = 1.0, kwargs...
    ) where {_T, U, U1}
    Tc = precision_of(P)
    τII, Pf, perturbation_C = convert_precision(Tc, (τII, Pf, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, ϕ, C = s
    C *= perturbation_C

    F = τII - cosϕ * C - sinϕ * (P - Pf)   # with fluid pressure (set to zero by default)
    return F
end

"""
    compute_yieldfunction(s::DruckerPrager; P, τII, Pf, kwargs...)

Computes the plastic yield function `F` for a given second invariant of the deviatoric stress tensor `τII`,  `P` pressure, and `Pf` fluid pressure.
"""
function compute_yieldfunction(
        s::DruckerPrager; P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    )
    return s(; P = P, τII = τII, Pf = Pf, EII = EII, perturbation_C = perturbation_C)
end

"""
    compute_yieldfunction!(F::AbstractArray{_T,N}, s::DruckerPrager{_T}; P::AbstractArray{_T,N}, τII::AbstractArray{_T,N}, Pf=zero(P)::AbstractArray{_T,N}, kwargs...)

Computes the plastic yield function `F` for Drucker-Prager plasticity in an in-place manner.
Required input arrays are pressure `P` and the second invariant of the deviatoric stress tensor `τII` at every point.
The fluid pressure `Pf`, the accumulated plastic strain `EII` and the factor `perturbation_C` on the cohesion are
optional, each a number or an array.
"""
function compute_yieldfunction!(
        F::AbstractArray,
        s::DruckerPrager;
        P::AbstractArray,
        τII::AbstractArray,
        Pf = zero(eltype(P)),
        EII = zero(eltype(P)),
        perturbation_C = one(eltype(P)),
        kwargs...,
    )
    for i in each_argument_index(F, P, τII, Pf, EII, perturbation_C)
        F[i] = compute_yieldfunction(
            s;
            P = P[i], τII = τII[i], Pf = argument_at(Pf, i), EII = argument_at(EII, i),
            perturbation_C = argument_at(perturbation_C, i),
        )
    end

    return nothing
end

# Plastic Potential

# Derivatives w.r.t pressure
@inline ∂Q∂P(p::DruckerPrager, P = 0.0; τII = 0.0, kwargs...) = -convert_precision(precision_of(P), NumValue(p.sinΨ))

# Derivatives of yield function
@inline ∂F∂τII(p::DruckerPrager, τII::_T; P = zero(_T), kwargs...) where {_T} = _T(1)
@inline ∂F∂P(p::DruckerPrager, P; EII = 0.0, kwargs...) = -_softened_sinϕ(p, precision_of(P), EII)
@inline ∂F∂λ(p::DruckerPrager, τII::_T; P = zero(_T), kwargs...) where {_T} = _T(0)

# Derivatives w.r.t stress tensor

# Hard-coded partial derivatives of the plastic potential Q
for t in (:NTuple, :SVector)
    @eval begin
        ## 3D derivatives
        @inline ∂Q∂τxx(p::DruckerPrager, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[1], 2 * τII)
        @inline ∂Q∂τyy(p::DruckerPrager, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[2], 2 * τII)
        @inline ∂Q∂τzz(p::DruckerPrager, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[3], 2 * τII)
        @inline ∂Q∂τyz(p::DruckerPrager, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[4], τII)
        @inline ∂Q∂τxz(p::DruckerPrager, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[5], τII)
        @inline ∂Q∂τxy(p::DruckerPrager, τij::$(t){6, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[6], τII)
        ## 2D derivatives
        @inline ∂Q∂τxx(p::DruckerPrager, τij::$(t){3, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[1], 2 * τII)
        @inline ∂Q∂τyy(p::DruckerPrager, τij::$(t){3, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[2], 2 * τII)
        @inline ∂Q∂τxy(p::DruckerPrager, τij::$(t){3, T}; τII = second_invariant(τij), kwargs...) where {T} = divide_by_invariant(τij[3], τII)
    end
end

@inline ∂Q∂τII(p::DruckerPrager, τII::_T; P = zero(_T), kwargs...) where {_T} = one(_T) / 2

"""
    compute_εII(p::DruckerPrager, λdot::_T, τII::_T, args::NamedTuple)

Returns the invariant ``\\dot{\\lambda}/2`` of the plastic strain rate for a given ``λdot``, or zero unless the
yield function is positive at the stress `τII` and the remaining state `args`, such as `P`. A `τII` in `args`
is ignored.
"""
function compute_εII(p::DruckerPrager, λdot::_T, τII::_T, args::NamedTuple = NamedTuple()) where {_T}
    F = compute_yieldfunction(p, merge(args, (; τII)))
    return F > 0 ? λdot * ∂Q∂τII(p, τII) : zero(_T)
end

# Print info
function show(io::IO, g::DruckerPrager)
    return print(
        io,
        "Drucker-Prager plasticity with: C = $(UnitValue(g.C)), ϕ = $(UnitValue(g.ϕ))ᵒ, Ψ = $(UnitValue(g.Ψ))ᵒ",
    )
end
#-------------------------------------------------------------------------


#-------------------------------------------------------------------------

# Plastic multiplier
# NOTE: this is not used in the nonlinear iterations, so may not have to be defined for all cases

"""
    lambda(F::T, p::DruckerPrager, ηve::T, ηvp::T; K=zero(T), dt=zero(T), h=zero(T), τij=(one(T), one(T), one(T)))

    Compute the plastic multiplier λ for a Drucker-Prager yield surface. `F` is the trial yield surface,
    `ηve` is the visco-elastic effective viscosity (i.e. `(1/G/dt + 1/η)⁻¹`), `ηvp` is a regularization term,
    `K` is the elastic bulk modulus, h is the harderning, and `τij`` is the stress tensor in Voigt notation.
    Without dilation (`Ψ = 0`), `K` may be infinite, as for incompressible elasticity. With dilation, an infinite `K`
    gives `λ = 0` for `dt > 0` and `NaN` for `dt = 0`, where the product `K dt` has no limit. At zero stress the flow
    direction `∂Q∂τ` is zero and hardening does not contribute.
    The friction and dilation angles are the stored ones: `softening_ϕ` is not applied, and there is no keyword for
    the accumulated strain.
    Equations from Duretz et al. 2019 G3
"""
@inline function lambda(F::T, p::DruckerPrager, ηve::T, ηvp::T; K = zero(T), dt = zero(T), h = zero(T), τij = (one(T), one(T), one(T))) where {T}
    Tc = precision_of(F)
    K, dt, h, τij = convert_precision(Tc, (K, dt, h, τij))
    @unpack_val Tc sinϕ, cosϕ, sinΨ = p
    # zero without dilation, also for an infinite K
    dilation = K * dt * sinΨ * sinϕ
    dilation = ifelse(iszero(sinΨ), zero(dilation), dilation)
    return F * inv(ηve + ηvp + dilation + h * cosϕ * dt * plastic_strain(p, τij, one(T)))
end
#-------------------------------------------------------------------------
