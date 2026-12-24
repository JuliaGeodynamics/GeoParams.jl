export DruckerPragerCap
export compute_tensile_cap, compute_flowpotential, compute_flowpotential!


# DruckerPragerCap  -------------------------------------------------------
"""
    DruckerPragerCap(ϕ=30, Ψ=0, C=10e6Pa, η_vp=1e20Pa*s, pT=-1e5Pa)

Sets parameters for Drucker-Prager-Cap plasticity, as described in Popov et al. (2025),
Geoscientific Model Development. The yield surface has two branches selected by the stress state:
a mode-2 Drucker-Prager shear branch at high pressure and a mode-1 tensile cap near the tensile
strength `pT`. The yield function ``F`` and plastic flow potential ``Q`` are
```math
    F = \\tau_{II} - kP - c \\quad\\text{or}\\quad a\\left(\\sqrt{\\tau_{II}^2 + (P-p_y)^2} - R_y\\right)
```
```math
    Q = \\tau_{II} - k_q P - \\text{const} \\quad\\text{or}\\quad b\\left(\\sqrt{\\tau_{II}^2 + (P-p_q)^2} - R_f\\right)
```
where the first form is the shear branch and the second the tensile cap. The shear branch of ``F`` applies where
``\\tau_{II}(p_y - p_d) ≥ \\tau_d(p_y - P)``, with ``(p_d, \\tau_d)`` the delimiter point at which the line and the
circle ``F = 0`` meet. On the yield surface the branch thus changes at ``P = p_d``; elsewhere the pressure at which it
changes depends on ``\\tau_{II}``. The branches of ``Q`` are separated in the same way, with ``p_q`` in place of
``p_y``. As in [`DruckerPrager`](@ref),
plastic strain rate is ``\\dot{\\varepsilon}^{pl}_{ij} = \\dot{\\lambda}\\,\\partial Q/\\partial \\sigma_{ij}``,
and `η_vp` is the viscosity of a Duvaut-Lions (Duretz-type) viscoplastic regularisation. `F` and `Q` are those of the
rate-independent law: `η_vp` is stored for the return mapping of a solver and does not enter them.
The branches of `Q` join smoothly on the ray from ``(p_q, 0)`` through ``(p_d, \\tau_d)``, for a dilation angle of
either sign. For `Ψ < 0` the ray leans to pressures above ``p_q``, so that the cap reaches beyond ``p_d``.

# Fields
- `C::T`: The cohesion parameter.
- `ϕ::T`: The friction angle (in degrees).
- `Ψ::T`: The dilatancy angle (in degrees).
- `η_vp::T`: The Duvaut-Lions regularisation viscosity for the plasticity model.
- `pT::T`: The tensile strength, a pressure at or below zero and not below the apex ``-C\\cot(ϕ)`` of the shear branch.

The constructor throws an `ArgumentError` unless ``0 ≤ ϕ < 90``, `Ψ`, `C` and `pT` are finite, `pT ≤ 0`,
``C\\cos(ϕ) + p_T\\sin(ϕ) ≥ 0`` and ``\\sin(Ψ) > \\sin(ϕ) - \\sqrt{1 + \\sin(ϕ)^2}``. With `pT` above
the apex, the last condition puts the center ``p_q`` of the flow potential above `pT` and the radius ``R_f`` above
zero; the smallest dilation angle is -90° at ``ϕ = 0`` and about -38° at ``ϕ = 30``. With `pT` at the apex the cap
vanishes, ``p_q = p_T`` and ``R_f = 0`` for any `Ψ`, and the law is Drucker-Prager. The fields
`sinϕ`, `cosϕ`, `sinΨ` and `cosΨ` are computed from the angles, and giving other values throws an `ArgumentError`.

If `softening_ϕ` or `softening_Ψ` is a [`LinearSoftening`](@ref), [`NonLinearSoftening`](@ref) or
[`DecaySoftening`](@ref), the conditions must also hold at the angles that it gives for any accumulated strain, and
the last one for every pair of these angles, whether or not both occur at the same strain. If `softening_C` is one of
these laws, it must not give a cohesion below zero. The
range of other softening laws is not known to the constructor: where such a law raises `ϕ` so far that `pT` lies below
the apex, the radius of the cap is zero.

When cohesion softens, `pT` is scaled by the same cohesion ratio to preserve the cap geometry.

# Example
```jldoctest
julia> pl = DruckerPragerCap(ϕ=30, C=10e6Pa, pT=-1e5Pa)
DruckerPragerCap(ϕ=30.0, Ψ=0.0, C=1.0e7 Pa, η_vp=1.0e20 Pa s, pT=-100000.0 Pa)
```
"""
@with_kw_noshow struct DruckerPragerCap{T, U, U1, U2, S1 <: AbstractSoftening, S2 <: AbstractSoftening, S3 <: AbstractSoftening} <: AbstractPlasticity{T}
    softening_ϕ::S1 = NoSoftening()
    softening_C::S2 = NoSoftening()
    softening_Ψ::S3 = NoSoftening()
    ϕ::GeoUnit{T, U} = 30NoUnits         # Friction angle
    Ψ::GeoUnit{T, U} = 0NoUnits          # Dilation angle
    # computational parameters (precomputed, to speed up later calculations)
    sinϕ::GeoUnit{T, U} = sind(ϕ)NoUnits # Friction angle
    cosϕ::GeoUnit{T, U} = cosd(ϕ)NoUnits # Friction angle
    sinΨ::GeoUnit{T, U} = sind(Ψ)NoUnits # Dilation angle
    cosΨ::GeoUnit{T, U} = cosd(Ψ)NoUnits # Dilation angle
    C::GeoUnit{T, U1} = 10.0e6Pa           # Cohesion
    η_vp::GeoUnit{T, U2} = 1.0e20Pa * s      # regularisation viscosity
    pT::GeoUnit{T, U1} = -1.0e5Pa           # Tensile strength

    function DruckerPragerCap{T, U, U1, U2, S1, S2, S3}(
            softening_ϕ, softening_C, softening_Ψ, ϕ, Ψ, sinϕ, cosϕ, sinΨ, cosΨ, C, η_vp, pT
        ) where {T, U, U1, U2, S1 <: AbstractSoftening, S2 <: AbstractSoftening, S3 <: AbstractSoftening}
        s = new{T, U, U1, U2, S1, S2, S3}(
            softening_ϕ, softening_C, softening_Ψ, ϕ, Ψ, sinϕ, cosϕ, sinΨ, cosΨ, C, η_vp, pT
        )
        check_angles(s)
        check_tensile_strength(s)
        check_cohesion(s)
        check_softened_dilation(s)
        return s
    end
end

# The cap meets the shear branch only for a tensile strength between the apex -C cot(ϕ) and zero. The
# tolerance admits the apex itself after rounding, also to Float32. The apex rises with ϕ. Softening of
# the cohesion scales pT too and does not affect the condition.
function check_tensile_strength(s::DruckerPragerCap)
    C, pT = NumValue(s.C), NumValue(s.pT)
    isfinite(C) && isfinite(pT) ||
        throw(ArgumentError("DruckerPragerCap requires finite C and pT; got C = $(UnitValue(s.C)), pT = $(UnitValue(s.pT))"))
    pT ≤ 0 ||
        throw(ArgumentError("DruckerPragerCap requires a tensile strength pT ≤ 0; got pT = $(UnitValue(s.pT))"))
    above_apex(sinϕ, cosϕ) = -pT * sinϕ ≤ (1 + 16 * eps(Float32)) * C * cosϕ
    above_apex(NumValue(s.sinϕ), NumValue(s.cosϕ)) ||
        throw(ArgumentError("DruckerPragerCap requires C cos(ϕ) + pT sin(ϕ) ≥ 0, a tensile strength not below the apex of the shear branch; got C = $(UnitValue(s.C)), pT = $(UnitValue(s.pT)), ϕ = $(UnitValue(s.ϕ))"))
    ϕ = NumValue(s.ϕ)
    ϕmax = last(softened_range(s.softening_ϕ, ϕ))
    ϕmax == ϕ || above_apex(sincosd(ϕmax)...) ||
        throw(ArgumentError("DruckerPragerCap requires C cos(ϕ) + pT sin(ϕ) ≥ 0 at every friction angle that softening_ϕ gives; got C = $(UnitValue(s.C)), pT = $(UnitValue(s.pT)), and ϕ up to $ϕmax"))
    return nothing
end

# With pT above the apex, the radius Rf of the flow potential cap is positive for sinΨ > sinϕ - √(1 + sinϕ²), a
# bound that rises with ϕ.
# Below it the center pq lies below pT, and plastic flow at pressures between them compacts instead of dilating.
function check_softened_dilation(s::DruckerPragerCap)
    Ψmin, Ψmax = softened_range(s.softening_Ψ, NumValue(s.Ψ))
    isfinite(Ψmin) && isfinite(Ψmax) ||
        throw(ArgumentError("DruckerPragerCap requires a finite dilation angle at every accumulated strain; softening_Ψ gives Ψ between $Ψmin and $Ψmax"))
    ϕmax = last(softened_range(s.softening_ϕ, NumValue(s.ϕ)))
    sinϕ = sind(ϕmax)
    # -1 if an angle -90 + 360k lies in the range
    sinΨ = 360 * cld(Ψmin + 90, 360) - 90 ≤ Ψmax ? -one(sinϕ) : min(sind(Ψmin), sind(Ψmax))
    sinΨ > sinϕ - sqrt(1 + sinϕ^2) ||
        throw(ArgumentError("DruckerPragerCap requires sin(Ψ) > sin(ϕ) - √(1 + sin(ϕ)²) at every pair of angles that softening_ϕ and softening_Ψ give; got Ψ between $Ψmin and $Ψmax, and ϕ up to $ϕmax"))
    return nothing
end

DruckerPragerCap(args...) = _DruckerPragerCap(args[1:3]..., convert.(GeoUnit, args[4:end])...)
function _DruckerPragerCap(
        softening_ϕ::S1,
        softening_C::S2,
        softening_Ψ::S3,
        ϕ::GeoUnit{T1, U},
        Ψ::GeoUnit{T2, U},
        sinϕ::GeoUnit{T3, U},
        cosϕ::GeoUnit{T4, U},
        sinΨ::GeoUnit{T5, U},
        cosΨ::GeoUnit{T6, U},
        C::GeoUnit{T7, U1},
        η_vp::GeoUnit{T8, U2},
        pT::GeoUnit{T9, U3},
    ) where {
        T1, T2, T3, T4, T5, T6, T7, T8, T9, U, U1, U2, U3,
        S1 <: AbstractSoftening, S2 <: AbstractSoftening, S3 <: AbstractSoftening,
    }
    C, pT = _promote_cap_pressure_units(C, pT)
    T = promote_type(T1, T2, T3, T4, T5, T6, T7, T8, T9)
    U1p = typeof(C).parameters[2]
    return DruckerPragerCap{T, U, U1p, U2, S1, S2, S3}(
        softening_ϕ,
        softening_C,
        softening_Ψ,
        convert(GeoUnit{T, U}, ϕ),
        convert(GeoUnit{T, U}, Ψ),
        convert(GeoUnit{T, U}, sinϕ),
        convert(GeoUnit{T, U}, cosϕ),
        convert(GeoUnit{T, U}, sinΨ),
        convert(GeoUnit{T, U}, cosΨ),
        convert(GeoUnit{T, U1p}, C),
        convert(GeoUnit{T, U2}, η_vp),
        convert(GeoUnit{T, U1p}, pT),
    )
end

function _promote_cap_pressure_units(C::GeoUnit, pT::GeoUnit)
    if !isdimensional(C) && isdimensional(pT)
        @warn "DruckerPragerCap: C was given without units but pT carries units; interpreting C in $(pT.unit). " maxlog = 1
        return GeoUnit(C.val * pT.unit), pT
    elseif isdimensional(C) && !isdimensional(pT)
        @warn "DruckerPragerCap: pT was given without units but C carries units; interpreting pT in $(C.unit). " maxlog = 1
        return C, GeoUnit(pT.val * C.unit)
    elseif isdimensional(C) && pT.unit != C.unit
        return C, GeoUnit(uconvert(C.unit, pT.val * pT.unit))
    end
    return C, pT
end

function isvolumetric(s::DruckerPragerCap)
    @unpack_val Ψ = s
    return !iszero(Ψ)
end

function param_info(s::DruckerPragerCap)
    return MaterialParamsInfo(;
        Equation = L"F = \tau_{II} - kP - c \;\;\mathrm{or}\;\; a(\sqrt{\tau_{II}^2 + (P-p_y)^2} - R_y),\; Q = \tau_{II} - k_q P - \mathrm{const} \;\mathrm{or}\;\; b(\sqrt{\tau_{II}^2 + (P-p_q)^2} - R_f)",
    )
end


"""
    compute_tensile_cap(sinϕ, cosϕ, sinψ, C, pT)

Compute smooth tensile-cap parameters from Popov et al. (2025).
"""
@inline function compute_tensile_cap(sinϕ::T, cosϕ::T, sinψ::T, C::T, pT::T) where {T}
    k = sinϕ
    kq = sinψ
    c = C * cosϕ
    a = sqrt(one(T) + k^2)
    b = sqrt(one(T) + kq^2)
    cosa = inv(a)
    sina = k * cosa
    # The radius Ry vanishes where pT reaches the apex -c/k of the shear branch. Every length below is
    # a multiple of it, so that rounding there neither makes it negative nor divides zero by zero.
    Ry = max(muladd(k, pT, c), zero(T)) * cosa * inv(one(T) - sina)
    py = pT + Ry
    pd = @muladd py - Ry * sina
    τd = Ry * cosa # delimiter point
    pq = @muladd pd + kq * τd
    Rf = pq - pT
    # point where the shear branch of the flow potential touches its cap, and the ratio of the
    # distance between (pd, τd) and (pq, 0) to Rf
    sdf = Rf * inv(b)
    pdf = @muladd pq - kq * sdf
    normvRf = b * cosa * inv(one(T) - sina + kq * cosa)

    return (; k, kq, c, a, b, py, Ry, pd, τd, pq, Rf, pdf, sdf, normvRf)
end
# The softened strengths may be dual numbers while the angles are not.
@inline compute_tensile_cap(args::Vararg{Any, 5}) = compute_tensile_cap(promote(args...)...)

@inline function _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    C = s.softening_C(EII, C) * perturbation_C
    C₀ = convert_precision(precision_of(C), s.C.val)
    pT *= iszero(C₀) ? one(C) : C / C₀
    return C, pT
end

# Cap geometry in the precision `Tc`, with the parameters softened at the accumulated strain `EII`.
@inline function _softened_cap(s, ::Type{Tc}, EII, perturbation_C) where {Tc}
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    ϕ = s.softening_ϕ(EII, ϕ)
    Ψ = s.softening_Ψ(EII, Ψ)
    sinϕ, cosϕ = iszero(EII) ? (sinϕ, cosϕ) : sincosd(ϕ)
    sinΨ = iszero(EII) ? sinΨ : sind(Ψ)
    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    return compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)
end

# Only values are compared: equal dual numbers compare by their partials, which would take a point on the
# boundary, such as the center of the cap, into the other branch.
@inline ismode2_yield(py, pd, τd, τII, P) = _plain(τII * (py - pd)) ≥ _plain(τd * (py - P))
@inline ismode2_flowpotential(pq, pd, τd, τII, P) = _plain(τII * (pq - pd)) ≥ _plain(τd * (pq - P))

@inline function compute_F(k, c, py, a, Ry, pd, τd, τII, P)
    F = if ismode2_yield(py, pd, τd, τII, P)
        @muladd τII - k * P - c
    else
        a * (hypot(τII, P - py) - Ry)
    end
    return F
end

@inline function compute_Q(cp, τII, P)
    Q = if ismode2_flowpotential(cp.pq, cp.pd, cp.τd, τII, P)
        cons = cp.sdf - cp.kq * cp.pdf
        @muladd τII - cp.kq * P - cons
    else
        cons = cp.Rf
        Rq = hypot(τII, (P - cp.pq))
        cp.b * (Rq - cons)
    end
    return Q
end


"""
    _Aτ_Ap(cp, τII, P)

Flow-potential scalar coefficients from Popov et al. (2025), Eq. 43.

The full tensor gradient of Q is decomposed in Eq. 21-22 as:

    ∂Q/∂σ_ij = B_τ · τ_ij + B_p · δ_ij

where B_τ and B_p are the tensor coefficients. Eq. 43 defines the scalar
invariant-level coefficients A_τ and A_p, which relate to actual derivatives as:

- A_τ = ∂Q/∂τII / 2     (half the actual τII-derivative of Q)
- A_p = -∂Q/∂P          (negated actual P-derivative of Q)

To recover actual derivatives:  ∂Q/∂τII = 2A_τ,  ∂Q/∂P = -A_p.
"""
@inline function _Aτ_Ap(cp, τII, P)
    @unpack pq, pd, τd, b, kq = cp

    # Both branches return this type, also when only some of the state are dual numbers.
    T = promote_type(typeof(τII), typeof(P), typeof(pq))
    if ismode2_flowpotential(pq, pd, τd, τII, P)
        return one(T) / 2, convert(T, kq)
    else
        Rq = hypot(τII, P - pq)
        if iszero(_plain(Rq))
            return zero(T), zero(T)
        end
        inv_Rq = inv(Rq)
        return b * τII * inv_Rq / 2, - b * (P - pq) * inv_Rq
    end
end


# DPCap yield function
function (s::DruckerPragerCap)(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...
    )
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    ϕ = s.softening_ϕ(EII, ϕ)
    Ψ = s.softening_Ψ(EII, Ψ)

    sinϕ, cosϕ = iszero(EII) ? (sinϕ, cosϕ) : sincosd(ϕ)
    sinΨ = iszero(EII) ? sinΨ : sind(Ψ)
    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, NoSoftening, NoSoftening, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s

    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, NoSoftening, NoSoftening, S3})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2, S3 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    Ψ = s.softening_Ψ(EII, Ψ)
    sinΨ = iszero(EII) ? sinΨ : sind(Ψ)

    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, NoSoftening, S2, S3})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2, S2 <: AbstractSoftening, S3 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    Ψ = s.softening_Ψ(EII, Ψ)
    sinΨ = iszero(EII) ? sinΨ : sind(Ψ)

    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, NoSoftening, S2, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2, S2 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s

    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, S1, S2, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2, S1 <: AbstractSoftening, S2 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    ϕ = s.softening_ϕ(EII, ϕ)

    sinϕ, cosϕ = iszero(EII) ? (sinϕ, cosϕ) : sincosd(ϕ)
    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, S1, NoSoftening, NoSoftening})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2, S1 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    ϕ = s.softening_ϕ(EII, ϕ)

    sinϕ, cosϕ = iszero(EII) ? (sinϕ, cosϕ) : sincosd(ϕ)
    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end

function (s::DruckerPragerCap{_T, U, U1, U2, S1, NoSoftening, S3})(;
        P = 0.0, τII = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...,
    ) where {_T, U, U1, U2, S1 <: AbstractSoftening, S3 <: AbstractSoftening}
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    @unpack_val Tc sinϕ, cosϕ, sinΨ, ϕ, Ψ, C, pT = s
    ϕ = s.softening_ϕ(EII, ϕ)
    Ψ = s.softening_Ψ(EII, Ψ)

    sinϕ, cosϕ = iszero(EII) ? (sinϕ, cosϕ) : sincosd(ϕ)
    sinΨ = iszero(EII) ? sinΨ : sind(Ψ)
    C, pT = _soften_cap_cohesion(s, EII, perturbation_C, C, pT)
    cp = compute_tensile_cap(sinϕ, cosϕ, sinΨ, C, pT)

    F = compute_F(cp.k, cp.c, cp.py, cp.a, cp.Ry, cp.pd, cp.τd, τII, P - Pf)
    return F
end
"""
    compute_yieldfunction(s::DruckerPragerCap; P, τII, Pf, kwargs...)

Computes the plastic yield function `F` for a given second invariant of the deviatoric stress tensor `τII`,  `P` pressure, and `Pf` fluid pressure.
"""
function compute_yieldfunction(
        s::DruckerPragerCap;
        P = 0.0,
        τII = 0.0,
        Pf = 0.0,
        EII = 0.0,
        perturbation_C = 1.0,
        kwargs...,
    )
    return s(; P = P, τII = τII, Pf = Pf, EII = EII, perturbation_C = perturbation_C)
end

"""
    compute_yieldfunction!(F, s::DruckerPragerCap; P, τII, Pf, kwargs...)

Computes the plastic yield function `F` for a given second invariant of the deviatoric stress tensor `τII`,  `P` pressure, and `Pf` fluid pressure, and stores the result in `F`.
`P` and `τII` are arrays; `Pf`, `EII` and `perturbation_C` are each a number or an array.
"""
function compute_yieldfunction!(
        F::AbstractArray,
        s::DruckerPragerCap;
        P::AbstractArray,
        τII::AbstractArray,
        Pf = zero(eltype(P)),
        EII = zero(eltype(P)),
        perturbation_C = 1.0,
        kwargs...,
    )
    for i in each_argument_index(F, P, τII, Pf, EII, perturbation_C)
        F[i] = compute_yieldfunction(s; P = P[i], τII = τII[i], Pf = argument_at(Pf, i), EII = argument_at(EII, i), perturbation_C = argument_at(perturbation_C, i))
    end
    return nothing
end

"""
    compute_flowpotential(s::DruckerPragerCap; P, τII, Pf=0, EII=0, kwargs...)

Returns the value of the plastic flow potential `Q` of the Drucker-Prager-Cap law `s` at the given
pressure `P`, second stress invariant `τII`, fluid pressure `Pf`, and accumulated plastic strain
`EII` (which activates any softening). See [`compute_flowpotential!`](@ref) for the in-place,
array-valued version.
"""
function compute_flowpotential(
        s::DruckerPragerCap;
        P = 0.0,
        τII = 0.0,
        Pf = 0.0,
        EII = 0.0,
        perturbation_C = 1.0,
        kwargs...,
    )
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    cp = _softened_cap(s, Tc, EII, perturbation_C)

    Q = compute_Q(cp, τII, P - Pf)
    return Q
end

@inline compute_flowpotential(s::DruckerPragerCap, args) = compute_flowpotential(s; args...)

"""
    compute_flowpotential!(Q, s::DruckerPragerCap; P, τII, Pf=0, EII=0, kwargs...)

In-place version of [`compute_flowpotential`](@ref) that fills the array `Q` with the flow-potential
value at each point of the input arrays `P` and `τII`. `Pf`, `EII` and `perturbation_C` are each a number or an array.
"""
function compute_flowpotential!(
        Q::AbstractArray,
        s::DruckerPragerCap;
        P::AbstractArray,
        τII::AbstractArray,
        Pf = zero(eltype(P)),
        EII = zero(eltype(P)),
        perturbation_C = 1.0,
        kwargs...,
    )
    for i in each_argument_index(Q, P, τII, Pf, EII, perturbation_C)
        Q[i] = compute_flowpotential(s; P = P[i], τII = τII[i], Pf = argument_at(Pf, i), EII = argument_at(EII, i), perturbation_C = argument_at(perturbation_C, i))
    end
    return nothing
end

# ∂Q∂P: actual derivative ∂Q/∂P = -Ap
@inline function ∂Q∂P(
        s::DruckerPragerCap,
        P;
        τII = 0.0,
        Pf = 0.0,
        EII = 0.0,
        perturbation_C = 1.0,
        kwargs...,
    )
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    cp = _softened_cap(s, Tc, EII, perturbation_C)
    _, Ap = _Aτ_Ap(cp, τII, P - Pf)
    return -Ap  # ∂Q/∂P = -Ap
end


@inline function ∂Q∂τII(
        s::DruckerPragerCap,
        τII;
        P = 0.0,
        Pf = 0.0,
        EII = 0.0,
        perturbation_C = 1.0,
        kwargs...,
    )
    Tc = precision_of(τII)
    P, Pf, EII, perturbation_C = convert_precision(Tc, (P, Pf, EII, perturbation_C))
    cp = _softened_cap(s, Tc, EII, perturbation_C)
    Aτ, _ = _Aτ_Ap(cp, τII, P - Pf)
    return Aτ
end

@inline function ∂F∂τII(
        s::DruckerPragerCap,
        τII;
        P = 0.0,
        Pf = 0.0,
        EII = 0.0,
        perturbation_C = 1.0,
        kwargs...,
    )
    Tc = precision_of(τII)
    P, Pf, EII, perturbation_C = convert_precision(Tc, (P, Pf, EII, perturbation_C))
    cp = _softened_cap(s, Tc, EII, perturbation_C)

    T = promote_type(typeof(τII), typeof(P - Pf), typeof(cp.py))
    if ismode2_yield(cp.py, cp.pd, cp.τd, τII, P - Pf)
        return one(T)
    else
        Ry = hypot(τII, (P - Pf) - cp.py)
        return iszero(_plain(Ry)) ? zero(T) : cp.a * τII * inv(Ry)
    end
end

@inline function ∂F∂P(
        s::DruckerPragerCap,
        P;
        τII = 0.0,
        Pf = 0.0,
        EII = 0.0,
        perturbation_C = 1.0,
        kwargs...,
    )
    Tc = precision_of(P)
    τII, Pf, EII, perturbation_C = convert_precision(Tc, (τII, Pf, EII, perturbation_C))
    cp = _softened_cap(s, Tc, EII, perturbation_C)

    T = promote_type(typeof(τII), typeof(P - Pf), typeof(cp.py))
    if ismode2_yield(cp.py, cp.pd, cp.τd, τII, (P - Pf))
        return convert(T, -cp.k)
    else
        Ry = hypot(τII, (P - Pf) - cp.py)
        return iszero(_plain(Ry)) ? zero(T) : cp.a * ((P - Pf) - cp.py) * inv(Ry)
    end
end

@inline ∂F∂λ(s::DruckerPragerCap, τII::_T; P = zero(_T), kwargs...) where {_T} = zero(_T)

"""
    compute_εII(p::DruckerPragerCap, λdot::_T, τII::_T, args::NamedTuple)

Returns the invariant ``\\dot{\\lambda} A_\\tau`` of the deviatoric plastic strain rate for a given ``λdot``, with
``A_\\tau`` from [`∂Q∂τII`](@ref), or zero unless the yield function is positive at the stress `τII` and the remaining
state `args`, such as `P`. A `τII` in `args` is ignored.
"""
function compute_εII(p::DruckerPragerCap, λdot::_T, τII::_T, args::NamedTuple = NamedTuple()) where {_T}
    state = merge(args, (; τII))
    F = compute_yieldfunction(p, state)
    εII = λdot * ∂Q∂τII(p, τII; state...)
    return F > 0 ? εII : zero(εII)
end

# Component gradient functions for DruckerPragerCap
#
# These return actual derivatives ∂Q/∂τij, computed from the Popov Eq. 43
# coefficients Aτ = ∂Q/∂τII / 2 via the chain rule:
#
#   ∂Q/∂τij = ∂Q/∂τII · ∂τII/∂τij = 2Aτ · ∂τII/∂τij
#
# where ∂τII/∂τij = 0.5·τij/τII  for diagonal (xx,yy,zz)
#       ∂τII/∂τij =     τij/τII  for shear    (yz,xz,xy)
#
# Result:  diagonal -> Aτ · τij / τII
#          shear    -> 2Aτ · τij / τII

# `Aτ * x / τII` for a stress component `x`. The invariant has no derivative at zero stress. There the cap,
# on which Q is a smooth function of τII², has the limit Aτ / τII = b / 2Rq, and the shear branch is zero by
# convention.
@inline function _flow_component(p::DruckerPragerCap, x, τII; P, Pf, EII, perturbation_C)
    r = ∂Q∂τII(p, τII; P, Pf, EII, perturbation_C) * x / τII
    iszero(_plain(τII)) || return r

    Tc = precision_of(τII)
    P, Pf, EII, perturbation_C = convert_precision(Tc, (P, Pf, EII, perturbation_C))
    cp = _softened_cap(p, Tc, EII, perturbation_C)
    ismode2_flowpotential(cp.pq, cp.pd, cp.τd, zero(Tc), P - Pf) && return zero(r)
    return oftype(r, cp.b / (2 * (cp.pq - (P - Pf))) * x)
end

for t in (:NTuple, :SVector)
    @eval begin
        # --- 3D (6-component Voigt) ---
        # diagonal components: ∂Q/∂τij = Aτ * τij / τII
        @inline function ∂Q∂τxx(p::DruckerPragerCap, τij::$(t){6, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return _flow_component(p, τij[1], τII; P, Pf, EII, perturbation_C)
        end
        @inline function ∂Q∂τyy(p::DruckerPragerCap, τij::$(t){6, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return _flow_component(p, τij[2], τII; P, Pf, EII, perturbation_C)
        end
        @inline function ∂Q∂τzz(p::DruckerPragerCap, τij::$(t){6, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return _flow_component(p, τij[3], τII; P, Pf, EII, perturbation_C)
        end
        # shear components: ∂Q/∂τij = 2Aτ * τij / τII
        @inline function ∂Q∂τyz(p::DruckerPragerCap, τij::$(t){6, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return 2 * _flow_component(p, τij[4], τII; P, Pf, EII, perturbation_C)
        end
        @inline function ∂Q∂τxz(p::DruckerPragerCap, τij::$(t){6, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return 2 * _flow_component(p, τij[5], τII; P, Pf, EII, perturbation_C)
        end
        @inline function ∂Q∂τxy(p::DruckerPragerCap, τij::$(t){6, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return 2 * _flow_component(p, τij[6], τII; P, Pf, EII, perturbation_C)
        end

        # --- 2D (3-component Voigt) ---
        # diagonal components of the physical tensor flow direction
        @inline function ∂Q∂τxx(p::DruckerPragerCap, τij::$(t){3, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return _flow_component(p, τij[1], τII; P, Pf, EII, perturbation_C)
        end
        @inline function ∂Q∂τyy(p::DruckerPragerCap, τij::$(t){3, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return _flow_component(p, τij[2], τII; P, Pf, EII, perturbation_C)
        end
        # shear component: ∂Q/∂τij = 2Aτ * τij / τII
        @inline function ∂Q∂τxy(p::DruckerPragerCap, τij::$(t){3, T}; P = 0.0, Pf = 0.0, EII = 0.0, perturbation_C = 1.0, kwargs...) where {T}
            τII = second_invariant(τij)
            return 2 * _flow_component(p, τij[3], τII; P, Pf, EII, perturbation_C)
        end
    end
end

function show(io::IO, s::DruckerPragerCap)
    return print(io, "DruckerPragerCap(ϕ=$(UnitValue(s.ϕ)), Ψ=$(UnitValue(s.Ψ)), C=$(UnitValue(s.C)), η_vp=$(UnitValue(s.η_vp)), pT=$(UnitValue(s.pT)))")
end
