export HerschelBulkley,
    compute_εII!,
    compute_εII,
    compute_τII!,
    compute_τII,
    compute_hb_viscosity_εII,
    compute_hb_viscosity_τII

"""
    HerschelBulkley(; n = 3.0, η0 = 1e24Pa*s, τ0 = 100e6Pa, ηr = 1e20Pa*s, Q = 0K, Tr = 1273K)

A Herschel-Bulkley creep law: a temperature-dependent viscoplastic fluid with a yield stress `τ0`,
"rigid" viscosity `η0`, shear-thinning exponent `n`, and reference viscosity `ηr` at reference
temperature `Tr`, with `Q` the activation energy divided by the gas constant:
```math
    \\tau_{II} = \\tau_0 \\left(1 - e^{-x}\\right) \\left(1 + \\frac{\\eta_T}{\\eta_0} x^{1/n}\\right), \\qquad
    x = \\frac{\\dot{\\varepsilon}_{II}}{\\dot{\\varepsilon}_r}, \\qquad
    \\dot{\\varepsilon}_r = \\frac{\\tau_0}{2\\eta_0}, \\qquad
    \\eta_T = \\eta_r \\exp\\left[Q \\left(\\frac{1}{T} - \\frac{1}{T_r}\\right)\\right].
```
The viscosity ``\\tau_{II} / (2\\dot{\\varepsilon}_{II})`` tends to `η0` as ``\\dot{\\varepsilon}_{II} \\to 0``. The stress
increases strictly with strain rate, and `compute_εII` inverts it by Newton iteration.

The constructor throws an `ArgumentError` unless `n`, `η0`, `τ0`, `ηr` and `Tr` are positive and all parameters are
finite. The invariants ``\\tau_{II}`` and ``\\dot{\\varepsilon}_{II}`` must not be negative.
"""
struct HerschelBulkley{T, U1, U2, U3} <: AbstractCreepLaw{T}
    n::T  # shear thinning exponent
    η0::GeoUnit{T, U1} # "rigid" viscosity
    τ0::GeoUnit{T, U2} # critical stress
    ηr::GeoUnit{T, U1} # reference viscosity at the critical strain rate, which is given by 0.5*τ0/η0 and the critical temperature
    Q::GeoUnit{T, U3} # temperature dependence of ηr, activation energy divided by R, unit is K
    Tr::GeoUnit{T, U3} # reference temperature
    function HerschelBulkley(;
            n = 3.0,
            η0 = 1.0e24Pa * s,
            τ0 = 100.0e6Pa,
            ηr = 1.0e20Pa * s,
            Q = 0.0K,
            Tr = 1273K,
        )
        # Convert to GeoUnits
        η0U = convert(GeoUnit, η0)
        τ0U = convert(GeoUnit, τ0)
        ηrU = convert(GeoUnit, ηr)
        QU = convert(GeoUnit, Q)
        Tr = convert(GeoUnit, Tr)
        # Extract struct types
        T = typeof(η0U).types[1]
        U1 = typeof(η0U).types[2]
        U2 = typeof(τ0U).types[2]
        U3 = typeof(Tr).types[2]
        # Create struct
        law = new{T, U1, U2, U3}(
            n, η0U, τ0U, ηrU, QU, Tr
        )
        (law.n > 0 && isfinite(law.n)) ||
            throw(ArgumentError("HerschelBulkley requires a finite n > 0; got n = $(law.n)"))
        check_positive_parameters(law, :η0, :τ0, :ηr, :Tr)
        check_finite_parameters(law, :Q)
        return law
    end

    function HerschelBulkley(n, η0, τ0, ηr, Q, Tr)
        return HerschelBulkley(; n = n, η0 = η0, τ0 = τ0, ηr = ηr, Q = Q, Tr = Tr)
    end
end

@inline function compute_εII(a::HerschelBulkley, TauII; T = one(precision(a)), kwargs...)
    return compute_hb_εII(a, TauII; T)
end

@inline function compute_εII(a::HerschelBulkley, TauII::Quantity; T = 1K, kwargs...)
    return compute_hb_εII(a, TauII; T)
end

@inline dεII_dτII(a::HerschelBulkley, TauII; T = one(precision(a)), kwargs...) = value_and_partial(τ -> compute_εII(a, τ; T), TauII)[2]
@inline dτII_dεII(a::HerschelBulkley, EpsII; T = one(precision(a)), kwargs...) = value_and_partial(ε -> compute_τII(a, ε; T), EpsII)[2]
@inline dεII_dτII(a::HerschelBulkley, TauII::Quantity; T = 1K, kwargs...) = derivative_with_units(τ -> compute_εII(a, τ; T), TauII)
@inline dτII_dεII(a::HerschelBulkley, EpsII::Quantity; T = 1K, kwargs...) = derivative_with_units(ε -> compute_τII(a, ε; T), EpsII)

"""
    compute_εII!(EpsII::AbstractArray{_T, N}, a::HerschelBulkley, TauII::AbstractArray; T = one(_T), kwargs...)

In-place function for the second invariant of the strain rate for Herschel-Bulkley rheology.

`T` may be a scalar, applied to every element, or an array indexed alongside `TauII`.
"""
function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::HerschelBulkley,
        TauII::AbstractArray;
        T = one(_T),
        kwargs...,
    ) where {_T, N}
    for i in each_argument_index(EpsII, TauII, T)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]); T = argument_at(T, i))
    end

    return nothing
end

"""
    compute_τII(a::HerschelBulkley, EpsII; T = one(precision(a)), kwargs...)

"""
@inline compute_τII(a::HerschelBulkley, EpsII; T = one(precision(a)), kwargs...) = compute_hb_τII(a, EpsII; T)
@inline compute_τII(a::HerschelBulkley, EpsII::Quantity; T = 1K, kwargs...) = compute_hb_τII(a, EpsII; T)

"""
    compute_τII!(TauII::AbstractArray{_T, N}, a::HerschelBulkley, EpsII::AbstractArray; T = one(_T), kwargs...)

In-place function for the second invariant of the stress for Herschel-Bulkley rheology.

`T` may be a scalar, applied to every element, or an array indexed alongside `EpsII`.
"""
function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::HerschelBulkley,
        EpsII::AbstractArray;
        T = one(_T),
        kwargs...,
    ) where {_T, N}
    for i in each_argument_index(TauII, EpsII, T)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]); T = argument_at(T, i))
    end

    return nothing
end


# Temperature in the unit of `Tr`, and a plain number if the state `x` is one
@inline hb_temperature(v::HerschelBulkley, x, T) = T
@inline hb_temperature(v::HerschelBulkley, x, T::Quantity) = ustrip(uconvert(v.Tr.unit, T))
@inline hb_temperature(v::HerschelBulkley, x::Quantity, T::Quantity) = uconvert(v.Tr.unit, T)

# Parameters in the precision and units of the state `x`: η0, τ0, the strain rate εr = τ0 / 2η0 at which
# the Bingham yield stress is reached, the logarithm of ηT / η0, which stays in range where ηT overflows
# at low temperature, and n
@inline function hb_parameters(v::HerschelBulkley, x, T)
    Tc = precision_of(x)
    T = hb_temperature(v, x, convert_precision(Tc, T))
    @unpack_like x Tc η0, τ0, ηr, Q, Tr = v
    lnη = log(uconvert(NoUnits, ηr / η0)) + uconvert(NoUnits, Q * (1 / T - 1 / Tr))
    return η0, τ0, τ0 / (2 * η0), lnη, convert_precision(Tc, v.n)
end

# τII / τ0 at x = εII / εr > 0, where (ηT / η0) x^(1/n) = exp(lnη + log(x) / n)
@inline hb_stress_ratio(x, lnη, n) = -expm1(-x) * (1 + exp(lnη + log(x) / n))

@inline function compute_hb_τII(v::HerschelBulkley, εII; T)
    _, τ0, εr, lnη, n = hb_parameters(v, εII, T)
    x = uconvert(NoUnits, εII / εr)
    iszero(_plain(x)) && return τ0 * x   # the limit 2η0 εII
    return τ0 * hb_stress_ratio(x, lnη, n)
end

"""
    compute_hb_viscosity_εII(a::HerschelBulkley, EpsII; T = one(precision(a)), kwargs...)

function to compute the viscosity if EpsII is given
"""
@inline function compute_hb_viscosity_εII(v::HerschelBulkley, εII; T = one(precision(v)), kwargs...)
    η0, _, εr, lnη, n = hb_parameters(v, εII, T)
    x = uconvert(NoUnits, εII / εr)
    iszero(_plain(x)) && return η0 * one(x)   # the limit x → 0
    return η0 * (hb_stress_ratio(x, lnη, n) / x)
end

"""
    compute_hb_viscosity_τII(a::HerschelBulkley, TauII; T = one(precision(a)), kwargs...)

function to compute the viscosity if TauII is given
"""
@inline function compute_hb_viscosity_τII(v::HerschelBulkley, τII; T = one(precision(v)), kwargs...)
    return compute_hb_viscosity_εII(v, compute_hb_εII(v, τII; T); T)
end

# Newton steps on the derivatives of the root x only, for nested Duals up to second order; its value stays
@inline hb_correct_partials(f::F, x) where {F} = x
@inline function hb_correct_partials(f::F, x::ForwardDiff.Dual) where {F}
    for _ in 1:2
        y, dydx = value_and_partial(f, x)
        x -= (y - _plain(y)) / dydx
    end
    return x
end

"""
    compute_hb_εII(a::HerschelBulkley, TauII; T = one(precision(a)), kwargs...)

Strain rate for a given stress, by Newton iteration.
"""
@inline function compute_hb_εII(v::HerschelBulkley, τII; T = one(precision(v)), kwargs...)
    _, τ0, εr, lnη, n = hb_parameters(v, τII, T)
    Tc = precision_of(τII)

    # Solved for x = εII / εr, in which every term is O(1): in εII the Newton derivatives
    # reach 1e42 for laboratory parameters and overflow Float32. The ratios are unitless,
    # so ForwardDiff never sees Quantity{Dual} types.
    τ̃ = uconvert(NoUnits, τII / τ0)
    # the Newton derivative is 0 * Inf at x = 0; below yield ε ≈ τII / 2η0, exact at zero
    iszero(_plain(τ̃)) && return τ̃ * εr
    fres(x) = hb_stress_ratio(x, lnη, n) - τ̃

    # Initial guess. For x < 1, τ̃ ≈ x + (ηT / η0) x^(1 + 1/n): the root is near the smaller of the roots of
    # τ̃ = x, where η ≈ η0, and of τ̃ = (ηT / η0) x^(1 + 1/n), whose logarithm is lnx.
    # Above yield and for x > 1, τ̃ ≈ 1 + (ηT / η0) x^(1/n); the offset 1 keeps the guess next to the yield
    # stress away from x = 0, where the residual is singular.
    lnτ̃ = log(τ̃)
    lnx = (lnτ̃ - lnη) * n / (n + 1)
    x = if _plain(lnx) < min(0, _plain(lnτ̃))
        exp(lnx)
    elseif _plain(τ̃) <= 1
        τ̃ * one(lnη)
    else
        1 + exp((log(τ̃ - 1) - lnη) * n)
    end
    # below the normal range the residual loses its digits, and the guess, exact as x → 0, is the root
    _plain(x) < floatmin(Tc) && return x * εr

    # √eps is the step whose quadratic convergence puts the answer at the last bits. On the plateau next to
    # the yield stress dfdx is so small that the rounding of f alone gives larger steps; there a residual of
    # a few eps is all that x can attain, and the iteration stops when it no longer decreases.
    tol = sqrt(eps(Tc))
    noise = 4 * eps(Tc) * _plain(τ̃)
    xbest, best = x, oftype(noise, Inf)
    it_max = 100
    for _ in 1:it_max
        f, dfdx = value_and_partial(fres, x)
        Δx = f / dfdx
        if abs(_plain(f)) <= noise && !(abs(_plain(Δx)) < tol * _plain(x))
            abs(_plain(f)) < best || return hb_correct_partials(fres, xbest) * εr
            xbest, best = x, abs(_plain(f))
        end
        x -= Δx
        if abs(Δx) < tol * abs(x)
            # one more step: the derivatives carried by a Dual x converge one iteration
            # behind its value
            f, dfdx = value_and_partial(fres, x)
            Δx = f / dfdx
            abs(_plain(Δx)) < tol * _plain(x) || return hb_correct_partials(fres, x) * εr
            return (x - Δx) * εr
        end
    end
    return error("compute_hb_εII: iterations did not converge")
end

# print info
function show(io::IO, g::HerschelBulkley)
    return print(
        io,
        "Hershel Bulkley viscosity: η0=$(Value(g.η0)), τ0=$(Value(g.τ0)), ηr=$(Value(g.ηr)), n=$(g.n), Q=$(Value(g.Q)), Tr=$(Value(g.Tr))",
    )
end
