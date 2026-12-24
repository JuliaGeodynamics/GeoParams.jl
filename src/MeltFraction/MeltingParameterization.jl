module MeltingParam

# If you want to add a new method here, feel free to do so.
# Remember to also export the function name in GeoParams.jl (in addition to here)

using Adapt
using Parameters, LaTeXStrings, Unitful, ForwardDiff, MuladdMacro
using SpecialFunctions: erfc
using ..Units
using GeoParams:
    AbstractMaterialParam, AbstractPhaseDiagramsStruct, AbstractMaterialParamsStruct, _plain, _isnormal
import Base.show, GeoParams.param_info
using ..MaterialParameters: MaterialParamsInfo
using Setfield # allows modifying fields in immutable struct

abstract type AbstractMeltingParam{T} <: AbstractMaterialParam end

export compute_meltfraction,
    compute_meltfraction!, # calculation routines
    compute_meltfraction_ratio,
    compute_dϕdT, # derivative of melt fraction versus
    compute_dϕdT!,
    param_info,
    MeltingParam_Caricchi,
    MeltingParam_Smooth3rdOrder,
    MeltingParam_4thOrder,
    MeltingParam_5thOrder,
    MeltingParam_Quadratic,
    MeltingParam_Assimilation,
    MeltingParam_Volatile,
    MeltingParam_MaficVolatile,
    Vector_MeltingParam,
    SmoothMelting

include("../Computations.jl")

# Parameter checks, called on the new law by the inner constructors so that every way of building
# or copying a law passes through them.

function check_finite(p, names::Vararg{Symbol})
    for name in names
        v = getfield(p, name)
        isfinite(NumValue(v)) ||
            throw(ArgumentError("$(nameof(typeof(p))) requires a finite $name; got $name = $(UnitValue(v))"))
    end
    return nothing
end

function check_solidus_below_liquidus(p)
    check_finite(p, :T_s, :T_l)
    T_s, T_l = p.T_s, p.T_l
    isdimensional(T_s) == isdimensional(T_l) ||
        throw(ArgumentError("$(nameof(typeof(p))) requires T_s and T_l to be both dimensional or both nondimensional; got T_s = $(UnitValue(T_s)), T_l = $(UnitValue(T_l))"))
    NumValue(T_s) < NumValue(T_l) ||
        throw(ArgumentError("$(nameof(typeof(p))) requires a solidus below the liquidus, T_s < T_l; got T_s = $(UnitValue(T_s)), T_l = $(UnitValue(T_l))"))
    return nothing
end

function check_positive(p, name::Symbol, v::GeoUnit)
    check_finite(p, name)
    NumValue(v) > 0 ||
        throw(ArgumentError("$(nameof(typeof(p))) requires $name > 0; got $name = $(UnitValue(v))"))
    return nothing
end

function check_nonzero(p, name::Symbol, v::GeoUnit)
    check_finite(p, name)
    iszero(NumValue(v)) &&
        throw(ArgumentError("$(nameof(typeof(p))) divides by $name and requires $name ≠ 0; got $name = $(UnitValue(v))"))
    return nothing
end

function check_invertible(p, name::Symbol, v::GeoUnit)
    _isnormal(NumValue(v)) ||
        throw(ArgumentError("$(nameof(typeof(p))) requires $name ≥ $(floatmin(_plain(NumValue(v)))), below which 1 / $name overflows; got $name = $(UnitValue(v))"))
    return nothing
end

# `law(Tc, p, T)`, a formula evaluated in precision `Tc`, at the precision of `T`. Parameters stored in
# a wider precision can lose the property that the constructor checked when they are narrowed: for
# example, `T_l - T_s` or `b` becomes zero. If the result is then not finite, the formula is evaluated
# in the stored precision and only its result is narrowed. For laws stored in the precision of `T` the
# test is resolved at compile time.
@inline function evaluate_narrowed(law::F, p::AbstractMeltingParam{S}, T) where {F, S}
    Tc = precision_of(T)
    Tp = promote_type(Tc, precision_of(zero(S)))
    y = law(Tc, p, T)
    (Tp === Tc || _allfinite(y)) && return y
    return Units.widen_precision(Tc, law(Tp, p, Units.widen_precision(Tp, T)))
end

@inline _allfinite(x) = isfinite(x)
@inline _allfinite(x::ForwardDiff.Dual) = _allfinite(ForwardDiff.value(x)) && all(_allfinite, ForwardDiff.partials(x))

# 1 / (1 + exp(θ)) and the magnitude of its derivative with respect to θ. Only exponentials of
# nonpositive numbers appear: exp(θ) overflows for large θ (above 88 in Float32), and the
# derivative, also the one automatic differentiation forms, would then be Inf * 0 = NaN.
@inline function sigmoid_fraction(θ)
    e = exp(θ > 0 ? -θ : θ)
    return (θ > 0 ? e : one(e)) / (1 + e)
end

@inline function sigmoid_slope(θ)
    e = exp(θ > 0 ? -θ : θ)
    return e / (1 + e)^2
end

# ϕ confined to [0, 1]. The plain value is compared because a dual number whose value rounds to 0 or
# 1 must keep its derivative; comparisons of dual numbers, as in `clamp`, break such ties by it.
@inline function confine_fraction(ϕ)
    v = _plain(ϕ)
    return v > 1 ? one(ϕ) : v < 0 ? zero(ϕ) : ϕ
end

# Caricchi  -------------------------------------------------------
"""
    MeltingParam_Caricchi()

Implements the T-dependent melting parameterisation used by Caricchi, Simpson et al. (as for example described in Simpson)
```math
    \\theta = \\frac{a - (T - c)}{b}
```
```math
    \\phi_{melt} = \\frac{1.0}{1.0 + e^\\theta}
```

Note that T is in Kelvin. As default parameters we employ:
```math
b=23K,  a=800K , c=273.15K
```
Which gives a reasonable fit to experimental data of granodioritic composition (Piwinskii and Wyllie, 1968):

With `apply_bounds = true` (the default) ``\\phi_{melt}`` is confined to ``[0, 1]``. The formula never leaves
this range, so `apply_bounds = false` gives the same values.

The constructor throws an `ArgumentError` if `b` is zero or if a parameter is not finite. A negative `b` is
accepted and reverses the curve: ``\\phi_{melt}`` then decreases with temperature.

![MeltParam_Carrichi](./assets/img/MeltingParam_Caricchi.png)

References
====
- Simpson G. (2017) Practical finite element modelling in Earth Sciences Using MATLAB.
"""
@with_kw_noshow struct MeltingParam_Caricchi{T, U} <: AbstractMeltingParam{T}
    a::GeoUnit{T, U} = 800.0K
    b::GeoUnit{T, U} = 23.0K
    c::GeoUnit{T, U} = 273.15K # shift from C to K
    apply_bounds::Bool = true

    function MeltingParam_Caricchi{T, U}(a, b, c, apply_bounds) where {T, U}
        p = new{T, U}(a, b, c, apply_bounds)
        check_finite(p, :a, :c)
        check_nonzero(p, :b, p.b)
        return p
    end
end
MeltingParam_Caricchi(args...) = promote_construct(MeltingParam_Caricchi, args...)

function param_info(s::MeltingParam_Caricchi) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"\phi = {1 \over {1 + \exp( {800-T[^oC] \over 23})}}"
    )
end

# Calculation routines
@inline function fraction_formula(::Type{Tc}, p::MeltingParam_Caricchi, T) where {Tc}
    @unpack_val Tc a, b, c = p
    θ = (a - (T - c)) / b
    ϕ = sigmoid_fraction(θ)
    if p.apply_bounds
        ϕ = confine_fraction(ϕ)
    end
    return ϕ
end

(p::MeltingParam_Caricchi)(; T, kwargs...) = evaluate_narrowed(fraction_formula, p, T)

@inline function slope_formula(::Type{Tc}, p::MeltingParam_Caricchi, T) where {Tc}
    @unpack_val Tc a, b, c = p

    θ = (a - (T - c)) / b
    dϕdT = sigmoid_slope(θ) / b

    ϕ = sigmoid_fraction(θ)
    if p.apply_bounds && (_plain(ϕ) < 0 || _plain(ϕ) > 1)
        dϕdT = zero(dϕdT)
    end

    return dϕdT
end

compute_dϕdT(p::MeltingParam_Caricchi; T, kwargs...) = evaluate_narrowed(slope_formula, p, T)

# Print info
function show(io::IO, g::MeltingParam_Caricchi)
    return print(io, "Caricchi et al. melting parameterization")
end
#-------------------------------------------------------------------------

# Melnik  -------------------------------------------------------
"""
    MeltingParam_Smooth3rdOrder()

Implements the a smooth 3rd order T-dependent melting parameterisation (as used by Melnik and coworkers)
```math
    x = \\frac{T - 273.15}{1000.0}
```
```math
    \\theta = { a + b * x + c * x^2 + d * x^3}
```
```math
    \\phi_{melt} = \\frac{1.0}{1.0 + e^\\theta}
```
Note that T is in Kelvin.

As default parameters we employ:
```math
a=517.9,  b=-1619.0, c=1699.0, d = -597.4
```
which gives a reasonable fit to experimental data for basalt.

Data for rhyolite are:
```math
a=3043.0,  b=-10552.0, c=12204.9, d = -4709.0
```

With `apply_bounds = true` (the default) ``\\phi_{melt}`` is confined to ``[0, 1]``. The formula never leaves
this range, so `apply_bounds = false` gives the same values.

``\\theta`` is capped at 200, which changes ``\\phi_{melt}`` by at most ``e^{-200}``. Where the cap is
active ``\\phi_{melt}`` is constant and `compute_dϕdT` returns 0.

The constructor throws an `ArgumentError` if the temperature scale `Tchar`, by default 1000 K, is zero or if a
parameter is not finite.

![MeltingParam_Smooth3rdOrder](./assets/img/MeltingParam_Melnik.png)
Red: Rhyolite, Blue: Basalt

References
====
"""
@with_kw_noshow struct MeltingParam_Smooth3rdOrder{T, U, U1} <: AbstractMeltingParam{T}
    a::GeoUnit{T, U} = 517.9NoUnits
    b::GeoUnit{T, U} = -1619.0NoUnits
    c::GeoUnit{T, U} = 1699.0NoUnits
    d::GeoUnit{T, U} = -597.4NoUnits
    T0::GeoUnit{T, U1} = 273.15K
    Tchar::GeoUnit{T, U1} = 1000K # normalization
    apply_bounds::Bool = true

    function MeltingParam_Smooth3rdOrder{T, U, U1}(a, b, c, d, T0, Tchar, apply_bounds) where {T, U, U1}
        p = new{T, U, U1}(a, b, c, d, T0, Tchar, apply_bounds)
        check_finite(p, :a, :b, :c, :d, :T0)
        check_nonzero(p, :Tchar, p.Tchar)
        return p
    end
end
MeltingParam_Smooth3rdOrder(args...) = promote_construct(MeltingParam_Smooth3rdOrder, args...)

function param_info(s::MeltingParam_Smooth3rdOrder) # info about the struct
    return MaterialParamsInfo(; Equation = L"\phi = f(T)")
end

# Calculation routines
@inline function fraction_formula(::Type{Tc}, p::MeltingParam_Smooth3rdOrder, T) where {Tc}
    @unpack_val Tc a, b, c, d, Tchar, T0 = p
    x = (T - T0) / Tchar

    θ = min(evalpoly(x, (a, b, c, d)), Tc(200.0))

    ϕ = sigmoid_fraction(θ)
    if p.apply_bounds
        ϕ = confine_fraction(ϕ)
    end
    return ϕ
end

(p::MeltingParam_Smooth3rdOrder)(; T, kwargs...) = evaluate_narrowed(fraction_formula, p, T)

@inline function slope_formula(::Type{Tc}, p::MeltingParam_Smooth3rdOrder, T) where {Tc}
    @unpack_val Tc a, b, c, d, Tchar, T0 = p

    x = (T - T0) / Tchar
    θ_uncapped = evalpoly(x, (a, b, c, d))
    θ = min(θ_uncapped, Tc(200.0))

    # Where the cap is active ϕ is constant. Where the slope underflows to zero, dθ/dT may overflow
    # and must not multiply it.
    slope = sigmoid_slope(θ)
    dϕdT = θ_uncapped > Tc(200.0) || slope <= 0 ? zero(slope) : -slope * (evalpoly(x, (b, 2c, 3d)) / Tchar)

    ϕ = sigmoid_fraction(θ)
    if p.apply_bounds && (_plain(ϕ) < 0 || _plain(ϕ) > 1)
        dϕdT = zero(dϕdT)
    end

    return dϕdT
end

compute_dϕdT(p::MeltingParam_Smooth3rdOrder; T, kwargs...) = evaluate_narrowed(slope_formula, p, T)

# Print info
function show(io::IO, g::MeltingParam_Smooth3rdOrder)
    return print(io, "Smooth 3rd order melting parameterization")
end
#-------------------------------------------------------------------------

# MeltingParam_5thOrder  -------------------------------------------------------
"""
    MeltingParam_5thOrder(a, b, c, d, e, f, T_s, T_l, apply_bounds = true)

Uses a 5th order polynomial to describe the melt fraction `phi` between solidus temperature `T_s` and liquidus temperature `T_l`
```math
    \\phi = a T^5 + b T^4 + c T^3 + d T^2 + e T + f  \\textrm{   for   } T_s ≤ T ≤ T_l
```
With `apply_bounds = true` (the default)
```math
    \\phi = 1  \\textrm{   if   } T>T_l
```
```math
    \\phi = 0  \\textrm{   if   } T<T_s
```
and `compute_dϕdT` is 0 outside ``[T_s, T_l]``. With `apply_bounds = false` the polynomial is used at every
temperature, and ``\\phi`` may leave ``[0, 1]``.

Temperature `T` is in Kelvin. The constructor throws an `ArgumentError` unless `T_s < T_l` and all parameters
are finite.

![MeltingParam_5thOrder](./assets/img/MeltingParam_5thorder.png)

The default values are for a composite liquid-line-of-descent:
- the upper part is for Andesite from: (Blatter, D. L. & Carmichael, I. S. (2001) Hydrous phase equilibria of a Mexican highsilica andesite: a candidate for a mantle origin? Geochim. Cosmochim. Acta 65, 4043–4065
- the lower part is extrapolated to the granitic minimum using the Marxer & Ulmer LLD for Andesite (Marxer, F. & Ulmer, P. (2019) Crystallisation and zircon saturation of calc-alkaline tonalite from the Adamello Batholith at upper crustal conditions: an experimental study. *Contributions Mineral. Petrol.* 174, 84)

!!! warning
    The default fit is not monotone: ``\\phi`` decreases from 0.9070 to 0.9006 between about 1298 K and 1337 K, where `compute_dϕdT` is negative.

!!! warning
    At `Float32` temperatures the rounding error of ``\\phi`` for the default fit reaches 0.006 to 0.009, depending on the
    processor and the units of temperature, and ``\\phi`` may exceed 1 just below ``T_l``. The terms of the polynomial in
    absolute temperature are as large as ``8 \\cdot 10^4`` and cancel to a value between 0 and 1. `Float64` temperatures
    avoid this: the error is then below ``10^{-10}``.

"""
@with_kw_noshow struct MeltingParam_5thOrder{T, U, U1, U2, U3, U4, U5, U6} <:
    AbstractMeltingParam{T}
    a::GeoUnit{T, U1} = 2.083291971482524e-12 / K^5
    b::GeoUnit{T, U2} = -1.239502833666574e-8 / K^4
    c::GeoUnit{T, U3} = 2.938887604687626e-5 / K^3
    d::GeoUnit{T, U4} = -0.034711533077108 / K^2
    e::GeoUnit{T, U5} = 20.425403874539178 / K
    f::GeoUnit{T, U6} = -4.790664658179178e+3 * NoUnits
    T_s::GeoUnit{T, U} = 963.15K
    T_l::GeoUnit{T, U} = 1388.2K
    apply_bounds::Bool = true

    function MeltingParam_5thOrder{T, U, U1, U2, U3, U4, U5, U6}(a, b, c, d, e, f, T_s, T_l, apply_bounds) where {T, U, U1, U2, U3, U4, U5, U6}
        p = new{T, U, U1, U2, U3, U4, U5, U6}(a, b, c, d, e, f, T_s, T_l, apply_bounds)
        check_finite(p, :a, :b, :c, :d, :e, :f)
        check_solidus_below_liquidus(p)
        return p
    end
end
MeltingParam_5thOrder(args...) = promote_construct(MeltingParam_5thOrder, args...)
MeltingParam_5thOrder(a, b, c, d, e, f, T_s, T_l) = MeltingParam_5thOrder(a, b, c, d, e, f, T_s, T_l, true)

function param_info(s::MeltingParam_5thOrder) # info about the struct
    return MaterialParamsInfo(; Equation = L"\phi = aT^5 + bT^4 + cT^3 + dT^2 + eT + f")
end

# Calculation routines
@inline function fraction_formula(::Type{Tc}, p::MeltingParam_5thOrder, T) where {Tc}
    @unpack_val Tc a, b, c, d, e, f, T_s, T_l = p

    coeffs = f, e, d, c, b, a
    ϕ = evalpoly(T, coeffs)
    if p.apply_bounds
        if T < T_s
            ϕ = Tc(0.0)
        elseif T > T_l
            ϕ = Tc(1.0)
        end
    end

    return ϕ
end

(p::MeltingParam_5thOrder)(; T, kwargs...) = evaluate_narrowed(fraction_formula, p, T)

@inline function slope_formula(::Type{Tc}, p::MeltingParam_5thOrder, T) where {Tc}
    @unpack_val Tc a, b, c, d, e, T_s, T_l = p

    coeffs = e, 2 * d, 3 * c, 4 * b, 5 * a
    dϕdT = evalpoly(T, coeffs)

    if p.apply_bounds && (T < T_s || T > T_l)
        dϕdT = Tc(0.0)
    end

    return dϕdT
end

compute_dϕdT(p::MeltingParam_5thOrder; T, kwargs...) = evaluate_narrowed(slope_formula, p, T)

# Print info
function show(io::IO, g::MeltingParam_5thOrder)
    return print(
        io,
        "5th order polynomial melting curve: phi = $(NumValue(g.a)) T^5 + $(NumValue(g.b))T^4 + $(NumValue(g.c))T^3 + $(NumValue(g.d))T^2 + $(NumValue(g.e))T + $(NumValue(g.f))  $(Value(g.T_s)) ≤ T ≤ $(Value(g.T_l))",
    )
end
#-------------------------------------------------------------------------

# MeltingParam_4thOrder  -------------------------------------------------------
"""
    MeltingParam_4thOrder(b, c, d, e, f, T_s, T_l, apply_bounds = true)

Uses a 4th order polynomial to describe the melt fraction `phi` between solidus temperature `T_s` and liquidus temperature `T_l`
```math
    \\phi = b T^4 + c T^3 + d T^2 + e T + f  \\textrm{   for   } T_s ≤ T ≤ T_l
```
With `apply_bounds = true` (the default)
```math
    \\phi = 1  \\textrm{   if   } T>T_l
```
```math
    \\phi = 0  \\textrm{   if   } T<T_s
```
and `compute_dϕdT` is 0 outside ``[T_s, T_l]``. With `apply_bounds = false` the polynomial is used at every
temperature, and ``\\phi`` may leave ``[0, 1]``.

Temperature `T` is in Kelvin. The constructor throws an `ArgumentError` unless `T_s < T_l` and all parameters
are finite.

![MeltingParam_4thOrder](./assets/img/MeltingParam_4thorder.png)

The default values are for Tonalite experiments from Marxer and Ulmer (2019):
- Marxer, F. & Ulmer, P. (2019) Crystallisation and zircon saturation of calc-alkaline tonalite from the Adamello Batholith at upper crustal conditions: an experimental study. *Contributions Mineral. Petrol.* 174, 84

!!! warning
    The default fit gives ``\\phi ≈ 0.0097`` at ``T_s`` and ``\\phi ≈ 0.9978`` at ``T_l``, so with `apply_bounds = true` ``\\phi`` jumps to 0 below ``T_s`` and to 1 above ``T_l``.

!!! warning
    At `Float32` temperatures the rounding error of ``\\phi`` for the default fit reaches 0.001. The terms of the
    polynomial in absolute temperature are as large as ``10^4`` and cancel to a value between 0 and 1. `Float64`
    temperatures avoid this: the error is then below ``10^{-10}``.

"""
@with_kw_noshow struct MeltingParam_4thOrder{T, U, U2, U3, U4, U5, U6} <: AbstractMeltingParam{T}
    b::GeoUnit{T, U2} = -7.594512597174117e-10 / K^4
    c::GeoUnit{T, U3} = 3.469192091489447e-6 / K^3
    d::GeoUnit{T, U4} = -0.00592352980926 / K^2
    e::GeoUnit{T, U5} = 4.482855645604745 / K
    f::GeoUnit{T, U6} = -1.268730161921053e+3 * NoUnits
    T_s::GeoUnit{T, U} = 963.15K
    T_l::GeoUnit{T, U} = 1270.15K
    apply_bounds::Bool = true

    function MeltingParam_4thOrder{T, U, U2, U3, U4, U5, U6}(b, c, d, e, f, T_s, T_l, apply_bounds) where {T, U, U2, U3, U4, U5, U6}
        p = new{T, U, U2, U3, U4, U5, U6}(b, c, d, e, f, T_s, T_l, apply_bounds)
        check_finite(p, :b, :c, :d, :e, :f)
        check_solidus_below_liquidus(p)
        return p
    end
end
MeltingParam_4thOrder(args...) = promote_construct(MeltingParam_4thOrder, args...)
MeltingParam_4thOrder(b, c, d, e, f, T_s, T_l) = MeltingParam_4thOrder(b, c, d, e, f, T_s, T_l, true)

function param_info(s::MeltingParam_4thOrder) # info about the struct
    return MaterialParamsInfo(; Equation = L"\phi = bT^4 + cT^3 + dT^2 + eT + f")
end

# Calculation routines
@inline function fraction_formula(::Type{Tc}, p::MeltingParam_4thOrder, T) where {Tc}
    @unpack_val Tc b, c, d, e, f, T_s, T_l = p

    coeffs = f, e, d, c, b
    ϕ = evalpoly(T, coeffs)
    if p.apply_bounds
        if T < T_s
            ϕ = Tc(0.0)
        elseif T > T_l
            ϕ = Tc(1.0)
        end
    end

    return ϕ
end

(p::MeltingParam_4thOrder)(; T, kwargs...) = evaluate_narrowed(fraction_formula, p, T)

@inline function slope_formula(::Type{Tc}, p::MeltingParam_4thOrder, T) where {Tc}
    @unpack_val Tc b, c, d, e, T_s, T_l = p

    coeffs = e, 2 * d, 3 * c, 4 * b
    dϕdT = evalpoly(T, coeffs)
    if p.apply_bounds && (T < T_s || T > T_l)
        dϕdT = Tc(0.0)
    end
    return dϕdT
end

compute_dϕdT(p::MeltingParam_4thOrder; T, kwargs...) = evaluate_narrowed(slope_formula, p, T)

function compute_dϕdT!(
        dϕdT::AbstractArray, p::MeltingParam_4thOrder; T::AbstractArray, kwargs...
    )
    for i in eachindex(T)
        @inbounds dϕdT[i] = compute_dϕdT(p; T = T[i])
    end

    return nothing
end

# Print info
function show(io::IO, g::MeltingParam_4thOrder)
    return print(
        io,
        "4th order polynomial melting curve: phi = $(NumValue(g.b))T^4 + $(NumValue(g.c))T^3 + $(NumValue(g.d))T^2 + $(NumValue(g.e))T + $(NumValue(g.f))  $(Value(g.T_s)) ≤ T ≤ $(Value(g.T_l))",
    )
end
#-------------------------------------------------------------------------

# MeltingParam_Quadratic  -------------------------------------------------------
"""
    MeltingParam_Quadratic(T_s, T_l, apply_bounds = true)

Quadratic melt fraction parameterisation where melt fraction ``\\phi`` depends only on solidus (``T_s``) and liquidus (``T_l``) temperature:
```math
    \\phi = 1.0 - \\left( \\frac{T_l - T}{T_l - T_s} \\right)^2
```
With `apply_bounds = true` (the default)
```math
    \\phi = 1.0 \\textrm{ if } T>T_l
```
```math
    \\phi = 0.0 \\textrm{ if } T<T_s
```
and `compute_dϕdT` is 0 outside ``[T_s, T_l]``. With `apply_bounds = false` the parabola is used at every
temperature: ``\\phi`` is negative below ``T_s`` and decreases again above ``T_l``.

Temperature `T` is in Kelvin. The constructor throws an `ArgumentError` unless `T_s < T_l` and both are finite.

![MeltingParam_Quadratic](./assets/img/MeltingParam_Quadratic.png)

This was used, among others, in Tierney et al. (2016) Geology

"""
@with_kw_noshow struct MeltingParam_Quadratic{T, U} <: AbstractMeltingParam{T}
    T_s::GeoUnit{T, U} = 963.15K
    T_l::GeoUnit{T, U} = 1273.15K
    apply_bounds::Bool = true

    function MeltingParam_Quadratic{T, U}(T_s, T_l, apply_bounds) where {T, U}
        p = new{T, U}(T_s, T_l, apply_bounds)
        check_solidus_below_liquidus(p)
        return p
    end
end
MeltingParam_Quadratic(args...) = promote_construct(MeltingParam_Quadratic, args...)
MeltingParam_Quadratic(T_s, T_l) = MeltingParam_Quadratic(T_s, T_l, true)

function param_info(s::MeltingParam_Quadratic) # info about the struct
    return MaterialParamsInfo(; Equation = L"\phi = 1.0 - ((T_l - T)/(T_l - T_s))^2")
end

# Calculation routines
@inline function fraction_formula(::Type{Tc}, p::MeltingParam_Quadratic, T) where {Tc}
    @unpack_val Tc T_s, T_l = p

    ϕ = 1 - ((T_l - T) / (T_l - T_s))^2
    if p.apply_bounds
        if T > T_l
            ϕ = Tc(1.0)
        elseif T < T_s
            ϕ = Tc(0.0)
        end
    end
    return ϕ
end

(p::MeltingParam_Quadratic)(; T, kwargs...) = evaluate_narrowed(fraction_formula, p, T)

@inline function slope_formula(::Type{Tc}, p::MeltingParam_Quadratic, T) where {Tc}
    @unpack_val Tc T_s, T_l = p

    # Two divisions: (T_l - T_s)^2 underflows for a narrow interval.
    dϕdT = 2 * ((T_l - T) / (T_l - T_s)) / (T_l - T_s)
    if p.apply_bounds && (T > T_l || T < T_s)
        dϕdT = Tc(0.0)
    end
    return dϕdT
end

compute_dϕdT(p::MeltingParam_Quadratic; T, kwargs...) = evaluate_narrowed(slope_formula, p, T)

# Print info
function show(io::IO, g::MeltingParam_Quadratic)
    return print(
        io,
        "Quadratic melting curve:  ϕ = 1.0 - ((Tₗ-T)/(Tₗ-Tₛ))² with Tₛ=$(Value(g.T_s)), Tₗ=$(Value(g.T_l)) ",
    )
end
#-------------------------------------------------------------------------

# MeltingParam_Assimilation  -------------------------------------------------------
"""
    MeltingParam_Assimilation(T_s, T_l, a, apply_bounds = true)

Melt fraction parameterisation that takes the assimilation of crustal host rocks into account, as used by Tierney et al. (2016) based upon a parameterisation of Spera and Bohrson (2001)

Here, the fraction of molten and assimilated host rocks ``\\phi`` depends on the solidus (``T_s``) and liquidus (``T_l``) temperatures of the rocks, as well as on a parameter ``a=0.005``
```math
    X = \\frac{T - T_s}{T_l - T_s}, \\qquad k = 2 \\ln\\left(1 + \\frac{1}{2a}\\right)
```
```math
    \\phi = a \\left( e^{kX} - 1 \\right) \\textrm{ if } X ≤ 0.5
```
```math
    \\phi = 1 - a \\left( e^{k(1-X)} - 1 \\right)  \\textrm{ if } X > 0.5
```
The choice of ``k`` gives ``\\phi(1 - X) = 1 - \\phi(X)``, so ``\\phi = 0`` at ``T_s``, ``1/2`` at ``X = 1/2`` and ``1`` at ``T_l``, with ``\\phi`` continuous, and ``d\\phi/dT`` continuous between ``T_s`` and ``T_l``, for any ``a > 0``.

With `apply_bounds = true` (the default)
```math
    \\phi = 1.0 \\textrm{ if } T>T_l
```
```math
    \\phi = 0.0 \\textrm{ if } T<T_s
```
and `compute_dϕdT` is 0 outside ``[T_s, T_l]`` and jumps to ``k a / (T_l - T_s)`` at both ends. With
`apply_bounds = false` the two exponentials are used at every temperature: ``\\phi`` is negative below ``T_s`` and
exceeds 1 above ``T_l``.

Temperature `T` is in Kelvin. The constructor throws an `ArgumentError` unless `T_s < T_l` and `a > 0`, all
parameters are finite, and `a` is at least `floatmin` of its number type (2.2e-308 in `Float64`), below which
``1/a`` overflows. For every such `a` the rounding error of ``\\phi`` is a small multiple of ``1 + k`` times the
machine precision.

![MeltingParam_Assimilation](./assets/img/MeltingParam_Assimilation.png)

This was used, among others, in Tierney et al. (2016), who employed as default parameters:
```math
   T_s=973.15, T_l=1173.15, a=0.005
```

References
==========
- Spera, F.J., and Bohrson, W.A., 2001, Energy-Constrained Open-System Magmatic Processes I: General Model and Energy-Constrained Assimilation and Fractional Crystallization (EC- AFC) Formulation: Journal of Petrology, v. 42, p. 999–1018.
- Tierney, C.R., Schmitt, A.K., Lovera, O.M., de Silva, S.L., 2016. Voluminous plutonism during volcanic quiescence revealed by thermochemical modeling of zircon. Geology 44, 683–686. https://doi.org/10.1130/G37968.1

"""
@with_kw_noshow struct MeltingParam_Assimilation{T, U, U1} <: AbstractMeltingParam{T}
    T_s::GeoUnit{T, U} = 973.15K
    T_l::GeoUnit{T, U} = 1173.15K
    a::GeoUnit{T, U1} = 0.005NoUnits
    apply_bounds::Bool = true

    function MeltingParam_Assimilation{T, U, U1}(T_s, T_l, a, apply_bounds) where {T, U, U1}
        p = new{T, U, U1}(T_s, T_l, a, apply_bounds)
        check_solidus_below_liquidus(p)
        check_positive(p, :a, p.a)
        check_invertible(p, :a, p.a)
        return p
    end
end
MeltingParam_Assimilation(args...) = promote_construct(MeltingParam_Assimilation, args...)
MeltingParam_Assimilation(T_s, T_l, a) = MeltingParam_Assimilation(T_s, T_l, a, true)

function param_info(s::MeltingParam_Assimilation) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"\phi = f(T_S,T_l,a) taking crustal assimilation into account."
    )
end

# k = 2 log(1 + 1/(2a)). `log1p` keeps k accurate for large a, where it approaches 1/a; `inv(a) / 2`
# is finite for every normal a, whereas 2a overflows near the largest.
@inline assimilation_rate(a) = 2 * log1p(inv(a) / 2)

# Calculation routines
@inline function fraction_formula(::Type{Tc}, p::MeltingParam_Assimilation, T) where {Tc}
    @unpack_val Tc T_s, T_l, a = p

    X = (T - T_s) / (T_l - T_s)
    k = assimilation_rate(a)

    if X <= 0.5
        ϕ = a * expm1(k * X)
    else
        ϕ = 1 - a * expm1(k * (1 - X))
    end
    if p.apply_bounds
        if T > T_l
            ϕ = Tc(1.0)
        elseif T < T_s
            ϕ = Tc(0.0)
        end
    end
    return ϕ
end

(p::MeltingParam_Assimilation)(; T, kwargs...) = evaluate_narrowed(fraction_formula, p, T)

@inline function slope_formula(::Type{Tc}, p::MeltingParam_Assimilation, T) where {Tc}
    @unpack_val Tc T_s, T_l, a = p

    X = (T - T_s) / (T_l - T_s)
    k = assimilation_rate(a)
    dϕdT = k * a * exp(k * min(X, 1 - X)) / (T_l - T_s)

    if p.apply_bounds && (T > T_l || T < T_s)
        dϕdT = Tc(0.0)
    end
    return dϕdT
end

compute_dϕdT(p::MeltingParam_Assimilation; T, kwargs...) = evaluate_narrowed(slope_formula, p, T)

# Print info
function show(io::IO, g::MeltingParam_Assimilation)
    return print(
        io, "Quadratic melting assimilation parameterisation after Spera & Bohrson (2001)"
    )
end

#-------------------------------------------------------------------------

# MAGEMin Database -------------------------------------------------------
"""
    Vector_MeltingParam(_T)

Stores a vector with melt fraction that can be retrieved by providing an `index`
"""
struct Vector_MeltingParam{_T, V <: AbstractVector} <: AbstractMeltingParam{_T}
    ϕ::V       # melt fraction
end
Adapt.@adapt_structure Vector_MeltingParam
Vector_MeltingParam(ϕ::AbstractVector) = Vector_MeltingParam{eltype(ϕ), typeof(ϕ)}(ϕ)
Vector_MeltingParam(; ϕ = Vector{Float64}()) = Vector_MeltingParam(ϕ)

function param_info(s::Vector_MeltingParam) # info about the struct
    return MaterialParamsInfo(; Equation = L"\phi from a precomputed vector")
end

# Calculation routines
function (g::Vector_MeltingParam)(; index, kwargs...)
    return g.ϕ[index]
end

function compute_dϕdT(g::Vector_MeltingParam; kwargs...)
    return zero(eltype(g.ϕ))
end

# Print info
function show(io::IO, g::Vector_MeltingParam)
    return print(io, "Melt fraction from precomputed vector with $(length(g.ϕ)) entries")
end
#-------------------------------------------------------------------------

# Smooth melting function ------------------------------------------------

"""
    SmoothMelting(; p=MeltingParam_4thOrder(), k_sol=0.2/K,  k_liq=0.2/K)

This smoothens the melting parameterisation ``p`` around the solidus ``T_{sol}`` and liquidus ``T_{liq}``
using a smoothened Heaviside step functions for the solidus:

```math
    H_{sol} =  \\frac{1.0}{1 + \\exp\\left(-2 k_{sol} \\left(T - T_{sol} - \\frac{2}{k_{sol}}\\right)\\right)}
```
and liquidus:
```math
    H_{liq} =  1.0 - \\frac{1.0}{1 + \\exp\\left(-2 k_{liq} \\left(T - T_{liq} + \\frac{2}{k_{liq}}\\right)\\right)}
```
The resulting melt fraction ``\\phi`` is computed from the original melt fraction ``\\phi_0`` (computed using one of the methods above) as:
```math
    \\phi =  \\phi_0(T^*) H_{sol} H_{liq} + 1.0 - H_{liq}
```
Here ``T^*`` is ``T`` confined to ``[T_{sol}, T_{liq}]``, because ``\\phi_0`` leaves ``[0, 1]`` beyond these temperatures. With
``w = 1/(2k)``, or ``(T_{liq} - T_{sol})/2`` if that is smaller,
```math
    T^* = T_{sol} + \\frac{(T - T_{sol} + w_{sol})^2}{4 w_{sol}} \\textrm{   for   } |T - T_{sol}| < w_{sol}
```
and likewise around ``T_{liq}``; between the two zones ``T^* = T``. A ``\\phi_0`` outside ``[0, 1]`` between ``T_{sol}`` and
``T_{liq}`` is set to the nearer bound. Hence ``0 ≤ \\phi ≤ 1`` at every temperature, and ``d\\phi/dT`` is continuous
as long as ``\\phi_0`` itself needs no bound between ``T_{sol}`` and ``T_{liq}``, as with the default laws.

The width of the smoothening zones is controlled by ``k_{sol}, k_{liq}`` (larger values = sharper boundary);
the constructor throws an `ArgumentError` unless both are positive and finite.

This is important, as jumps in the derivative ``dϕ/dT`` can cause numerical instabilities in latent heat computations, which is prevented with this smoothening.

# Example

Smoothening a 4th order parameterisation, with a sharper liquidus than solidus:

```jldoctest
julia> p_s = SmoothMelting(p = MeltingParam_4thOrder(), k_liq = 0.21/K)
4th order polynomial melting curve: phi = -7.594512597174117e-10T^4 + 3.469192091489447e-6T^3 + -0.00592352980926T^2 + 4.482855645604745T + -1268.730161921053  963.15 K ≤ T ≤ 1270.15 K with smooth Heaviside function smoothening using k_sol=0.2 K⁻¹·⁰, k_liq=0.21 K⁻¹·⁰
```

With a Makie backend loaded, [`PlotMeltFraction`](@ref GeoParams.PlotMeltFraction) returns the curve and its
derivative for both the original and the smoothened parameterisation:

```julia
using GLMakie, GeoParams
p = MeltingParam_4thOrder()
T = collect(650.0:1:1050.0) .+ 273.15
T, phi, dϕdT = PlotMeltFraction(p, T = T)
T_s, phi_s, dϕdT_s = PlotMeltFraction(p_s, T = T)
```

The derivative no longer has a jump now:

![MeltingParam_Smooth](./assets/img/MeltingParam_Smooth.png)

"""
struct SmoothMelting{P, T, U} <: AbstractMeltingParam{T}
    p::P
    k_sol::GeoUnit{T, U}
    k_liq::GeoUnit{T, U}

    function SmoothMelting{P, T, U}(p, k_sol, k_liq) where {P, T, U}
        param = new{P, T, U}(p, k_sol, k_liq)
        check_positive(param, :k_sol, param.k_sol)
        check_positive(param, :k_liq, param.k_liq)
        return param
    end
end
SmoothMelting(p::P, k_sol::GeoUnit{T, U}, k_liq::GeoUnit{T, U}) where {P, T, U} =
    SmoothMelting{P, T, U}(p, k_sol, k_liq)

# Set default values:
function SmoothMelting(; p = MeltingParam_4thOrder(), k_sol = 0.2 / K, k_liq = 0.2 / K)
    all(f -> hasfield(typeof(p), f), (:T_s, :T_l, :apply_bounds)) ||
        throw(ArgumentError("SmoothMelting requires a melting parameterization with solidus `T_s`, liquidus `T_l` and `apply_bounds`; got $(nameof(typeof(p)))"))
    k_sol = convert(GeoUnit, k_sol)
    k_liq = convert(GeoUnit, k_liq)
    p = @set p.apply_bounds = false
    return SmoothMelting(p, k_sol, k_liq)
end

SmoothMelting(p::AbstractMeltingParam) = SmoothMelting(; p = p)

# max(x, b) with its kink at x = b replaced by a parabola over |x - b| < w, and its derivative with
# respect to x. The result is never below b.
@inline function smooth_max(x, b, w)
    d = x - b
    return d >= w ? x + zero(b) : d <= -w ? b + zero(x) : b + (d + w)^2 / 4w
end

@inline function smooth_max_slope(x, b, w)
    d = x - b
    return d >= w ? one(d) : d <= -w ? zero(d) : (d + w) / 2w
end

# Temperature at which `SmoothMelting` evaluates its inner law, and its derivative with respect to T.
# It stays in [T_s, T_l] because the inner law leaves [0, 1] beyond them, where the smoothed steps
# still give it weight. The half-widths of the ramps are the decay lengths 1/2k of the steps, capped
# so that the ramps do not overlap.
@inline function confine_temperature(T, T_s, T_l, k_sol, k_liq)
    w_max = (T_l - T_s) / 2
    w_s, w_l = min(1 / 2k_sol, w_max), min(1 / 2k_liq, w_max)
    T_low = smooth_max(T, T_s, w_s)
    T_in = -smooth_max(-T_low, -T_l, w_l)
    return T_in, smooth_max_slope(T, T_s, w_s) * smooth_max_slope(-T_low, -T_l, w_l)
end

# Calculation routines
function (param::SmoothMelting)(; T, kwargs...)
    Tc = precision_of(T)
    @unpack_val Tc k_sol, k_liq = param
    @unpack_val Tc T_s, T_l = param.p

    T_in, _ = confine_temperature(T, T_s, T_l, k_sol, k_liq)
    ϕ = confine_fraction(param.p(; T = T_in, kwargs...))

    H_s = sigmoid_fraction(-2 * k_sol * (T - T_s - (2 / k_sol)))

    H_l = 1 - sigmoid_fraction(-2 * k_liq * (T - T_l + (2 / k_liq)))

    # Apply heaviside smoothening above liquidus & below solidus: ϕ * H_s * H_l + 1 - H_l, in a form
    # that rounding cannot take out of [0, 1]
    ϕ = 1 - H_l * (1 - ϕ * H_s)

    return ϕ
end

function compute_dϕdT(param::SmoothMelting; T, kwargs...)
    Tc = precision_of(T)
    @unpack_val Tc k_sol, k_liq = param

    @unpack_val Tc T_s, T_l = param.p

    # Heaviside functions σ(x) = 1/(1 + exp(-x)) and their derivatives σ' = σ(1 - σ)
    H_s = sigmoid_fraction(-2 * k_sol * (T - T_s - (2 / k_sol)))
    σ_l = sigmoid_fraction(-2 * k_liq * (T - T_l + (2 / k_liq)))
    H_l = 1 - σ_l
    dHs_dT = 2 * k_sol * H_s * (1 - H_s)
    dHl_dT = -2 * k_liq * σ_l * H_l

    # melt fraction & derivative
    T_in, dT_in = confine_temperature(T, T_s, T_l, k_sol, k_liq)
    dϕdT = compute_dϕdT(param.p; T = T_in, kwargs...) * dT_in
    ϕ = param.p(; T = T_in, kwargs...)
    if _plain(ϕ) < 0 || _plain(ϕ) > 1
        ϕ, dϕdT = confine_fraction(ϕ), zero(dϕdT)
    end

    # The derivative of the function
    # ϕ = ϕ(T_in(T))*H_s(T)*H_l(T)  + 1.0 - H_l
    # versus T is
    dϕdT_tot = dϕdT * H_s * H_l + ϕ * dHs_dT * H_l + ϕ * H_s * dHl_dT - dHl_dT

    return dϕdT_tot
end

# Print info
function show(io::IO, g::SmoothMelting)
    param = show(io, g.p)
    return print(
        io,
        " with smooth Heaviside function smoothening using k_sol=$(Value(g.k_sol)), k_liq=$(Value(g.k_liq))",
    )
end
#-------------------------------------------------------------------------

# MeltingParam_Volatile  -------------------------------------------------
"""
    MeltingParam_Volatile(; a_coeffs, b_coeffs, c_coeffs, T0=273K, Tref=1K, Pref=1e6Pa)

Volatile-dependent silicic crystallinity-temperature curve fitted by Scholz et
al. (2023) to rhyolite-MELTS runs, for use in Degruyter & Huber (2014)-type
magma-chamber box models. The crystal fraction follows a complementary error
function whose amplitude `a`, width `b`, and centre `c` depend on the dissolved
water and CO2 contents and pressure:
```math
    \\varepsilon_x = a\\,\\mathrm{erfc}\\!\\big(b\\,(T_C - c)\\big),
    \\qquad \\phi = 1 - \\varepsilon_x
```
with ``T_C = (T - T_0)/T_{ref}`` (numerically °C) and each of ``a, b, c`` a
quadratic polynomial in ``x = 100\\,m_{H_2O}``, ``y = 100\\,m_{CO_2}`` (dissolved
mass fractions, in wt%) and ``z = P/P_{ref}`` (numerically MPa). ``\\varepsilon_x``
is confined to ``[0, 1]``. The returned quantity is the **melt fraction**
``\\phi``; the exsolved-gas fraction ``\\varepsilon_g`` is a solver state and is not
subtracted here.

Dissolved water lowers the center `c` of the curve only up to about 4 wt% at 0 MPa,
4.9 wt% at 200 MPa and 5.8 wt% at 400 MPa (without CO2); more water raises `c` again.

The fit is calibrated only over crystal fractions from 0 up to ~0.5-0.6 (the
"eruptible" range these box models track). `2a` is the crystal fraction at the
cold end of the fit and is not bounded: without CO2 it ranges from 0.07 to 1.04
over 0-1000 MPa and 0-8 wt% H2O. Where `2a < 1`, ``\\phi`` levels off at `1 - 2a`
on cooling instead of reaching 0; where `2a > 1`, the bound sets ``\\phi = 0`` on
the cold tail. Near 1 wt% CO2 and 8 wt% H2O at 0 MPa `a` is slightly negative, and
the bound sets ``\\phi = 1``. `compute_dϕdT` is 0 where a bound applies.

The coefficients are those of the cited reference, and the fit holds only over the
pressures and H2O and CO2 contents of its calibration; no warning is raised outside them.

The dimensionless polynomial coefficients are stored as plain `NTuple`s; only the
reference scales `T0`, `Tref`, `Pref` are `GeoUnit`s, so the parameterisation
nondimensionalizes. Dissolved contents `mH2O`, `mCO2` are dimensionless and pass
through `args`. The constructor throws an `ArgumentError` if `Tref` or `Pref` is zero or not finite.

![MeltingParam_Volatile](./assets/img/MeltingParam_Volatile.png)

# References
- Scholz, K., Townsend, M., Huber, C., Troch, J., Bachmann, O., Coonin, A.N. (2023), Investigating the impact of an exsolved H2O-CO2 phase on magma chamber growth and longevity: A thermomechanical model, G-cubed 24, e2023GC011151, https://doi.org/10.1029/2023GC011151 (Eq. 9-12, silicic crystallinity-temperature curve)
- Degruyter, W., Huber, C. (2014), A model for the eruption frequency of upper crustal silicic magma chambers, EPSL 403, 117-130, https://doi.org/10.1016/j.epsl.2014.06.047
"""
struct MeltingParam_Volatile{T, U1, U2} <: AbstractMeltingParam{T}
    a_coeffs::NTuple{10, T}   # erfc amplitude polynomial in (x, y, z)
    b_coeffs::NTuple{10, T}   # erfc width polynomial
    c_coeffs::NTuple{10, T}   # erfc centre polynomial (°C)
    T0::GeoUnit{T, U1}        # Kelvin -> Celsius reference offset (273 K)
    Tref::GeoUnit{T, U1}      # temperature scale of the fit (1 K)
    Pref::GeoUnit{T, U2}      # pressure scale of the fit (1 MPa)

    function MeltingParam_Volatile(;
            a_coeffs = (0.36, -0.02, -0.06, 8.6e-4, 0.0024, 6.27e-5, 3.57e-5, -0.0026, 0.003, -1.16e-6),
            b_coeffs = (0.0071, 0.0049, 0.0043, -4.08e-5, -7.85e-4, -1.3e-5, 3.97e-6, 6.29e-4, -0.0025, 8.51e-8),
            c_coeffs = (863.09, -36.9, 48.81, -0.17, -1.52, -0.04, -0.04, 4.57, -7.79, 4.65e-4),
            T0 = 273.0K, Tref = 1.0K, Pref = 1.0e6Pa
        )
        T0U = convert(GeoUnit, T0)
        TrefU = convert(GeoUnit, Tref)
        PrefU = convert(GeoUnit, Pref)
        T = typeof(PrefU).types[1]
        U1 = typeof(T0U).types[2]
        U2 = typeof(PrefU).types[2]
        p = new{T, U1, U2}(T.(a_coeffs), T.(b_coeffs), T.(c_coeffs), T0U, TrefU, PrefU)
        check_nonzero(p, :Tref, p.Tref)
        check_nonzero(p, :Pref, p.Pref)
        return p
    end
    MeltingParam_Volatile(a_coeffs, b_coeffs, c_coeffs, T0, Tref, Pref) =
        MeltingParam_Volatile(; a_coeffs, b_coeffs, c_coeffs, T0, Tref, Pref)
end

function param_info(s::MeltingParam_Volatile)
    return MaterialParamsInfo(; Equation = L"\phi = 1 - a\,\mathrm{erfc}(b(T_C - c))")
end

# quadratic in (x, y, z): 1, x, y, z, xy, xz, yz, x², y², z²
@inline function _volatile_poly(k::NTuple{10}, x, y, z)
    return @muladd k[1] +
        x * (k[2] + k[8] * x + k[5] * y + k[6] * z) +
        y * (k[3] + k[9] * y + k[7] * z) +
        z * (k[4] + k[10] * z)
end

@inline function (p::MeltingParam_Volatile)(; T, P = 0.0e0, mH2O = 0.0e0, mCO2 = 0.0e0, kwargs...)
    Tc = precision_of(T)
    P, mH2O, mCO2 = convert_precision(Tc, (P, mH2O, mCO2))
    @unpack_like T Tc T0, Tref, Pref = p
    x = 100 * mH2O            # wt%
    y = 100 * mCO2            # wt%
    z = P / Pref              # ∝ P in MPa
    TC = (T - T0) / Tref      # ∝ T in °C
    a = _volatile_poly(convert_precision(Tc, p.a_coeffs), x, y, z)
    b = _volatile_poly(convert_precision(Tc, p.b_coeffs), x, y, z)
    c = _volatile_poly(convert_precision(Tc, p.c_coeffs), x, y, z)
    εx = a * erfc(b * (TC - c))
    # The amplitude 2a of the fit ranges beyond [0, 1], so the crystal fraction needs both bounds.
    return 1 - clamp(εx, zero(εx), oneunit(εx))
end

@inline function compute_dϕdT(p::MeltingParam_Volatile; T, P = 0.0e0, mH2O = 0.0e0, mCO2 = 0.0e0, kwargs...)
    return ForwardDiff.derivative(t -> p(; T = t, P, mH2O, mCO2), T)
end

function compute_dϕdT!(dϕdT::AbstractArray, p::MeltingParam_Volatile; T::AbstractArray, kwargs...)
    args = (; T, kwargs...)
    return @inbounds for I in eachindex(dϕdT)
        k = keys(args)
        v = getindex.(values(args), I)
        dϕdT[I] = compute_dϕdT(p, (; zip(k, v)...))
    end
end

function show(io::IO, g::MeltingParam_Volatile)
    return print(io, "Volatile-dependent silicic melting (Scholz et al. 2023): ϕ = 1 - a*erfc(b*(T_C - c))")
end
#-------------------------------------------------------------------------
"""
    MeltingParam_MaficVolatile(; a_coeffs, b_coeffs, T0=273K, Tref=1K, Pref=1e6Pa)

Volatile-dependent mafic crystallinity-temperature curve fitted by Scholz et
al. (2023) to rhyolite-MELTS runs, for use in Degruyter & Huber (2014)-type
magma-chamber box models: linear in temperature, `ε_x = a*T_C + b`, with slope
`a` and intercept `b` each a
degree-2 polynomial in `(100*mH2O, 100*mCO2, P/Pref)` — the same polynomial
form as [`MeltingParam_Volatile`](@ref)'s `a`/`b`/`c`, just combined linearly
instead of through `erfc`. `ϕ = 1 - ε_x` (`ε_g` is added by the solver, not
here).

A linear model has no saturation, so `ε_x` leaves `[0,1]` outside a narrow
temperature window, whose width `1/|a|` depends mostly on the water content (at
200 MPa: 1337-1443 K dry, 1221-1436 K at 1 wt% H2O, 1010-1417 K at 2 wt%).
Water lowers the window only up to about 2.5 wt% at this pressure; more water
raises and narrows it again (1246-1421 K at 4 wt%). `compute_meltfraction` clamps
`ε_x` to `[0,1]` there instead of returning it as computed:

- colder than the window, the fit predicts ``\\varepsilon_x > 1``, clamped to
  ``1`` (``\\phi=0``, fully solid);
- hotter than the window, it predicts ``\\varepsilon_x < 0``, clamped to
  ``0`` (``\\phi=1``, fully liquid).

Both clamps are the physically sensible reading, but the value is still an
extrapolation past the fit's calibration, not a measurement — no warning is
raised when this triggers. The coefficients are those of the cited reference, and
the fit holds only over the pressures and H2O and CO2 contents of its calibration.

The constructor throws an `ArgumentError` if `Tref` or `Pref` is zero or not finite.

# References
- Scholz, K., Townsend, M., Huber, C., Troch, J., Bachmann, O., Coonin, A.N. (2023), Investigating the impact of an exsolved H2O-CO2 phase on magma chamber growth and longevity: A thermomechanical model, G-cubed 24, e2023GC011151, https://doi.org/10.1029/2023GC011151 (Eq. 14-16, mafic crystallinity-temperature curve)
- Degruyter, W., Huber, C. (2014), A model for the eruption frequency of upper crustal silicic magma chambers, EPSL 403, 117-130, https://doi.org/10.1016/j.epsl.2014.06.047
"""
struct MeltingParam_MaficVolatile{T, U1, U2} <: AbstractMeltingParam{T}
    a_coeffs::NTuple{10, T}   # linear-slope polynomial in (x, y, z)
    b_coeffs::NTuple{10, T}   # intercept polynomial
    T0::GeoUnit{T, U1}        # Kelvin -> Celsius reference offset (273 K)
    Tref::GeoUnit{T, U1}      # temperature scale of the fit (1 K)
    Pref::GeoUnit{T, U2}      # pressure scale of the fit (1 MPa)

    function MeltingParam_MaficVolatile(;
            a_coeffs = (-0.0106007180771044, 0.00642879427079997, -0.000362698886591479, 6.33762356329763e-6, -0.0000409319695736593, -0.0000020971242285322, 3.66354014084072e-7, -0.00127225661031757, 0.000219802992993448, -1.4241625041626e-9),
            b_coeffs = (12.1982401917454, -7.49690626527448, 0.398381500262876, -0.00632911929609247, 0.0571369994114008, 0.00216190962922558, -0.000409810092770206, 1.48907741502382, -0.251451720536687, 1.36630369630388e-6),
            T0 = 273.0K, Tref = 1.0K, Pref = 1.0e6Pa
        )
        T0U = convert(GeoUnit, T0)
        TrefU = convert(GeoUnit, Tref)
        PrefU = convert(GeoUnit, Pref)
        T = typeof(PrefU).types[1]
        U1 = typeof(T0U).types[2]
        U2 = typeof(PrefU).types[2]
        p = new{T, U1, U2}(T.(a_coeffs), T.(b_coeffs), T0U, TrefU, PrefU)
        check_nonzero(p, :Tref, p.Tref)
        check_nonzero(p, :Pref, p.Pref)
        return p
    end
    MeltingParam_MaficVolatile(a_coeffs, b_coeffs, T0, Tref, Pref) =
        MeltingParam_MaficVolatile(; a_coeffs, b_coeffs, T0, Tref, Pref)
end

function param_info(s::MeltingParam_MaficVolatile)
    return MaterialParamsInfo(; Equation = L"\phi = 1 - (a T_C + b)")
end

@inline function (p::MeltingParam_MaficVolatile)(; T, P = 0.0e0, mH2O = 0.0e0, mCO2 = 0.0e0, kwargs...)
    Tc = precision_of(T)
    P, mH2O, mCO2 = convert_precision(Tc, (P, mH2O, mCO2))
    @unpack_like T Tc T0, Tref, Pref = p
    x = 100 * mH2O            # wt%
    y = 100 * mCO2            # wt%
    z = P / Pref              # ∝ P in MPa
    TC = (T - T0) / Tref      # ∝ T in °C
    a = _volatile_poly(convert_precision(Tc, p.a_coeffs), x, y, z)
    b = _volatile_poly(convert_precision(Tc, p.b_coeffs), x, y, z)
    εx = a * TC + b
    # No natural saturation in a linear fit: clamp to the physically sensible
    # endpoint (fully solid above the fit, fully liquid below it) rather than
    # extrapolate. Directional, unlike a fixed reset to a single endpoint.
    return 1 - clamp(εx, zero(εx), oneunit(εx))
end

@inline function compute_dϕdT(p::MeltingParam_MaficVolatile; T, P = 0.0e0, mH2O = 0.0e0, mCO2 = 0.0e0, kwargs...)
    return ForwardDiff.derivative(t -> p(; T = t, P, mH2O, mCO2), T)
end

function compute_dϕdT!(dϕdT::AbstractArray, p::MeltingParam_MaficVolatile; T::AbstractArray, kwargs...)
    args = (; T, kwargs...)
    return @inbounds for I in eachindex(dϕdT)
        k = keys(args)
        v = getindex.(values(args), I)
        dϕdT[I] = compute_dϕdT(p, (; zip(k, v)...))
    end
end

function show(io::IO, g::MeltingParam_MaficVolatile)
    return print(io, "Volatile-dependent mafic melting (Scholz et al. 2023): ϕ = 1 - (a*T_C + b)")
end
#-------------------------------------------------------------------------

"""
    compute_meltfraction(P,T, p::AbstractPhaseDiagramsStruct)

Computes melt fraction in case we use a phase diagram lookup table. The table should have the column `:meltFrac` specified.
"""
function compute_meltfraction(
        p::AbstractPhaseDiagramsStruct; P::_T, T::_T, kwargs...
    ) where {_T}
    return p.meltFrac.(T, P)
end

compute_meltfraction(p::AbstractPhaseDiagramsStruct, args) = compute_meltfraction(p; args...)
"""
    compute_dϕdT(P,T, p::AbstractPhaseDiagramsStruct)

Computes derivative of melt fraction vs T in case we use a phase diagram lookup table. The table should have the column `:meltFrac` specified.
The derivative is computed by finite differencing.
"""
function compute_dϕdT(p::AbstractPhaseDiagramsStruct; P::_T, T::_T, kwargs...) where {_T}
    dT = (maximum(T) - minimum(T)) * 0.5 * 1.0e-6 + 1.0e-6   # 1e-6 of the average T value
    ϕ1 = p.meltFrac.(T .+ dT, P)
    ϕ0 = p.meltFrac.(T, P)
    dϕdT = (ϕ1 - ϕ0) / dT

    return dϕdT
end

compute_dϕdT(p::AbstractPhaseDiagramsStruct, args) = compute_dϕdT(p; args...)

# """
#     compute_dϕdT!(dϕdT::AbstractArray{<:AbstractFloat}, P::AbstractArray{<:AbstractFloat},T:AbstractArray{<:AbstractFloat}, p::AbstractPhaseDiagramsStruct)

# In-place computation of melt fraction in case we use a phase diagram lookup table. The table should have the column `:meltFrac` specified.
# The derivative is computed by finite differencing.
# """
# function compute_dϕdT!(
#     dϕdT::AbstractArray{_T},
#     p::AbstractPhaseDiagramsStruct;
#     P::AbstractArray{_T},
#     T::AbstractArray{_T},
#     kwargs...,
# ) where {_T}
#     dT = (maximum(T) - minimum(T)) / 2.0 * 1e-6 + 1e-6   # 1e-6 of the average T value
#     ϕ1 = p.meltFrac.(T .+ dT, P)
#     ϕ0 = p.meltFrac.(T, P)
#     dϕdT = (ϕ1 - ϕ0) / dT

#     return nothing
# end

# compute_dϕdT!( ϕ::AbstractArray, p::AbstractPhaseDiagramsStruct, args) = compute_dϕdT!(p; args...)

# fill methods programmatically
for myType in (
        :MeltingParam_Caricchi,
        :MeltingParam_Smooth3rdOrder,
        :MeltingParam_5thOrder,
        :MeltingParam_4thOrder,
        :MeltingParam_Quadratic,
        :MeltingParam_Assimilation,
        :MeltingParam_Volatile,
        :MeltingParam_MaficVolatile,
        :Vector_MeltingParam,
        :SmoothMelting,
    )
    @eval begin
        (p::$(myType))(args) = p(; args...)
        compute_meltfraction(p::$(myType), args) = p(; args...)
        compute_dϕdT(p::$(myType), args) = compute_dϕdT(p; args...)
    end
end

# Computational routines needed for computations with the MaterialParams structure
function compute_meltfraction(s::AbstractMaterialParamsStruct, args)
    if isempty(s.Melting) #in case there is a phase with no melting parametrization
        return zero(precision_of(args)) # return zero if not specified
    else
        return compute_meltfraction(s.Melting[1], args)
    end
end

function compute_dϕdT(s::AbstractMaterialParamsStruct, args)
    if isempty(s.Melting) #in case there is a phase with no melting parametrization
        return zero(precision_of(args)) # return zero if not specified
    else
        return compute_dϕdT(s.Melting[1], args)
    end
end

"""
    ϕ = compute_meltfraction(Phases::AbstractArray{<:Integer}, P::AbstractArray{<:AbstractFloat},T::AbstractArray{<:AbstractFloat}, MatParam::AbstractArray{<:AbstractMaterialParamsStruct})

Computation of melt fraction ϕ for the whole domain and all phases, in case an array with phase properties `MatParam` is provided, along with `P` and `T` arrays.
"""
compute_meltfraction(MatParam, arg, args::Vararg{Any, N}) where {N} =
    clamp(compute_param(compute_meltfraction, MatParam, arg, args...), 0, 1)

"""
    compute_meltfraction(ϕ::AbstractArray{<:AbstractFloat}, Phases::AbstractArray{<:Integer}, P::AbstractArray{<:AbstractFloat},T::AbstractArray{<:AbstractFloat}, MatParam::AbstractArray{<:AbstractMaterialParamsStruct})

In-place computation of melt fraction ϕ for the whole domain and all phases, in case an array with phase properties `MatParam` is provided, along with `P` and `T` arrays.
"""
compute_meltfraction!(args::Vararg{Any, N}) where {N} =
    compute_param!(compute_meltfraction, args...)

"""
    compute_meltfraction(ϕ::AbstractArray{<:AbstractFloat}, PhaseRatios::Union{NTuple{N,T}, SVector{N,T}}, P::AbstractArray{<:AbstractFloat},T::AbstractArray{<:AbstractFloat}, MatParam::AbstractArray{<:AbstractMaterialParamsStruct})

Computation of melt fraction ϕ for the whole domain and all phases, in case an array with phase properties `MatParam` is provided, along with `P` and `T` arrays.
This assumes that the `PhaseRatio` of every point is specified as an Integer in the `PhaseRatios` array, which has one dimension more than the data arrays (and has a phase fraction between 0-1)
"""
compute_meltfraction_ratio(args::Vararg{Any, N}) where {N} =
    compute_param_times_frac(compute_meltfraction, args...)

"""
    ϕ = compute_dϕdT(Phases::AbstractArray{<:Integer}, P::AbstractArray{<:AbstractFloat},T::AbstractArray{<:AbstractFloat}, MatParam::AbstractArray{<:AbstractMaterialParamsStruct})

Computates the derivative of melt fraction ϕ versus temperature `T` for the whole domain and all phases, in case an array with phase properties `MatParam` is provided, along with `P` and `T` arrays.
This is employed in computing latent heat terms in an implicit manner, for example
"""
compute_dϕdT(MatParam, arg, args::Vararg{Any, N}) where {N} = compute_param(compute_dϕdT, MatParam, arg, args...)

"""
    compute_dϕdT!(ϕ::AbstractArray{<:AbstractFloat}, Phases::AbstractArray{<:Integer}, P::AbstractArray{<:AbstractFloat},T::AbstractArray{<:AbstractFloat}, MatParam::AbstractArray{<:AbstractMaterialParamsStruct})

Computes the derivative of melt fraction `ϕ` versus temperature `T`, `\\frac{\\partial \\phi}{\\partial T}` for the whole domain and all phases, in case an array with phase properties `MatParam` is provided, along with `P` and `T` arrays.
This is employed, for example, in computing latent heat terms in an implicit manner.
"""
compute_dϕdT!(args::Vararg{Any, N}) where {N} = compute_param!(compute_dϕdT, args...)

end
