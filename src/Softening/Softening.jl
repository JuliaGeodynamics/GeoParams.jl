"""
    AbstractSoftening <: AbstractMaterialParam

Supertype of strain-softening laws that reduce a material parameter (e.g. cohesion or friction
angle) as a function of accumulated strain. Concrete subtypes are callable as `(s)(strain, value)`
and return the softened value. See [`LinearSoftening`](@ref), [`NonLinearSoftening`](@ref),
[`DecaySoftening`](@ref), and [`NoSoftening`](@ref).
"""
abstract type AbstractSoftening <: AbstractMaterialParam end
abstract type AbstractNoSoftening <: AbstractMaterialParam end

"""
    NoSoftening()

Softening law that applies no softening: calling it returns the input value unchanged. This is the
default for material parameters that do not soften.
"""
struct NoSoftening <: AbstractSoftening end

@inline (softening::NoSoftening)(::Any, max_value, ::Vararg{Any, N}) where {N} = max_value

"""
    LinearSoftening(min_value, max_value, lo, hi)
    LinearSoftening(min_max_values::NTuple{2}, lo_hi::NTuple{2})

Softening law that ramps a parameter linearly from `max_value` to `min_value` as the softening
variable increases from `lo` to `hi`, holding the end values constant outside `[lo, hi]`. With `lo == hi` it
steps from `max_value` to `min_value` there. The call `(s)(x, value)` ramps down from `value`.

The constructor throws an `ArgumentError` unless all four values are finite and `lo ≤ hi`.
"""
struct LinearSoftening{T1, T2, T3} <: AbstractSoftening
    min_value::T2
    max_value::T2
    lo::T1
    hi::T1
    slope::T3

    function LinearSoftening(min_value::T1, max_value::T1, lo::T2, hi::T2, slope::T3) where {T1, T2, T3}
        hi_GU = convert(GeoUnit, hi)
        lo_GU = convert(GeoUnit, lo)
        max_value_GU = convert(GeoUnit, max_value)
        min_value_GU = convert(GeoUnit, min_value)
        slope_GU = convert(GeoUnit, slope)

        s = new{typeof(hi_GU), typeof(max_value_GU), typeof(slope_GU)}(
            min_value_GU, max_value_GU, lo_GU, hi_GU, slope_GU
        )
        require_finite(s, :min_value, :max_value, :lo, :hi)
        NumValue(s.lo) <= NumValue(s.hi) || throw_parameter(s, :lo, "lo ≤ hi = $(UnitValue(s.hi))")
        return s
    end
end

function LinearSoftening(min_value::T1, max_value::T1, lo::T2, hi::T2) where {T1, T2}
    # keep units here, so that the stored slope is consistently rescaled by nondimensionalize
    slope = (max_value - min_value) / (hi - lo)
    return LinearSoftening(min_value, max_value, lo, hi, slope)
end

# Values of different number types or units, such as `LinearSoftening(0, 1.0e6, 0, 1)`
function LinearSoftening(min_value, max_value, lo, hi)
    return LinearSoftening(promote(min_value, max_value), promote(lo, hi))
end

LinearSoftening(min_max_values::NTuple{2, T1}, lo_hi::NTuple{2, T2}) where {T1, T2} = LinearSoftening(min_max_values..., lo_hi...)

@inline function (softening::LinearSoftening)(softening_var, max_value)
    Tc = precision_of(softening_var)
    # every branch must return the same type, so the softened parameter joins
    # the evaluation precision before any of them is taken
    max_value = convert_precision(Tc, max_value)

    @unpack_val Tc lo, hi, min_value = softening

    softening_var ≥ hi && return min_value
    softening_var ≤ lo && return max_value

    # compute the slope on the fly from the current (consistently scaled) values,
    # so that the result remains correct after nondimensionalization and for lo/hi ≠ (0, 1)
    slope = (max_value - min_value) / (hi - lo)
    return @muladd (hi - softening_var) * slope + min_value
end

## Non linear softening
# (Duretz et al 2021; https://agupubs.onlinelibrary.wiley.com/doi/pdfdirect/10.1029/2021GC009675)
using SpecialFunctions

"""
    NonLinearSoftening(; ξ₀=0, Δ=0, μ=1, σ=0.5)

Nonlinear softening law of Duretz et al. (2021), where the parameter follows a complementary error
function of the softening variable: `ξ₀ - 0.5Δ·erfc(-(x-μ)/σ)`, with maximum value `ξ₀`, softening
amplitude `Δ`, mean `μ`, and standard deviation `σ`.

The constructor throws an `ArgumentError` unless all four are finite and `σ` is positive.
"""
@with_kw_noshow struct NonLinearSoftening{T, U1, U2} <: AbstractSoftening
    ξ₀::GeoUnit{T, U1} = 0.0NoUnits # maximum value
    Δ::GeoUnit{T, U1} = 0.0NoUnits # amplitude of the softening (i.e. minimum value)
    μ::GeoUnit{T, U2} = 1.0NoUnits # mean of the softening
    σ::GeoUnit{T, U2} = 0.5NoUnits # standard deviation of the softening

    function NonLinearSoftening{T, U1, U2}(ξ₀, Δ, μ, σ) where {T, U1, U2}
        s = new{T, U1, U2}(ξ₀, Δ, μ, σ)
        require_finite(s, :ξ₀, :Δ, :μ)
        require_positive(s, :σ)
        return s
    end
end

# restrict the positional constructors to the field count and route them through the
# keyword constructor, so that partial positional input does not recurse infinitely
NonLinearSoftening(ξ₀, Δ) = NonLinearSoftening(; ξ₀ = ξ₀, Δ = Δ)
function NonLinearSoftening(args::Vararg{Any, 4})
    ξ₀, Δ, μ, σ = convert.(GeoUnit, promote(args...))
    return NonLinearSoftening(; ξ₀ = ξ₀, Δ = Δ, μ = μ, σ = σ)
end

@inline function (softening::NonLinearSoftening)(softening_var, ::Vararg{Any, N}) where {N}
    Tc = precision_of(softening_var)
    @unpack_val Tc ξ₀, Δ, μ, σ = softening
    return ξ₀ - Δ * erfc(- (softening_var - μ) / σ) / 2
end

# Non linear softening from Taras
"""
    DecaySoftening(; εref=1e-13, n=0.1)

Softening law that decays a parameter as `max_value / (x/εref + 1)^n`, where `x` is the softening
variable, `εref` a reference value, and `n` the decay exponent, which is `n ≥ 0` for a value that decays.

The constructor throws an `ArgumentError` unless `εref` is finite and positive and `n` is finite. The call throws a
`DomainError` for `x < -εref` if `n` is not an integer; accumulated strain is not negative.
"""
@with_kw_noshow struct DecaySoftening{T, U1, U2} <: AbstractSoftening
    εref::GeoUnit{T, U1} = 1.0e-13
    n::GeoUnit{T, U2} = 0.1

    function DecaySoftening{T, U1, U2}(εref, n) where {T, U1, U2}
        s = new{T, U1, U2}(εref, n)
        require_positive(s, :εref)
        require_finite(s, :n)
        return s
    end
end

function DecaySoftening(args::Vararg{Any, 2})
    εref, n = convert.(GeoUnit, promote(args...))
    return DecaySoftening(; εref = εref, n = n)
end

@inline function (softening::DecaySoftening)(softening_var, max_value)
    Tc = precision_of(softening_var)
    max_value = convert_precision(Tc, max_value)
    @unpack_val Tc εref, n = softening

    return @pow max_value * inv((softening_var / εref + 1)^n)
end
