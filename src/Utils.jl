using StaticArrays
using InternedStrings

# Various helper functions (mostly for internal use)

# Finds index in an allocation-free manner
@generated function find_ind(x::NTuple{N, Integer}, k::Integer) where {N}
    return quote
        Base.Cartesian.@nexprs $N i -> x[i] == k && return i
        return 0
    end
end

# Find max element in a tuple
@generated function find_max_tuple(x::NTuple{N, Any}) where {N}
    return quote
        max = x[1]
        Base.Cartesian.@nexprs $N i -> max = (i > 1 && x[i] > max) ? x[i] : max
        return max
    end
end

# Find inner tuple of maximum length
function max_length_tuple(t::NTuple{N, Tuple}) where {N}
    return find_max_tuple(ntuple(x -> length(t[x]), Val(N)))
end

# broadcast getindex() to NamedTuples
"""
    ntuple_idx(args::NamedTuple, I...)

Indexes each array-valued field of the `NamedTuple` `args` at the indices `I`, returning a new
`NamedTuple` with the same keys and the scalar values at that position.
"""
@inline function ntuple_idx(args::NamedTuple, I::Vararg{Integer, N}) where {N}
    k = keys(args)
    v = getindex.(values(args), I...)
    return (; zip(k, v)...)
end

# Element `i` of a keyword argument that may be given per-element or as a single
# value shared by every element.
@inline argument_at(x::Number, i) = x
@inline argument_at(x::Nothing, i) = x
Base.@propagate_inbounds argument_at(x, i) = x[i]

# Index range for an in-place routine whose keyword arguments may each be a scalar
# or an array. Scalars stand in for `dest`, so `eachindex` reports any array whose
# axes do not match it.
@inline _sized(dest, x::Number) = dest
@inline _sized(dest, x::Nothing) = dest
@inline _sized(dest, x) = x
@inline each_argument_index(dest, args::Vararg{Any, N}) where {N} =
    eachindex(dest, map(a -> _sized(dest, a), args)...)

# fast exponential
@inline fastpow(x::Number, n::Integer) = x^n

@inline function fastpow(x::Number, n::AbstractFloat)
    isinteger(n) && return x^Int(n)
    # At zero and at subnormal numbers the derivative of `exp(log(x) * n)` is `0 * Inf`. `_plain`: a dual number
    # of value zero compares by its partials.
    v = _plain(x)
    v >= floatmin(float(v)) || return x^n
    y = exp(log(x) * n)
    # The derivative of `exp(log(x) * n)` is a multiple of `y`, so it is lost where `y` underflows.
    x isa ForwardDiff.Dual && _plain(y) < floatmin(float(v)) && return x^n
    return y
end

@inline function fastpow(x::Quantity, n::AbstractFloat)
    isinteger(n) && return x^Int(n)
    return x^n
end

@inline function pow_check(x::T, n) where {T}
    return if isone(x) || isone(n)
        x
    elseif iszero(n)
        one(T)
    else
        fastpow(x, n)
    end
end

# A dual exponent takes no shortcut: `x^n` has a derivative with respect to `n` at `n = 1` too.
@inline fastpow(x::Number, n::ForwardDiff.Dual) = x^n
@inline pow_check(x, n::ForwardDiff.Dual) = x^n

# The plain value of `x`, without dual-number partials.
@inline _plain(x) = x
@inline _plain(x::ForwardDiff.Dual) = _plain(ForwardDiff.value(x))
# The unit stays, so that quantities in different units still compare.
@inline _plain(x::Quantity{<:ForwardDiff.Dual}) = Quantity(_plain(ustrip(x)), unit(x))

# Nonzero, finite and not subnormal.
@inline _isnormal(x) = (v = abs(_plain(x)); floatmin(v) <= v <= floatmax(v))

@inline function _needs_wider(y, x, factors::Vararg{Any, N}) where {N}
    _wider(precision_of(x)) === precision_of(x) && return false
    (isfinite(y) && (!iszero(y) || iszero(x))) || return true
    # Gradual underflow keeps a value finite and nonzero but drops significant bits.
    return issubnormal(_plain(y)) || issubnormal(_plain(x)) || !all(_isnormal, factors)
end

"""
    retry_wider(f, y, x, factors...)

`y`, unless it left the normal range of the type it was computed in — infinite
from an intermediate that overflowed, zero from one that underflowed, or
subnormal — in which case `f(x)` recomputes it from a wider `x` and the result
is narrowed back to `y`'s type. A subnormal `x`, or any of `factors` outside the
normal range, also triggers the retry: `factors` are intermediates, such as an
Arrhenius term, whose underflow can leave `y` in range but inaccurate.

Creep laws in SI units assemble ordinary strain rates out of factors such as a
prefactor of 1e-55 and a stress raised to `n`, which reaches 1e39, and at low
temperature `exp(-Q/RT)` drops below `floatmin(Float32)`: `Float32` holds the
answer but not the way there. `Float64` is its own widening, so nothing is ever
retried there and the branch is free.
"""
@inline function retry_wider(f::F, y, x, factors::Vararg{Any, N}) where {F, N}
    _needs_wider(y, x, factors...) || return y
    return _narrow_like(y, f(Units.widen_precision(_wider(precision_of(x)), x)))
end

@inline _wider(::Type{Float16}) = Float32
@inline _wider(::Type{Float32}) = Float64
@inline _wider(::Type{T}) where {T} = T

@inline _narrow_like(y, x) = oftype(y, x)

macro pow(ex)
    substitute_walk(ex)
    return esc(:($ex))
end

@inline function substitute_walk(ex::Expr)
    for (i, arg) in enumerate(ex.args)
        new_arg = substitute_walk(arg)
        if !isnothing(new_arg)
            ex.args[i] = new_arg
        end
    end
    return
end
@inline substitute_walk(sym::Symbol) = sym == :(^) ? :(pow_check) : sym
@inline substitute_walk(x) = x

# Tuple iterators
@generated function nreduce(f::F, v::NTuple{N, Any}) where {N, F}
    Base.@_inline_meta
    N == 0 && return :(0.0)
    # Seed the accumulator with `f(v[1])` (not `0.0`) so the result type follows the
    # computation — otherwise a unitless `0.0` can't be added to dimensional (Quantity) results.
    return quote
        val = @inbounds f(v[1])
        Base.Cartesian.@nexprs $(N - 1) i -> val += @inbounds f(v[i + 1])
        return val
    end
end

@generated function nreduce(
        f::F, v::NTuple{N, Any}, id_args::NTuple{N, Integer}, args::NTuple{NT, Any}
    ) where {N, NT, F <: Function}
    Base.@_inline_meta
    N == 0 && return :(0.0)
    return quote
        @inline
        val = @inbounds f(v[1], args[id_args[1]])
        Base.Cartesian.@nexprs $(N - 1) i -> val += @inbounds f(v[i + 1], args[id_args[i + 1]])
        return val
    end
end

@noinline phase_not_found() = throw(ArgumentError("phase not found in MaterialParams"))

@generated function nphase(f::F, phase::Integer, v::NTuple{N, AbstractMaterialParamsStruct}) where {N, F <: Function}
    Base.@_inline_meta
    return quote
        @inline
        Base.Cartesian.@nexprs $N i -> @inbounds v[i].Phase === phase && return f(v[i])
        phase_not_found()
    end
end

@generated function nphase_ratio(f::F, phase_ratio::Union{SVector{N}, NTuple{N}}, v::NTuple{N, AbstractMaterialParamsStruct}) where {N, F}
    Base.@_inline_meta
    N == 0 && return :(throw(ArgumentError("nphase_ratio: no phases given")))
    return quote
        @inline
        # Seed the accumulator with the first term (not `0.0`) so the result type follows
        # the computation rather than being widened to Float64.
        val = @inbounds f(v[1]) * phase_ratio[1]
        Base.Cartesian.@nexprs $(N - 1) i -> val += @inbounds f(v[i + 1]) * phase_ratio[i + 1]
        return val
    end
end

@inline ptr2string(str::String) = intern(str)
@inline ptr2string(str::Ptr{UInt8}) = intern(unsafe_string(str))
@inline ptr2string(::T) where {T} = throw(ArgumentError("Cannot convert $T to string. Hint: input argument must be a `String` or a Ptr{UInt8}."))

# Creates tuple without branching
make_tuple(x) = (x,)
make_tuple(x::Tuple) = x

# Macros
macro print(a1, a2)
    return :($(esc(a1)) === true ? println($(esc(a2))) : nothing)
end

"""
    value_and_partial(f, x::Real) -> (f(x), f'(x))

Evaluates the scalar function `f` and its first derivative at `x` in a single forward-mode
automatic-differentiation pass using `ForwardDiff`.
"""
@inline function value_and_partial(f::F, x::R) where {F, R <: Real}
    T = typeof(ForwardDiff.Tag(f, R))
    df = f(ForwardDiff.Dual{T}(x, one(x)))
    return df.value, ForwardDiff.extract_derivative(T, df)
end

macro extractors(type, field)
    return esc(
        quote
            add_extractor_functions($type, $field)
        end
    )
end

function add_extractor_functions(::Type{_T}, param_field) where {_T}
    fields = fieldnames(_T)
    for f in fields
        fun = Symbol("get_$(string(f))")
        checker = !isdefined(GeoParams, fun)
        @eval GeoParams begin
            $fun(a::$_T) = a.$(f).val
            if $checker
                $fun(a::AbstractMaterialParamsStruct) = isempty(a.$(param_field)) ? 0.0 : $(fun)(a.$(param_field)[1])
                $fun(a::NTuple{N, AbstractMaterialParamsStruct}, phase::Integer) where {N} = nphase($(fun), phase, a)
                $fun(a::NTuple{N, AbstractMaterialParamsStruct}, phase::Union{SVector, Tuple}) where {N} = nphase_ratio($(fun), phase, a)
            end
        end
    end
    return
end

# Called by constructors when the field `name` of the new law `p` is outside its domain.
@noinline function throw_parameter(p, name::Symbol, requirement)
    throw(ArgumentError("$(nameof(typeof(p))) requires $requirement; got $name = $(UnitValue(getfield(p, name)))"))
end

# Throws an `ArgumentError` unless the named fields of the law `p` are finite and positive.
function require_positive(p, names::Vararg{Symbol})
    for name in names
        v = NumValue(getfield(p, name))
        (isfinite(v) && v > 0) || throw_parameter(p, name, "a finite $name > 0")
    end
    return nothing
end

# Throws an `ArgumentError` unless the named fields of the law `p` are finite and not negative.
function require_nonnegative(p, names::Vararg{Symbol})
    for name in names
        v = NumValue(getfield(p, name))
        (isfinite(v) && v >= 0) || throw_parameter(p, name, "a finite $name ≥ 0")
    end
    return nothing
end

# Throws an `ArgumentError` unless the named fields of the law `p` are finite.
function require_finite(p, names::Vararg{Symbol})
    for name in names
        isfinite(NumValue(getfield(p, name))) || throw_parameter(p, name, "a finite $name")
    end
    return nothing
end
