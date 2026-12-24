using UnPack
export @unpack_val, @unpack_units, @unpack_like
export precision_of, convert_precision

"""
    precision_of(x)

Scalar type in which a calculation seeded by `x` should be evaluated. Units are
stripped and arrays and tuples report their element type.

A float selects its own type, and a dual number the type of the value it carries.
Anything else, such as an integer, expresses no precision preference and selects
`Float64`, which leaves the stored parameters alone and lets ordinary promotion
carry the result back into the caller's type. Parameters are only ever converted to
the plain float type, never into a tracked number, so constants stay off the AD tape.
"""
@inline precision_of(x) = _precision_of(ustrip(x))
@inline precision_of(x::AbstractArray) = precision_of(zero(eltype(x)))
@inline precision_of(x::Tuple) = _promote_precision(Union{}, x...)

"""
    precision_of(args::NamedTuple)

Evaluation precision for a law whose value does not depend on any particular
argument, taken from the arguments the caller supplied. The float arguments
promote together; arguments expressing no precision preference are skipped, and
with none left the result is `Float64`.
"""
@inline precision_of(args::NamedTuple) = _promote_precision(Union{}, values(args)...)

@inline _promote_precision(::Type{T}) where {T} = T
@inline _promote_precision(::Type{Union{}}) = Float64
@inline _promote_precision(::Type{T}, x, rest...) where {T} =
    _promote_precision(_prefer(T, x), rest...)

@inline _prefer(::Type{T}, v::AbstractFloat) where {T} = promote_type(T, typeof(v))
@inline _prefer(::Type{T}, v::Quantity) where {T} = _prefer(T, ustrip(v))
@inline _prefer(::Type{T}, d::Dual) where {T} = _prefer(T, value(d))
@inline _prefer(::Type{T}, ::Any) where {T} = T

@inline _precision_of(::T) where {T <: AbstractFloat} = T
@inline _precision_of(::Any) = Float64
# A dual number is differentiated at the precision of the value it carries.
@inline _precision_of(d::Dual) = _precision_of(value(d))

"""
    convert_precision(T, x)

Convert `x` to evaluation type `T`, retaining units. Only plain real numbers are
converted: arrays, and numbers such as dual numbers that carry more than a value,
pass through so that they keep promoting the result to their own type.
"""
@inline convert_precision(::Type{T}, x) where {T} = x
@inline convert_precision(::Type{T}, x::AbstractFloat) where {T} = convert(T, x)
@inline convert_precision(::Type{T}, x::Integer) where {T} = convert(T, x)
@inline convert_precision(::Type{T}, x::Quantity) where {T} =
    convert_precision(_numtype(T), ustrip(x)) * unit(x)
@inline convert_precision(::Type{T}, x::Tuple) where {T} =
    map(y -> convert_precision(T, y), x)
# A separate method for flat tuples keeps nested tuples (coefficient tables) inferable:
# Julia 1.10 widens the self-recursive `Tuple` method above to `Any` and allocates.
@inline convert_precision(::Type{T}, x::Tuple{Vararg{Union{AbstractFloat, Integer}}}) where {T} =
    map(y -> convert(T, y), x)

# A unitful eltype, as of an in-place destination, selects its numeric type.
@inline _numtype(::Type{<:Quantity{T}}) where {T} = T
@inline _numtype(::Type{T}) where {T} = T

# `convert_precision`, except that a dual number widens its value and partials too.
@inline widen_precision(::Type{W}, x) where {W} = convert_precision(W, x)
@inline widen_precision(::Type{W}, x::Dual{T, V, N}) where {W, T, V, N} =
    convert(Dual{T, typeof(widen_precision(W, zero(V))), N}, x)

# Element-wise conversion of a `GeoUnit` payload, which may be an array.
@inline _val_precision(::Type{T}, v::Number) where {T} = convert(T, v)
# A dual parameter keeps its partials, so laws can be differentiated with respect to it.
@inline _val_precision(::Type{T}, v::Dual) where {T <: AbstractFloat} = widen_precision(T, v)
@inline _val_precision(::Type{T}, v) where {T} = T.(v)
@inline _val_precision(::Type{T}, v::AbstractArray{T}) where {T} = v

# Builds the body shared by all the macro forms. `withunits` multiplies the
# value back by its unit: `true`, `false`, or an expression whose value carries
# units exactly when the result should. `T` is `nothing` for the untyped forms.
function _unpack_geounit(args, withunits, T)
    args.head != :(=) && error("Expression needs to be of form `a, b = c`")
    items, suitecase = args.args
    items = isa(items, Symbol) ? [items] : items.args
    suitecase_instance = gensym()

    kd = map(items) do key
        field = :($UnPack.unpack($suitecase_instance, Val{$(Expr(:quote, key))}()))
        val = T === nothing ? :($field.val) : :($_val_precision($T, $field.val))
        rhs = withunits === true ? :($val .* $field.unit) :
            withunits === false ? val :
            :($withunits isa $Quantity ? $val .* $field.unit : $val)
        return :($key = $rhs)
    end

    return quote
        local $suitecase_instance = $suitecase # handles if suitecase is an expression
        $(Expr(:block, kd...))
        $suitecase_instance # return RHS of `=` as standard in Julia
    end
end

"""
    @unpack_val ρ, α = r
    @unpack_val T ρ, α = r

Unpack the numerical values of `GeoUnit` fields, without their units. All
requested variables must be `GeoUnit`s.

The second form converts each value to evaluation type `T`, so a formula runs in
the precision of its solver state rather than that of the stored parameters.

This is a modification of the `@unpack` macro from `UnPack.jl`, which retrieves
the full variables.

# Example
```jldoctest
julia> struct Density{T}
        ρ::GeoUnit{T}
        α::GeoUnit{T}
       end

julia> r = Density(GeoUnit(100kg/m^3),GeoUnit(4e-5/K));

julia> @unpack_val ρ,α = r
Density{Float64}(100.0, 4.0e-5)

julia> α
4.0e-5

julia> @unpack_val Float32 ρ,α = r
Density{Float64}(100.0, 4.0e-5)

julia> α
4.0f-5
```
"""
macro unpack_val(args)
    return esc(_unpack_geounit(args, false, nothing))
end

macro unpack_val(T, args)
    return esc(_unpack_geounit(args, false, T))
end

"""
    @unpack_units ρ, α = r
    @unpack_units T ρ, α = r

Unpack `GeoUnit` fields as `Quantity`s, retaining their units. All requested
variables must be `GeoUnit`s.

The second form gives each quantity numerical type `T`.

# Example
```jldoctest
julia> struct Density{T}
        ρ::GeoUnit{T}
        α::GeoUnit{T}
       end

julia> r = Density(GeoUnit(100kg/m^3),GeoUnit(4e-5/K));

julia> @unpack_units ρ,α = r
Density{Float64}(100.0, 4.0e-5)

julia> α
4.0e-5 K⁻¹·⁰
```
"""
macro unpack_units(args)
    return esc(_unpack_geounit(args, true, nothing))
end

macro unpack_units(T, args)
    return esc(_unpack_geounit(args, true, T))
end

"""
    @unpack_like x T ρ, α = r

`@unpack_units T ρ, α = r` if `x` is a `Quantity`, otherwise `@unpack_val T ρ, α = r`:
parameters follow the units, or lack of them, of the state `x` they are combined
with. The choice depends only on the type of `x`, so it costs nothing at run time.
"""
macro unpack_like(x, T, args)
    return esc(_unpack_geounit(args, x, T))
end
