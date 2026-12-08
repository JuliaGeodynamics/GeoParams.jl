"""
    AbstractUnitBackend

Supertype for the unit libraries `GeoParamsQuantities` can store inside a [`GeoUnit`](@ref).

A backend supplies the operations below for its own quantity and unit types. The core code
is written against those operations alone, so it never names a unit library directly. The
backend of a value is recoverable from its type, which is why `GeoUnit{T, U}` needs no extra
type parameter: `U` already identifies the backend.

Implementing a backend means adding methods to, at minimum:

  - [`_isquantity`](@ref), [`_isunit`](@ref), [`_isdimensionless`](@ref)
  - [`_unit`](@ref), [`_ustrip`](@ref), [`_upreferred`](@ref)
  - [`_make_value`](@ref), [`_convert_unit`](@ref)
  - [`_unit_for_dimensions`](@ref), [`_expanded_value`](@ref)
  - [`_dimension_powers`](@ref)
  - [`_stored_unit`](@ref)

and invoking [`@backend_methods`](@ref) with the backend's quantity and unit types, which
generates the methods that have to dispatch on those types directly.
"""
abstract type AbstractUnitBackend end

"""
    UnitfulBackend()

The Unitful backend. This is the default: it ships with `GeoParamsQuantities`, owns the
exported unit constants (`km`, `MPa`, ...), and is what [`GEO_units`](@ref) and
[`SI_units`](@ref) use when no backend is given.
"""
struct UnitfulBackend <: AbstractUnitBackend end

"""
    _isquantity(x) -> Bool

Whether `x` carries units, i.e. is a quantity of some backend rather than a bare number.
This decides the `isdimensional` flag when a `GeoUnit` is constructed.
"""
@inline _isquantity(value) = value isa Unitful.Quantity

"""
    _isunit(x) -> Bool

Whether `x` is a unit (or a quantity), as opposed to a bare number. Unlike
[`_isquantity`](@ref) this also accepts a standalone unit such as `km`.
"""
@inline _isunit(value) = value isa Union{Unitful.Quantity, Unitful.Units}

"""
    _isdimensionless(x) -> Bool

Whether `x` has no physical dimensions.
"""
@inline _isdimensionless(value) = Unitful.dimension(value) == Unitful.NoDims

"""
    _unit(x)

The unit of `x`, or the backend's dimensionless unit when `x` is a bare number.
"""
@inline _unit(value) = Unitful.unit(value)

"""
    _ustrip(x)

The numeric value of `x` with its unit removed.
"""
@inline _ustrip(value) = Unitful.ustrip(value)

"""
    _upreferred(x)

`x` re-expressed in the backend's preferred (base SI) units.
"""
@inline _upreferred(value) = Unitful.upreferred(value)

"""
    _make_value(val, unit)

Reassemble a numeric value and a unit into a quantity. Inverse of splitting a value into
[`_ustrip`](@ref) and [`_unit`](@ref).
"""
@inline _make_value(val, unit) = Unitful.Quantity.(val, unit)

"""
    _convert_unit(target, value)

`value` expressed in `target`'s unit. `target` may be a unit or a quantity; only its unit
is used.
"""
@inline _convert_unit(target, value) = Unitful.uconvert(_unit_for_dimensions(target), value)

"""
    _unit_for_dimensions(target)

The unit carried by `target`, which may be a unit, a quantity, or a bare number. Used to
build a representative quantity when only the dimensions of `target` matter.
"""
@inline _unit_for_dimensions(target::Unitful.Units) = target
@inline _unit_for_dimensions(target::Unitful.Quantity) = Unitful.unit(target)
@inline _unit_for_dimensions(::Number) = Unitful.NoUnits

"""
    _stored_unit(unit)

The normalized form of `unit` for storage in a `GeoUnit`'s `unit` field, as returned by
[`Unit`](@ref).

Unitful reduces a standalone unit to itself through multiplication by one; DynamicQuantities
stores unit-valued quantities directly and needs no normalization. The two therefore differ,
and this hook is the difference.
"""
@inline _stored_unit(unit) = Unitful.unit(unit * 1)

"""
    _expanded_value(x)

The numeric value of `x` after conversion to base units. This is how a characteristic scale
held in a [`GeoUnits`](@ref) is reduced to the number that scales a dimension.
"""
@inline _expanded_value(value) = Unitful.ustrip(Unitful.upreferred(value))

"""
    _dimension_powers(unit)

The base dimensions of `unit`, as `(scale_name, power)` pairs. `scale_name` is the property
of a [`GeoUnits`](@ref) holding the characteristic scale for that dimension — `:Length`,
`:Mass`, `:Time`, `:Temperature` or `:Amount` — and `power` is the exponent `unit` carries
for it. Dimensionless units yield no pairs.

`compute_units` multiplies each named scale, raised to its power, to obtain the
characteristic value of a quantity.
"""
@inline function _dimension_powers(unit)
    dimensions = Unitful.dimension(unit)
    dimensions == Unitful.NoDims && return ()
    return map(_dimension_types(dimensions)) do dimension
        (Unitful.name(dimension), Float64(dimension.power))
    end
end

@inline _dimension_types(::Unitful.Dimensions{D}) where {D} = D

"""
    @backend_methods QuantityType

Generate the constructors and conversions that must dispatch on a backend's concrete
quantity type.

Everything else in the core is written against the hooks above and so serves every backend
from a single definition. These methods cannot be: a `GeoUnit` built from a quantity is
dimensional while one built from a bare number is not, and Julia offers no way to extend a
union of types after the fact. Each backend therefore invokes this macro once with its own
quantity type.
"""
macro backend_methods(quantity_type)
    Q = quantity_type
    return esc(
        quote
            # Integer-valued quantities are widened, matching the bare-number constructors.
            GeoUnit(value::Union{$Q{Int64}, AbstractArray{<:$Q{<:Int64}}}) = GeoUnit(Float64.(value))
            GeoUnit(value::Union{$Q{Int32}, AbstractArray{<:$Q{<:Int32}}}) = GeoUnit(Float32.(value))

            Base.convert(::Type{GeoUnit}, value::$Q) = GeoUnit(value)
            Base.convert(::Type{GeoUnit{T}}, value::$Q) where {T} = GeoUnit(T.(value))
            Base.convert(::Type{GeoUnit{T, U}}, value::$Q) where {T, U} = GeoUnit(value)

            Base.promote_rule(::Type{GeoUnit}, ::Type{<:$Q}) = GeoUnit
        end
    )
end

"""
    _mixed_op(op, x, y)

Combine a `GeoUnit` with a bare quantity of the same backend, in either order.

Unitful combines the two directly, keeping whichever units the operands carry. A backend
whose quantities cannot be combined across unit scales overrides [`_operand`](@ref) to
expand to base units first.
"""
@inline _mixed_op(op, x, y) = op.(_operand(x), _operand(y))

"""
    _operand(x)

`x` as it enters mixed `GeoUnit`-quantity arithmetic: a `GeoUnit` contributes its value with
units attached when dimensional, anything else contributes itself.
"""
@inline _operand(x::GeoUnit) = UnitValue(x)
@inline _operand(x) = x

"""
    @backend_arithmetic QuantityType

Generate the arithmetic and broadcasting methods that must dispatch on a backend's concrete
quantity type. See [`@backend_methods`](@ref) for why these cannot be written generically.

The `GeoUnit`-with-`GeoUnit` and `GeoUnit`-with-bare-number cases need no generation; they
carry no backend type in their signatures and are defined once in `arithmetic.jl`.
"""
macro backend_arithmetic(quantity_type)
    Q = quantity_type
    definitions = Expr[]
    for op in (:+, :-, :*, :/)
        push!(
            definitions,
            quote
                Base.$op(x::GeoUnit, y::$Q) = _mixed_op($op, x, y)
                Base.$op(x::$Q, y::GeoUnit) = _mixed_op($op, x, y)

                # Arrays of quantities keep their units, unlike plain arrays.
                Base.$op(x::GeoUnit, y::AbstractArray{<:$Q}) = broadcast($op, NumValue(x), y)
                Base.$op(x::AbstractArray{<:$Q}, y::GeoUnit) = broadcast($op, x, Value(y))

                Base.broadcasted(::typeof($op), A::GeoUnit, B::AbstractArray{<:$Q}) =
                    broadcast($op, Value(A), B)
                Base.broadcasted(::typeof($op), A::AbstractArray{<:$Q}, B::GeoUnit) =
                    broadcast($op, A, Value(B))
            end,
        )
    end
    push!(
        definitions,
        quote
            Base.broadcasted(::typeof(^), A::GeoUnit, B::AbstractArray{<:$Q}) =
                broadcast(^, Value(A), B)
            Base.broadcasted(::typeof(^), A::AbstractArray{<:$Q}, B::GeoUnit) =
                broadcast(^, A, Value(B))
        end,
    )
    return esc(Expr(:block, definitions...))
end

"""
    @backend_transformations QuantityType UnitType

Generate the `nondimensionalize` and `dimensionalize` entry points that accept a backend's
quantities and units directly, rather than a `GeoUnit`. See [`@backend_methods`](@ref) for
why these cannot be written generically.

The tuple method overlaps with the one every other backend generates when the tuple holds
only `GeoUnit`s; the `NTuple{N, GeoUnit}` method in `transformations.jl` is more specific
than any of them and resolves that.
"""
macro backend_transformations(quantity_type, unit_type)
    Q = quantity_type
    U = unit_type
    return esc(
        quote
            function nondimensionalize(param::$Q, g::GeoUnits)
                return NumValue(nondimensionalize(GeoUnit(param), g))
            end

            function nondimensionalize(param::AbstractArray{<:$Q}, g::GeoUnits)
                return NumValue.(map(p -> nondimensionalize(p, g), GeoUnit.(param)))
            end

            function nondimensionalize(param::Union{$Q, AbstractArray{<:$Q}}, ::Nothing)
                @warn("The input parameter is not being nondimensionalized, as no characteristic units are given")
                return _ustrip.(param)
            end

            function nondimensionalize(
                    param::NTuple{N, Union{$Q, GeoUnit}}, g::Union{GeoUnits, Nothing}
                ) where {N}
                return ntuple(Val(N)) do i
                    Base.@_inline_meta
                    nondimensionalize(param[i], g)
                end
            end

            function dimensionalize(param_ND, param_dim::$U, g::GeoUnits)
                char_val = compute_units(GeoUnit(_make_value(1.0, param_dim)), g)
                return _convert_unit.(param_dim, param_ND * char_val)
            end

            function dimensionalize(param_ND, ::$U, ::Nothing)
                @warn("The input parameter is not being dimensionalized, as no characteristic units are given")
                return _ustrip.(param_ND)
            end
        end
    )
end

