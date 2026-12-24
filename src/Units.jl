"""
    This provides units and creates a non-dimensionalization object
"""
module Units
using Unitful
using Adapt
using ForwardDiff: Dual, value
import Unitful: superscript
using Parameters
using Setfield # allows modifying fields in immutable struct
using ForwardDiff

import Base:
    show, isapprox, isequal, convert, length, size, getindex, setindex!, getproperty, iterate
import Base.Broadcast: broadcasted
using GeoParams:
    AbstractMaterialParam,
    AbstractMaterialParamsStruct,
    AbstractPhaseDiagramsStruct,
    PerpleX_LaMEM_Diagram,
    _isnormal,
    _plain


# to remove at some point


# Define a number of useful units
const km = u"km"
const m = u"m"
const cm = u"cm"
const mm = u"mm"
const Myr = u"Myr"
const yr = u"yr"
const s = u"s"
const kg = u"kg"
const g = u"g"
const Pa = u"Pa"
const MPa = u"MPa"
const GPa = u"GPa"
const bar = u"bar"
const kbar = u"kbar"
const Pas = u"Pa*s"
const K = u"K"
const C = u"°C"
const mol = u"mol"
const kJ = u"kJ"
const J = u"J"
const Watt = u"W"
const μW = u"μW"
const μm = u"μm"

export km,
    m,
    cm,
    mm,
    μm,
    Myr,
    yr,
    s,
    GPa,
    MPa,
    Pa,
    bar,
    kbar,
    Pas,
    K,
    C,
    g,
    kg,
    mol,
    J,
    kJ,
    Watt,
    μW,
    GeoUnit,
    GeoUnits,
    GEO_units,
    SI_units,
    NO_units,
    AbstractGeoUnit,
    nondimensionalize,
    dimensionalize,
    dimensionalize_and_strip,
    @dimstrip,
    superscript,
    upreferred,
    GEO,
    SI,
    NONE,
    isDimensional,
    Value,
    Fun,
    NumValue,
    unpack_units,
    unpack_vals,
    Unit,
    UnitValue,
    isdimensional,
    compute_units,
    udim,
    upgrade_GeoUnits,
    promote_construct

include("unpack.jl")    # adds macros for unpacking GeoUnit variables with or w/out units

"""
AbstractGeoUnit

Abstract supertype for geo units.
"""
abstract type AbstractGeoUnit{TYPE, DIMENSIONAL} <: Number end

abstract type AbstractUnitType end

"""
    GEO <: AbstractUnitType

Unit system tag for "geological" units (km, Myr, MPa, …), convenient for geodynamic input. See
[`GEO_units`](@ref).
"""
struct GEO <: AbstractUnitType end

"""
    SI <: AbstractUnitType

Unit system tag for SI units (m, s, Pa, …). See [`SI_units`](@ref).
"""
struct SI <: AbstractUnitType end

"""
    NONE <: AbstractUnitType

Unit system tag for a dimensionless system, in which all quantities are treated as plain numbers.
See [`NO_units`](@ref).
"""
struct NONE <: AbstractUnitType end

# The GeoUnit struct encodes dimensional info in the type info
"""
    Structure that holds a GeoUnit parameter, and encodes the units and whether it is dimensional or not in the name.

    Having that is useful, as non-dimensionalization removes the units from a number and we thus no longer know how to transfer it back to the correct units.
    With the GeoUnit struct, this information is retained, and we can thus redimensionalize it at a later stage


"""
struct GeoUnit{T, U}
    val::T
    unit::U
    isdimensional::Bool
end

Adapt.@adapt_structure GeoUnit

# Affine temperatures (°C) are stored in K: the numeric compute routines treat stored
# temperatures as absolute values.
_absolute(val) = val
function _absolute(val::Union{Quantity, AbstractArray{<:Quantity}})
    u = unit(first(val))
    return u isa Unitful.AffineUnits ? uconvert.(upreferred(u), val) : val
end

# Different ways of specifying the GeoUnit:
function GeoUnit(val)
    val = _absolute(val)
    return GeoUnit{typeof(ustrip.(val)), typeof(unit(val[1]))}(
        ustrip.(val), unit(val[1]), isa(val[1], Union{Unitful.FreeUnits, Unitful.Quantity})
    )
end

function GeoUnit(val::Nothing)
    return GeoUnit{Nothing, typeof(NoUnits)}(val, NoUnits, false)
end

function GeoUnit(fun::F) where {F <: Function}
    return GeoUnit{typeof(fun), typeof(NoUnits)}(fun, NoUnits, false)
end

function GeoUnit{T}(val) where {T}
    val = _absolute(val)
    return GeoUnit{T, typeof(unit(val[1]))}(
        T.(ustrip.(val)),
        unit(val[1]),
        isa(val[1], Union{Unitful.FreeUnits, Unitful.Quantity}),
    )
end

function GeoUnit{T, U}(val) where {T, U}
    return GeoUnit{T, U}(
        T.(ustrip.(val)),
        unit(val[1]),
        isa(val[1], Union{Unitful.FreeUnits, Unitful.Quantity}),
    )
end

Base.convert(t::Type{GeoUnit{T, U}}, x::Quantity{T, U, X}) where {T, U, X} = GeoUnit(x)
Base.convert(t::Type{GeoUnit{T, U}}, x::T) where {T, U} = GeoUnit(x)
# Handle cross-type conversions (e.g. GeoUnit{Float32} -> GeoUnit{Float64})
Base.convert(::Type{GeoUnit{T, U}}, x::GeoUnit{S, U}) where {T, U, S} = GeoUnit{T, U}(T(x.val), x.unit, x.isdimensional)

# Define methods to deal with cases when the input has integers
GeoUnit(val::Union{Int64, AbstractArray{Int64}}) = GeoUnit(Float64.(val))
GeoUnit(val::Union{Int32, AbstractArray{Int32}}) = GeoUnit(Float64.(val))
function GeoUnit(val::Union{Quantity{Int64}, AbstractArray{<:Quantity{<:Int64}}})
    return GeoUnit(Float64.(val))
end
function GeoUnit(val::Union{Quantity{Int32}, AbstractArray{<:Quantity{<:Int32}}})
    return GeoUnit(Float64.(val))
end

# helper functions
"""
    Unit(v::GeoUnit)

Returns the `Unitful` unit of the [`GeoUnit`](@ref) `v` (without its numeric value).
"""
Unit(v::GeoUnit{T, U}) where {T, U} = Unitful.unit(v.unit * 1)
"""
    isdimensional(v) -> Bool

Returns `true` if `v` is a [`GeoUnit`](@ref) that still carries dimensional units, and `false` if
it has been nondimensionalized (or is a plain `Number`).
"""
isdimensional(v::GeoUnit{T, U}) where {T, U} = v.isdimensional                 # is it a nondimensional number or not?
isdimensional(v::Number) = false                            # nope
"""
    NumValue(v)

Returns the bare numeric value of a [`GeoUnit`](@ref) `v`, stripped of units. For a plain `Number`
or `AbstractArray`, returns `v` unchanged.
"""
NumValue(v::GeoUnit) = v.val                                # numeric value, with no units
NumValue(v::Number) = v                                     # numeric value
NumValue(v::AbstractArray) = v                              # numeric value

"""
    Value(v::GeoUnit)

Returns the value of the [`GeoUnit`](@ref) `v` as a `Unitful.Quantity`, i.e. combining its numeric
value with its units.
"""
Value(v::GeoUnit) = Unitful.Quantity.(v.val, v.unit)        # value, with units
Fun(v::GeoUnit) = v.val

"""
    unpack_units(x::NTuple{N, GeoUnit})

Returns a tuple of the dimensional values (numeric value times units) of the [`GeoUnit`](@ref)s in
`x`.
"""
unpack_units(x::NTuple{N, GeoUnit}) where {N} = ntuple(i -> x[i].unit * x[i].val, Val(N))
unpack_vals(x::NTuple{N, GeoUnit}) where {N} = ntuple(i -> x[i].val, Val(N))
unpack_vals(::Type{T}, x::NTuple{N, GeoUnit}) where {T, N} =
    ntuple(i -> convert_precision(T, x[i].val), Val(N))

"""
    UnitValue(v::GeoUnit)

Returns the value of the [`GeoUnit`](@ref) `v` with units ([`Value`](@ref)) if it is dimensional, or
its bare numeric value ([`NumValue`](@ref)) if it has been nondimensionalized.
"""
function UnitValue(v::GeoUnit{T, U}) where {T, U}
    if v.isdimensional
        return Value(v)             # returns value with units
    else
        return NumValue(v.val)
    end
end

Base.isapprox(x::GeoUnit, y::Number; kwargs...) = Base.isapprox(x.val, y; kwargs...)
Base.isequal(x::GeoUnit, y::Number) = Base.isequal(x.val, y)
Base.isequal(x::GeoUnit, y::AbstractArray) = Base.isequal(x.val, y)
Base.isequal(x::GeoUnit, y::GeoUnit) = Base.isequal(x.val, y.val)

Base.convert(::Type{T}, v::GeoUnit) where {T <: AbstractArray} = convert(T, v.val)
Base.convert(::Type{T}, v::GeoUnit) where {T <: Real} = convert(T, v.val)
Base.convert(::Type{ForwardDiff.Dual{T, V, N}}, v::GeoUnit) where {T, V, N} = convert(ForwardDiff.Dual{T, V, N}, v.val)
Base.convert(::Type{GeoUnit}, v::Number) = GeoUnit(v)
Base.convert(::Type{GeoUnit}, v::Int32) = GeoUnit(Float32(v))
Base.convert(::Type{GeoUnit}, v::Int64) = GeoUnit(Float64(v))
Base.convert(::Type{GeoUnit}, v::Quantity) = GeoUnit(v)
Base.convert(::Type{GeoUnit}, v::AbstractArray) = GeoUnit(v)
function Base.convert(::Type{GeoUnit}, v::AbstractArray{Int32})
    return GeoUnit(ustrip.(Float32.(v)) * unit(v[1]))
end
function Base.convert(::Type{GeoUnit}, v::AbstractArray{Int64})
    return GeoUnit(ustrip.(Float64.(v)) * unit(v[1]))
end

Base.convert(::Type{GeoUnit{T}}, v::Quantity) where {T} = GeoUnit(T.(v))
Base.convert(::Type{GeoUnit{T}}, v::Number) where {T} = GeoUnit(T(v))
Base.convert(::Type{GeoUnit{T}}, v::AbstractArray) where {T} = GeoUnit(T.(v))

#Base.convert(::Type{GeoUnit{T,U}},  v::T)    where {T,U}    =   GeoUnit{T,typeof(unit(v[1]))}(v)

Base.promote_rule(::Type{GeoUnit}, ::Type{Quantity}) = GeoUnit

"""
    promote_construct(X, args...)

Positional fallback constructor for material-parameter structs whose fields are `GeoUnit`s
sharing one numeric type: numbers and quantities in `args` are converted to `GeoUnit`, all
`GeoUnit`s that hold a real number, dual numbers included, are promoted to a common element
type, and `X` is called with the result. Other
arguments (`Bool` flags, nested parameter structs, ...) are passed through unchanged. Throws an
`ArgumentError` if the arguments cannot be converted to a form that `X`'s own constructor accepts.
"""
function promote_construct(::Type{X}, args::Vararg{Any, N}) where {X, N}
    converted = map(_to_geounit, args)
    T = mapreduce(_geounit_eltype, promote_type, converted; init = Union{})
    promoted = map(x -> _with_eltype(T, x), converted)
    promoted === args &&
        throw(ArgumentError("no $(nameof(X)) constructor accepts arguments of types $(typeof(args))"))
    return X(promoted...)
end

_to_geounit(x::Bool) = x
_to_geounit(x::Number) = convert(GeoUnit, x)
_to_geounit(x) = x

_geounit_eltype(x::GeoUnit{<:Real}) = typeof(x.val)
_geounit_eltype(x) = Union{}

_with_eltype(::Type{T}, x::GeoUnit{<:Real, U}) where {T <: Real, U} = GeoUnit{T, U}(T(x.val), x.unit, x.isdimensional)
_with_eltype(::Type, x) = x

# Compact form: the bare value, so interpolating a GeoUnit yields the number it wraps.
Base.show(io::IO, x::GeoUnit) = show(io, MIME("text/plain"), x.val)

function Base.show(io::IO, ::MIME"text/plain", x::GeoUnit{T, U}) where {T, U}
    dimensionality = x.isdimensional ? "dimensional" : "nondimensional"
    println(io, "GeoUnit{$dimensionality, $(x.unit)}, ")
    return show(io, MIME("text/plain"), x.val)
end

# define a few basic routines so we can easily operate with GeoUnits
Base.length(v::GeoUnit) = length(v.val)
Base.size(v::GeoUnit) = size(v.val)
Base.getindex(A::GeoUnit{T, U}, inds::Vararg{Int, N}) where {T, U, N} = GeoUnit(A.val[inds...], A.unit, A.isdimensional)
Base.iterate(S::GeoUnit, state = 1) = state > length(S) ? nothing : (GeoUnit(S.val[state], S.unit, S.isdimensional), state + 1)

for op in (:+, :-, :*, :/)

    # Multiply with number
    @eval Base.$op(x::GeoUnit, y::Number) = $(op)(x.val, y)
    @eval Base.$op(x::Number, y::GeoUnit) = $(op)(x, y.val)

    # Multiplying/dividing/adding/subtracting a GeoUnit with another one, returns a GeoUnit
    @eval function Base.$op(x::GeoUnit, y::GeoUnit)
        isdimensional_new_unit = x.isdimensional * y.isdimensional
        new_value = $(op)(upreferred.(UnitValue(x)), upreferred.(UnitValue(y)))
        if isdimensional_new_unit
            new_unit = unit(new_value)
        else
            if ($(op) == +) ||  ($(op) == -)
                new_unit = Unit(x)
            else
                new_unit = $(op)(Unit(x), Unit(y))
            end
        end

        return GeoUnit(ustrip.(new_value), new_unit, isdimensional_new_unit)
    end
    @eval Base.$op(x::GeoUnit, y::Quantity) = $(op).(UnitValue(x), y)
    @eval Base.$op(x::Quantity, y::GeoUnit) = $(op).(x, UnitValue(y))

    # If we multiply a GeoUnit with an abstract array, we only return values, not units (use GeoUnits for that)
    @eval Base.$op(x::GeoUnit, y::AbstractArray) = broadcast($op, NumValue(x), y)
    @eval Base.$op(x::AbstractArray, y::GeoUnit) = broadcast($op, x, NumValue(y))
    @eval Base.$op(x::GeoUnit, y::AbstractArray{<:Quantity}) = broadcast($op, NumValue(x), y)

    @eval Base.$op(x::AbstractArray{<:Quantity}, y::GeoUnit) = broadcast($op, x, Value(y))

    # Broadcasting
    @eval function Base.broadcasted(::typeof($(op)), A::GeoUnit, B::AbstractArray)
        return broadcast($(op), NumValue(A), B)
    end
    @eval function Base.broadcasted(::typeof($(op)), A::AbstractArray, B::GeoUnit)
        return broadcast($(op), A, NumValue(B))
    end
    @eval function Base.broadcasted(
            ::typeof($(op)), A::GeoUnit, B::AbstractArray{<:Quantity}
        )
        return broadcast($(op), Value(A), B)
    end
    @eval function Base.broadcasted(
            ::typeof($(op)), A::AbstractArray{<:Quantity}, B::GeoUnit
        )
        return broadcast($(op), A, Value(B))
    end

    @eval function Base.broadcasted(
            ::typeof($(op)), A::GeoUnit, B::GeoUnit
        )
        isdimensional_new = A.isdimensional * B.isdimensional
        new_value = broadcast($(op), upreferred.(UnitValue(A)), upreferred.(UnitValue(B)))
        if isdimensional_new
            new_unit = new_value isa Quantity ? unit(new_value) : unit(first(new_value))
        else
            if ($(op) == +) || ($(op) == -)
                new_unit = Unit(A)
            else
                new_unit = $(op)(Unit(A), Unit(B))
            end
        end
        return GeoUnit(ustrip.(new_value), new_unit, isdimensional_new)
    end

end

# Broadcasting
Base.broadcasted(::typeof(^), A::GeoUnit, B::AbstractArray) = broadcast(^, NumValue(A), B)
Base.broadcasted(::typeof(^), A::AbstractArray, B::GeoUnit) = broadcast(^, A, NumValue(B))
function Base.broadcasted(::typeof(^), A::GeoUnit, B::AbstractArray{<:Quantity})
    return broadcast(^, Value(A), B)
end
function Base.broadcasted(::typeof(^), A::AbstractArray{<:Quantity}, B::GeoUnit)
    return broadcast(^, A, Value(B))
end

Base.getindex(x::GeoUnit, i::Int64, j::Int64, k::Int64) = GeoUnit(x.val[i, j, k] * x.unit)
Base.getindex(x::GeoUnit, i::Int64, j::Int64) = GeoUnit(x.val[i, j] * x.unit)
Base.getindex(x::GeoUnit, i::Int64) = GeoUnit(x.val[i] * x.unit)
function Base.setindex!(A::GeoUnit{T, U}, val, inds::Vararg{Int, N}) where {T, U, N}
    return A.val[inds...] = val
end

"""
    GeoUnits

    Structure that holds parameters used for non-dimensionalization
"""
@with_kw_noshow struct GeoUnits{TYPE}
    # Selectable input parameters
    temperature = 1               #   Characteristic temperature  [C or K]
    length = 1               #   Characteristic length unit  [km, m or -]
    stress = 1               #   Characteristic stress unit  [MPa, Pa or -]
    time = 1               #   Characteristic time unit    [Myr, s pr -]
    viscosity = 1

    # primary characteristic units
    K = 1                      # temperature in SI units for material parameter scaling
    s = 1                      # time in SI units for material parameter scaling
    m = 1                      # length in SI units for material parameter scaling
    Pa = 1                      # stress in SI units
    kg = upreferred(Pa * m * s^2)    # compute mass from pascal. Note: this may result in very large values

    # Main SI units (used later for nondimensionalization)
    Length = m
    Mass = kg
    Time = s
    Temperature = K
    Amount = 1mol
    Second = s

    # Not defined, as they are not common in geodynamics:
    #Current
    #Luminosity

    # Derived units
    N = kg * m / s^2      # Newton
    J = N * m             # Joule
    W = J / s             # Watt
    area = m^2            # area in SI units for material parameter scaling
    volume = m^3          # volume
    velocity = m / s
    density = kg / m^3
    acceleration = m / s^2
    force = kg * m / s^2
    strainrate = 1 / s
    heatcapacity = J / kg / K
    conductivity = W / m / K
    chemicaldiffusion = m^2 / s

    # Helpful
    SecYear = 3600 * 24 * 365.25
    Myr = 1.0e6
    cmYear = SecYear * 100     # to transfer m/s -> cm/yr
end

# Parameters are divided by powers of the characteristic values. The temperature is an absolute one.
function _check_characteristic_values(; values...)
    for (name, v) in pairs(values)
        (ustrip(v) > 0 && isfinite(ustrip(v))) ||
            throw(ArgumentError("characteristic values must be finite and positive; got $name = $v"))
    end
    return nothing
end

# The scales derived from characteristic values in range can overflow or underflow.
function _check_derived_scales(g::GeoUnits)
    for name in (
            :s, :kg, :Amount, :time, :N, :J, :W, :area, :volume, :velocity, :density, :acceleration,
            :force, :strainrate, :heatcapacity, :conductivity, :chemicaldiffusion,
        )
        v = getproperty(g, name)
        (ustrip(v) > 0 && isfinite(ustrip(v))) ||
            throw(ArgumentError("the characteristic values give $name = $v; every derived scale must be finite and positive"))
    end
    return g
end

"""
    GEO_units(;length=1000km, temperature=1000C, stress=10MPa, viscosity=1e20Pas)

Creates a non-dimensionalization object using GEO units.

GEO units implies that upon dimensionalization, `time` will be in `Myr`, `length` in `km`, stress in `MPa`, etc.
which is more convenient for typical geodynamic simulations than SI units
The characteristic values given as input can be in arbitrary units (`km` or `m`), provided the unit is specified.
Throws an `ArgumentError` unless they are finite and positive (the temperature in K), and so are all scales
derived from them, such as the time and the mass.

# Examples:
```jldoctest
julia> CharUnits = GEO_units()
Employing GEO units
Characteristic values:
         length:      1000 km
         time:        0.3169 Myr
         stress:      10 MPa
         temperature: 1000.0 °C

julia> CharUnits.velocity
1.0e-7 m s⁻¹·⁰
```
If we instead have a crustal-scale simulation, it is likely more appropriate to use a different characteristic `length`:
```jldoctest
julia> CharUnits = GEO_units(length=10km)
Employing GEO units
Characteristic values:
         length:      10 km
         time:        0.3169 Myr
         stress:      10 MPa
         temperature: 1000.0 °C
```
"""
function GEO_units(; length = 1000km, temperature = 1000C, stress = 10MPa, viscosity = 1.0e20Pas)
    if unit(temperature) == NoUnits
        temperature = temperature * C
    end
    if unit(length) == NoUnits
        length = length * u"km"
    end
    if unit(stress) == NoUnits
        stress = stress * u"MPa"
    end
    if unit(viscosity) == NoUnits
        viscosity = viscosity * u"Pa*s"
    end

    T = uconvert(C, temperature)
    Le = uconvert(km, length)
    Sigma = uconvert(MPa, stress)
    Eta = uconvert(Pas, viscosity)

    # At least `Float64`: products such as the mass, 1e39 kg, and the volume exceed the range of
    # `Float32` and `Int64`.
    T_SI = 1.0 * uconvert(K, T)
    Le_SI = uconvert(m, 1.0 * Le)
    Sigma_SI = uconvert(Pa, 1.0 * Sigma)
    _check_characteristic_values(; length = Le_SI, temperature = T_SI, stress = Sigma_SI, viscosity = Eta)
    Time_SI = Eta / Sigma_SI
    Amount_SI = upreferred(Sigma_SI * Le_SI^3 / (Unitful.R * T_SI))   # gas constant becomes 1, up to the digits of a law's `R`
    t = uconvert(Myr, Time_SI)

    return _check_derived_scales(
        GeoUnits{GEO}(;
            length = Le,
            temperature = T,
            stress = Sigma,
            viscosity = Eta,
            time = t,
            m = Le_SI,
            K = T_SI,
            Pa = Sigma_SI,
            s = Time_SI,
            Amount = Amount_SI,
        )
    )
end

"""
    CharUnits = SI_units(length=1000m, temperature=1000K, stress=10Pa, viscosity=1e20)

Specify the characteristic values using SI units. Throws an `ArgumentError` unless they and all scales derived
from them, such as the time and the mass, are finite and positive.

# Examples:
```jldoctest
julia> CharUnits = SI_units(length=1000m)
Employing SI units
Characteristic values:
         length:      1000 m
         time:        1.0e19 s
         stress:      10 Pa
         temperature: 1000.0 K
```
Note that the same can be achieved if the input is given in `km`:
```jldoctest
julia> CharUnits = SI_units(length=1km)
Employing SI units
Characteristic values:
         length:      1000 m
         time:        1.0e19 s
         stress:      10 Pa
         temperature: 1000.0 K
```
"""
function SI_units(; length = 1000m, temperature = 1000K, stress = 10Pa, viscosity = 1.0e20Pas)
    if unit(temperature) == NoUnits
        temperature = temperature * K
    end
    if unit(length) == NoUnits
        length = length * u"m"
    end
    if unit(stress) == NoUnits
        stress = stress * u"Pa"
    end
    if unit(viscosity) == NoUnits
        viscosity = viscosity * u"Pa*s"
    end

    T = uconvert(K, temperature)
    Le = uconvert(m, length)
    Sigma = uconvert(Pa, stress)
    Eta = uconvert(Pas, viscosity)

    # At least `Float64`: products such as the mass, 1e39 kg, and the volume exceed the range of
    # `Float32` and `Int64`.
    T_SI = 1.0 * uconvert(K, T)
    Le_SI = uconvert(m, 1.0 * Le)
    Sigma_SI = uconvert(Pa, 1.0 * Sigma)
    _check_characteristic_values(; length = Le_SI, temperature = T_SI, stress = Sigma_SI, viscosity = Eta)
    Time_SI = Eta / Sigma_SI
    Amount_SI = upreferred(Sigma_SI * Le_SI^3 / (Unitful.R * T_SI))   # gas constant becomes 1, up to the digits of a law's `R`
    t = uconvert(s, Time_SI)

    return _check_derived_scales(
        GeoUnits{SI}(;
            length = Le,
            temperature = T,
            stress = Sigma,
            viscosity = Eta,
            time = t,
            m = Le_SI,
            K = T_SI,
            Pa = Sigma_SI,
            s = Time_SI,
            Amount = Amount_SI,
        )
    )
end

"""
    CharUnits = NO_units(length=1, temperature=1, stress=1, viscosity=1)

Specify the characteristic values in non-dimensional units. Throws an `ArgumentError` unless they and all scales
derived from them, such as the time and the mass, are finite and positive.
They are plain numbers, so [`nondimensionalize`](@ref) and [`dimensionalize`](@ref) throw an `ArgumentError` for values
that have a dimension.

# Examples:
```jldoctest
julia> using GeoParams;

julia> CharUnits = NO_units()
Employing NONE units
Characteristic values:
         length:      1
         time:        1.0
         stress:      1
         temperature: 1.0
```
"""
function NO_units(; length = 1, temperature = 1, stress = 1, viscosity = 1)
    if unit(temperature) != NoUnits
        error("temperature should not have units")
    end
    if unit(length) != NoUnits
        error("length should not have units")
    end
    if unit(stress) != NoUnits
        error("stress should not have units")
    end
    if unit(viscosity) != NoUnits
        error("viscosity should not have units")
    end

    _check_characteristic_values(; length, temperature, stress, viscosity)
    T = temperature
    Le = length
    Sigma = stress
    Eta = viscosity
    Time = Eta / Sigma

    # `1.0 *`: the volume and other products exceed the range of `Int64`
    return _check_derived_scales(
        GeoUnits{NONE}(;
            length = Le,
            temperature = T,
            stress = Sigma,
            viscosity = Eta,
            time = Time,
            m = 1.0 * Le,
            K = 1.0 * T,
            Pa = 1.0 * Sigma,
            s = 1.0 * Time,
        )
    )
end

"""
    nondimensionalize(param, CharUnits::GeoUnits{TYPE})

Nondimensionalizes `param` using the characteristic values specified in `CharUnits`

# Example 1
```jldoctest
julia> using GeoParams;

julia> CharUnits =   GEO_units();

julia> v         =   3cm/yr
3 cm yr⁻¹·⁰

julia> v_ND      =   nondimensionalize(v, CharUnits)
0.009506426344208684
```
# Example 2
In geodynamics one sometimes encounters more funky units
```jldoctest nondimensionalize_funky
julia> CharUnits =   GEO_units();

julia> A         =   6.3e-2MPa^-3.05*s^-1
0.063 MPa⁻³·⁰⁵ s⁻¹·⁰

julia> A_ND      =   nondimensionalize(A, CharUnits)
7.068716262102384e14
```

In case you are interested to see how the units of `A` look like in different units, use this function from the [Unitful](https://github.com/PainterQubits/Unitful.jl) package:
```jldoctest nondimensionalize_funky
julia> uconvert(u"Pa^-3.05*s^-1",A)
3.157479571851836e-20 Pa⁻³·⁰⁵ s⁻¹·⁰
```
and to see it decomposed in the basic `SI` units of length, mass and time:
```jldoctest nondimensionalize_funky
julia> upreferred(A)
3.1574795718518295e-20 m³·⁰⁵ s⁵·¹ kg⁻³·⁰⁵
```
"""
function nondimensionalize(param::GeoUnit{T, U}, g::Union{GeoUnits, Nothing}) where {T, U}

    if param.isdimensional
        # `1.0 *`: characteristic values such as the mass, 1e39 kg, exceed the Float32 range
        val = upreferred.(1.0 * param.val * param.unit)
        val_ND = val / (upreferred(param.unit) * _characteristic_value(param, g))
        param_ND = GeoUnit{T, U}(_narrow(T, val_ND, val, param), param.unit, false)          # store new value, but keep original dimensions

    else
        param_ND = param
    end
    return param_ND
end

# in case the parameter is already non-dimensional:
nondimensionalize(param::String, ::GeoUnits{TYPE}) where {TYPE} = param
nondimensionalize(param::String, ::Nothing) = param
nondimensionalize(param::Ptr{UInt8}, ::GeoUnits{TYPE}) where {TYPE} = unsafe_string(param)
nondimensionalize(param::Ptr{UInt8}, ::Nothing) = unsafe_string(param)

# in case it is a unitful quantity
function nondimensionalize(
        param::Union{Unitful.Quantity, AbstractArray{<:Quantity}},
        g::Union{GeoUnits, Nothing},
    )
    param_Geo = GeoUnit(param)
    result = nondimensionalize(param_Geo, g)

    return UnitValue(result)
end

function nondimensionalize(
        param::Union{Unitful.Quantity, AbstractArray{<:Quantity}},
        g::Nothing,
    )
    @warn("The input parameter is not being nondimensionalized, as no characteristic units are given")
    return ustrip.(param)
end

function nondimensionalize(param::GeoUnit, ::Nothing)
    @warn("The input parameter is not being nondimensionalized, as no characteristic units are given")
    return param
end

function nondimensionalize(
        ::Union{Integer, AbstractFloat, AbstractArray{<:Integer}, AbstractArray{<:AbstractFloat}, AbstractArray{Any}},
        ::GeoUnits,
    )
    throw(ArgumentError("The input parameter should have units"))
end

function nondimensionalize(
        ::NTuple{N, Union{Integer, AbstractFloat, AbstractArray{<:Integer}, AbstractArray{<:AbstractFloat}, AbstractArray{Any}}},
        ::GeoUnits,
    ) where {N}
    throw(ArgumentError("The input parameter should have units"))
end

# If it is an array, but has no units we cannot know how to nondimensionalize it
nondimensionalize(param::AbstractArray{<:Number}, g::GeoUnits) = param

function nondimensionalize(
        param::AbstractArray{<:Quantity},
        g::GeoUnits
    )
    param_Geo = GeoUnit.(param)
    result = map(p -> nondimensionalize(p, g), param_Geo)
    return UnitValue.(result)
end

function nondimensionalize(param::AbstractArray{<:Number}, ::Nothing)
    @warn("The input parameter is not being nondimensionalized, as no characteristic units are given")
    return param
end

"""
    param = nondimensionalize(param::NTuple{N,Quantity}, g::GeoUnits{TYPE})

nondimensionalizes a tuple of parameters
"""
function nondimensionalize(
        param::NTuple{N, Union{Quantity, GeoUnit}}, g::Union{GeoUnits, Nothing}
    ) where {N}
    return ntuple(Val(N)) do i
        Base.@_inline_meta
        nondimensionalize(param[i], g)
    end
end

# `x`, the scaled value of `param`, in the type `T` in which `param` is stored. `ref` is the value
# before scaling: a result that is zero, subnormal or infinite in `T` is an error, unless `ref` was
# zero or not finite. A subnormal number has fewer significant digits than `T` promises.
function _narrow(::Type{T}, x, ref, param) where {T}
    y = convert(T, x)
    any(_out_of_range.(y, ustrip.(ref))) && _throw_out_of_range(precision_of(param.val), param)
    return y
end

@inline _out_of_range(y, ref) =
    isfinite(_plain(ref)) && !(iszero(_plain(ref)) ? iszero(_plain(y)) : _isnormal(float(y)))

@noinline function _throw_out_of_range(::Type{T}, param) where {T}
    from, to = param.isdimensional ? ("dimensional", "nondimensional") : ("nondimensional", "dimensional")
    what = param.val isa Number ? "value $(param.val)" : "array"
    throw(ArgumentError("the $to form of the $from $what, with unit $(param.unit), is outside the range of $T; use a wider type, or other characteristic units"))
end

nondimensionalize(args...) = nondimensionalize(Tuple(args[1:(end - 1)]), args[end])

@inline dimension_types(::Unitful.Dimensions{T}) where {T} = T

# This computes the characteristic value
"""
    compute_units(param::GeoUnit, g::GeoUnits)

Returns the characteristic value of `param`'s physical dimension in the characteristic-units system
`g`, used to nondimensionalize (or re-dimensionalize) quantities of that dimension. The result has
the numeric type of `param`; an `ArgumentError` is thrown if it is outside the range of that type.
"""
function compute_units(
        param::GeoUnit{<:Union{T, AbstractArray{T}}, U}, g::GeoUnits
    ) where {T, U}
    value = convert(T, _characteristic_value(param, g))
    _isnormal(float(value)) ||
        throw(ArgumentError("the characteristic value of $(param.unit) is outside the range of $T"))
    return upreferred(param.unit) * value               # this is done for type-stability
end

# The number in `compute_units`, in `Float64` or the wider type of `param`.
_characteristic_value(param::GeoUnit, g::GeoUnits) =
    _characteristic_value(promote_type(Float64, precision_of(param.val)), param, g)

function _characteristic_value(::Type{W}, param, g) where {W}
    dim = Unitful.dimension(param.unit)              # Basic SI units
    dim == NoDims && return one(W)
    g isa GeoUnits{NONE} && throw(ArgumentError("NO_units() cannot scale dimensional values, got one with unit $(param.unit); use GEO_units or SI_units"))
    bases = map(dimension_types(dim)) do y
        convert(W, upreferred(getproperty(g, Unitful.name(y))).val)::W      # Retrieve the characteristic value from structure g
    end
    powers = map(y -> Float64(y.power), dimension_types(dim))             # power by which it should be multiplied
    factors = map(^, bases, powers)
    (all(_isnormal, factors) && all(_isnormal, cumprod(factors))) && return prod(factors)
    # Powers of the mass and the time in units such as Pa^-8 leave the Float64 range while their
    # product is inside it. Logarithms avoid that, at the cost of a few digits.
    return exp(sum(map((b, p) -> p * log(b), bases, powers)))
end

"""
    MatParam_ND = nondimensionalize(MatParam::AbstractMaterialParam, CharUnits::GeoUnits{TYPE})

Non-dimensionalizes a material parameter structure (e.g., Density, CreepLaw)

Throws an `ArgumentError` that names the law and the field if a nonzero finite parameter would
become zero, subnormal or infinite in the precision of the law.
"""
@generated function nondimensionalize(
        MatParam::T, g::Union{GeoUnits, Nothing}
    ) where {T <: AbstractMaterialParam}

    Keys = fieldnames(MatParam)
    N = length(Keys)
    return quote
        Vals = Base.@ntuple $N i ->
        _in_field(_nondimensionalize, MatParam, $Keys[i], getfield(MatParam, $Keys[i]), g)
        strip_type_parameters(MatParam)(Vals...)
    end
end

# `f(args...)`, with the law `p` and its field `name` in front of the message of an `ArgumentError`.
@inline function _in_field(f::F, p, name, args::Vararg{Any, N}) where {F, N}
    return try
        f(args...)
    catch e
        e isa ArgumentError || rethrow()
        throw(ArgumentError("$(nameof(typeof(p))).$name: $(e.msg)"))
    end
end

@inline strip_type_parameters(::T) where {T} = Base.typename(T).wrapper

@inline function _nondimensionalize(
        z::Union{GeoUnit, AbstractMaterialParam}, g::Union{GeoUnits, Nothing}
    )
    # non-dimensionalize:
    return nondimensionalize(z, g)
end

@inline _nondimensionalize(z::NTuple{N, GeoUnit}, g::Union{GeoUnits, Nothing}) where {N} = ntuple(i -> nondimensionalize(z[i], g), Val(N))
@inline _nondimensionalize(z, ::Any) = z

"""
    convert_precision(T, law::AbstractMaterialParam)
    convert_precision(T, phase::AbstractMaterialParamsStruct)

Copy of a material law, or of a phase's `MaterialParams`, with every stored float
converted to `T`: plain fields, `GeoUnit` values and nested laws alike. Integers,
flags and names are kept. Apply it once on the host before handing parameters to a
device without `Float64` support, such as Metal; a tuple of phases converts
element-wise.

Throws an `ArgumentError` if a nonzero finite value would become zero, subnormal or
infinite in `T`. Prefactors of creep laws in SI units, such as `1e-55`, lie outside
the `Float32` range; nondimensionalize such laws before converting them. The error
message names the law and field, prefixed by those of any enclosing law or phase.
"""
@generated function convert_precision(
        ::Type{T}, p::P
    ) where {T, P <: Union{AbstractMaterialParam, AbstractMaterialParamsStruct}}
    N = fieldcount(P)
    return quote
        vals = Base.@ntuple $N i -> _in_field(_field_precision, p, $(fieldnames(P))[i], T, getfield(p, i))
        strip_type_parameters(p)(vals...)
    end
end

@inline _field_precision(::Type{T}, x::AbstractFloat) where {T} = _float_in_range(T, x)
@inline _field_precision(::Type{T}, x::GeoUnit{<:Union{AbstractFloat, AbstractArray{<:AbstractFloat}}}) where {T} =
    GeoUnit(_field_precision(T, x.val), x.unit, x.isdimensional)
@inline _field_precision(::Type{T}, x::AbstractArray{<:AbstractFloat}) where {T} = _float_in_range.(T, x)
@inline _field_precision(::Type{T}, x::Tuple) where {T} = map(y -> _field_precision(T, y), x)
@inline _field_precision(::Type{T}, x::Union{AbstractMaterialParam, AbstractMaterialParamsStruct}) where {T} =
    convert_precision(T, x)
@inline _field_precision(::Type, x) = x

function _float_in_range(::Type{T}, x) where {T}
    y = convert(T, x)
    (iszero(x) || !isfinite(x) || (isfinite(y) && !iszero(y) && !issubnormal(y))) ||
        throw(ArgumentError("parameter value $x is outside the normal range of $T; nondimensionalize the law, or choose characteristic units that keep its parameters in range"))
    return y
end

"""
    nondimensionalize(phase_mat::MaterialParams, g::GeoUnits{TYPE})

nondimensionalizes all fields within the Material Parameters structure that contain material parameters
"""
@generated function nondimensionalize(
        phase_mat::AbstractMaterialParamsStruct, g::Union{GeoUnits, Nothing}
    )
    params = fieldnames(phase_mat)
    N = length(params)
    return quote
        Base.@_inline_meta
        Base.@nexprs $N i ->
        phase_mat = begin
            param = $(params)[i]
            field = getfield(phase_mat, param)
            nondimensionalize_MatParam(field, phase_mat, param, g)
        end
        phase_mat = set(phase_mat, Setfield.PropertyLens{:Nondimensional}(), true)
        return phase_mat
    end
end

@inline nondimensionalize_MatParam(::Any, phase_mat, ::Vararg{Any, N}) where {N} = phase_mat
@inline nondimensionalize_MatParam(::Tuple{}, phase_mat, ::Vararg{Any, N}) where {N} = phase_mat

@inline _nondimensionalize_MatParam(field::AbstractMaterialParam, g) = nondimensionalize(field, g)
@inline _nondimensionalize_MatParam(field::AbstractPhaseDiagramsStruct, g) = PerpleX_LaMEM_Diagram(unsafe_string(field.Name); CharDim = g)
@inline _nondimensionalize_MatParam(field, g) = field

function nondimensionalize_MatParam(
        field::NTuple{N, AbstractMaterialParam}, phase_mat, param, g
    ) where {N}
    field_new = ntuple(Val(N)) do i
        @inline
        _nondimensionalize_MatParam(field[i], g)
    end
    return set(phase_mat, Setfield.PropertyLens{param}(), field_new)
end

"""
    MatParam_ND = nondimensionalize(MatParam::NTuple{N, AbstractMaterialParamsStruct}, CharUnits::GeoUnits)

Non-dimensionalizes a tuple of material parameter structures (e.g., Density, CreepLaw)

"""
function nondimensionalize(
        MatParam::NTuple{N, AbstractMaterialParamsStruct}, g::GeoUnits
    ) where {N}
    return ntuple(i -> nondimensionalize(MatParam[i], g), Val(N))
end

# An empty tuple satisfies the element-type constraint of every tuple method above.
function nondimensionalize(::Tuple{}, ::GeoUnits)
    throw(ArgumentError("cannot nondimensionalize an empty tuple of parameters"))
end

"""
    dimensionalize(param, param_dim::Unitful.FreeUnits, CharUnits::GeoUnits{TYPE})

Dimensionalizes `param` into the dimensions `param_dim` using the characteristic values specified in `CharUnits`.

# Example
```jldoctest
julia> CharUnits =   GEO_units();

julia> v_ND      =   nondimensionalize(3cm/yr, CharUnits)
0.009506426344208684

julia> v_dim     =   dimensionalize(v_ND, cm/yr, CharUnits)
3.0 cm yr⁻¹·⁰
```

"""
function dimensionalize(
        param_ND, param_dim::Unitful.FreeUnits, g::GeoUnits
    )
    char_val = compute_units(GeoUnit(1.0 * param_dim), g)         # Determine characteristic units
    param = uconvert.(param_dim, param_ND * char_val)
    return param
end

function dimensionalize(
        param_ND, ::Unitful.FreeUnits, ::Nothing
    )
    @warn("The input parameter is not being dimensionalized, as no characteristic units are given")
    return ustrip.(param_ND)
end

function dimensionalize(param_ND::GeoUnit{T, U}, g::GeoUnits) where {T, U}
    param = if isdimensional(param_ND) == false
        char_val = upreferred(param_ND.unit) * _characteristic_value(param_ND, g)   # Determine characteristic units
        val = ustrip.(uconvert.(param_ND.unit, 1.0 * param_ND.val * char_val))      # dimensionalize
        GeoUnit{T, U}(_narrow(T, val, param_ND.val, param_ND), param_ND.unit, true) # store new value, but keep original dimensions
    else
        param_ND
    end
    return param
end

"""
    dimensionalize(MatParam::AbstractMaterialParam, CharUnits::GeoUnits{TYPE})

Dimensionalizes a material parameter structure (e.g., Density, CreepLaw)

Throws an `ArgumentError` that names the law and the field if a nonzero finite parameter would
become zero, subnormal or infinite in the precision of the law.
"""
@generated function dimensionalize(
        MatParam::AbstractMaterialParam, g::Union{GeoUnits, Nothing}
    )
    Keys = fieldnames(MatParam)
    N = length(Keys)
    # All fields are replaced at once: constructors may reject a mix of dimensional and
    # nondimensional fields.
    return quote
        Base.@_inline_meta
        Vals = Base.@ntuple $N i -> _in_field(_dimensionalize, MatParam, $Keys[i], getfield(MatParam, $Keys[i]), g)
        strip_type_parameters(MatParam)(Vals...)
    end
end

@inline _dimensionalize(z::Union{GeoUnit, AbstractMaterialParam}, g::Union{GeoUnits, Nothing}) = dimensionalize(z, g)
@inline _dimensionalize(z::NTuple{N, GeoUnit}, g::Union{GeoUnits, Nothing}) where {N} = ntuple(i -> dimensionalize(z[i], g), Val(N))
@inline _dimensionalize(z, ::Any) = z

"""
    Dimensionalize(phase_mat::MaterialParams, g::GeoUnits{TYPE})

Dimensionalizes all fields within the Material Parameters structure that contain material parameters
"""
@generated function dimensionalize(
        phase_mat::AbstractMaterialParamsStruct, g::Union{GeoUnits, Nothing}
    )
    params = fieldnames(phase_mat)
    N = length(params)
    return quote
        Base.@_inline_meta
        Base.@nexprs $N i ->
        phase_mat = begin
            param = $(params)[i]
            field = getfield(phase_mat, param)
            dimensionalize_MatParam(field, phase_mat, param, g)
        end
        phase_mat = set(phase_mat, Setfield.PropertyLens{:Nondimensional}(), false)
        return phase_mat
    end
end

@inline dimensionalize_MatParam(::Tuple{}, phase_mat, ::Vararg{Any, N}) where {N} = phase_mat
@inline dimensionalize_MatParam(::Any, phase_mat, ::Vararg{Any, N}) where {N} = phase_mat

@inline _dimensionalize_MatParam(field::AbstractMaterialParam, g) = dimensionalize(field, g)
@inline _dimensionalize_MatParam(field, ::Any) = field

@inline function dimensionalize_MatParam(
        field::NTuple{N, AbstractMaterialParam}, phase_mat, param, g
    ) where {N}
    field_new = ntuple(Val(N)) do i
        @inline
        _dimensionalize_MatParam(field[i], g)
    end
    return set(phase_mat, Setfield.PropertyLens{param}(), field_new)
end

@inline function dimensionalize_MatParam(
        field::AbstractPhaseDiagramsStruct, phase_mat, param, g
    )
    temp = PerpleX_LaMEM_Diagram(unsafe_string(field.Name); CharDim = g)
    field_new = (temp,)
    return set(phase_mat, Setfield.PropertyLens{param}(), field_new)
end

"""
    dimensionalize(MatParam::NTuple{N, AbstractMaterialParamsStruct}, CharUnits::GeoUnits)

dimensionalizes a tuple of material parameter structures (e.g., Density, CreepLaw)
"""
function dimensionalize(
        MatParam::NTuple{N, AbstractMaterialParamsStruct}, g::Union{GeoUnits, Nothing}
    ) where {N}
    return ntuple(i -> dimensionalize(MatParam[i], g), Val(N))
end

"""
    udim(args...)

Dimensionalizes the input `args` with [`dimensionalize`](@ref) and strips the units, returning the
plain numeric value(s). Equivalent to [`dimensionalize_and_strip`](@ref).
"""
@inline udim(args::Vararg{Any, N}) where {N} = ustrip(dimensionalize(args...))

"""
    dimensionalize_and_strip(args...)

Converts the input arguments to their dimensional (unitful) form using `dimensionalize`,
and then strips the units using `ustrip`. This function is useful when you want to
apply units to values and immediately retrieve their plain numeric values.
"""
dimensionalize_and_strip(args::Vararg{Any, N}) where {N} = ustrip(dimensionalize(args...))

"""
    @dimstrip(args...)

Macro form of [`dimensionalize_and_strip`](@ref): dimensionalizes `args` and strips the units.
"""
macro dimstrip(args...)
    return quote
        dimensionalize_and_strip($(esc.(args)...))
    end
end

"""
    isDimensional(MatParam::AbstractMaterialParam)

`true` if MatParam is in dimensional units.
"""
function isDimensional(MatParam::AbstractMaterialParam)
    isDim = false
    for param in fieldnames(typeof(MatParam))
        if isa(getfield(MatParam, param), GeoUnit)
            z = getfield(MatParam, param)
            if z.isdimensional == true
                isDim = true
            end
        end
    end
    return isDim
end

# Define a view for the GEO_Units structure
function show(io::IO, g::GeoUnits{T}) where {T}
    return print(
        io,
        "Employing $T units \n",
        "Characteristic values: \n",
        "         length:      $(g.length)\n",
        "         time:        $(round(ustrip(g.time), digits = 4)) $(unit(g.time))\n",
        "         stress:      $(g.stress)\n",
        "         temperature: $(Float64(g.temperature))\n",
    )
end

# This replaces the viewer of the Unitful package, such that the printing of units is done as floats (better)
function Unitful.superscript(i::Rational{Int64}; io = nothing)
    if io === nothing
        iocontext_value = nothing
    else
        iocontext_value = get(io, :fancy_exponent, nothing)
    end
    if iocontext_value isa Bool
        fancy_exponent = iocontext_value
    else
        v = get(ENV, "UNITFUL_FANCY_EXPONENTS", Sys.isapple() ? "true" : "false")
        t = tryparse(Bool, lowercase(v))
        fancy_exponent = (t === nothing) ? false : t
    end
    if fancy_exponent
        return superscript(float(i))
    else
        return "^" * string(float(i))
    end
end

function Unitful.superscript(i::Float64)
    return map(repr(i)) do c
        if c == '-'
            '\u207b'
        elseif c == '1'
            '\u00b9'
        elseif c == '2'
            '\u00b2'
        elseif c == '3'
            '\u00b3'
        elseif c == '4'
            '\u2074'
        elseif c == '5'
            '\u2075'
        elseif c == '6'
            '\u2076'
        elseif c == '7'
            '\u2077'
        elseif c == '8'
            '\u2078'
        elseif c == '9'
            '\u2079'
        elseif c == '0'
            '\u2070'
        elseif c == '.'
            '\u0387'
        elseif c == 'e'
            '\u1d49'
        elseif c == 'I'
            '\u1d35'
        elseif c == 'n'
            '\u207f'
        elseif c == 'f'
            '\u1da0'
        elseif c == 'N'
            '\u1d3a'
        elseif c == 'a'
            '\u1d43'
        else
            error("unexpected character")
        end
    end
end

"""
    upgrade_GeoUnits(a)

Function which recreates an outdated `GeoUnits` object in line with the current format
"""
function upgrade_GeoUnits(a)
    return GEO_units(length = a.length, temperature = a.temperature, stress = a.stress, viscosity = a.viscosity)
end

end
