# This implements viscous creep laws and routines to compute with them
#
# Note that various simple creep laws are defined in this file;
# more complex ones (such as DislocationCreep) are in separate files
# in the same directory
#
# In case you want to add new creep laws, have a look at how the ones
# here are implemented. Please add tests as well!

# include("Data/DiffusionCreep.jl")
# include("Data/DislocationCreep.jl")
# include("Data/GrainBoundarySliding.jl")
# include("Data/NonLinearPeierlsCreep.jl")
# include("Data/PeierlsCreep.jl")

"""
    AbstractCreepLaw{T} <: AbstractConstitutiveLaw{T}

Supertype of viscous creep laws (e.g. [`LinearViscous`](@ref), diffusion, dislocation and Peierls
creep) that relate deviatoric stress and strain rate.
"""
abstract type AbstractCreepLaw{T} <: AbstractConstitutiveLaw{T} end

export isvolumetric,
    LinearViscous, PowerlawViscous, CorrectionFactor, AbstractCreepLaw, ArrheniusType, HerschelBulkley

isvolumetric(a::AbstractCreepLaw) = false

# This computes correction factors to go from experimental data to tensor format
"""
    CorrectionFactor(a::AbstractCreepLaw) -> (FT, FE)

Returns the stress and strain-rate correction factors `(FT, FE)` that convert flow-law parameters
from the experimental apparatus geometry (`a.Apparatus`, e.g. axial compression or simple shear) to
the tensor (second-invariant) convention used internally.
"""
function CorrectionFactor(a::AbstractCreepLaw{_T}) where {_T}
    apparatus = a.Apparatus
    if apparatus == AxialCompression
        FT = sqrt(3) # relation between differential stress recorded by apparatus and TauII
        FE = 2 / FT            # relation between gamma recorded by apparatus and EpsII
        return FT, FE

    elseif apparatus == SimpleShear
        FT = 2.0      # it is assumed that the flow law parameters were derived as a function of differential stress, not the shear stress. Must be modidified if it is not the case
        FE = FT
        return FT, FE

    elseif apparatus == Invariant
        FT = FE = 1.0
        return FT, FE

    else
        throw(ArgumentError("Unknown apparatus"))

    end
end

function CorrectionFactor(a)
    if a == AxialCompression
        FT = sqrt(3)           # relation between differential stress recorded by apparatus and TauII
        FE = 2 / FT            # relation between gamma recorded by apparatus and EpsII
        return FT, FE

    elseif a == SimpleShear
        FT = 2.0      # it is assumed that the flow law parameters were derived as a function of differential stress, not the shear stress. Must be modidified if it is not the case
        FE = FT
        return FT, FE

    elseif a == Invariant
        FT = FE = 1.0
        return FT, FE

    else
        throw(ArgumentError("Unknown apparatus"))

    end
end

@inline rat2float(x::Rational) = float(x)
@inline rat2float(x) = x

@inline unit_power(A) = typeof(A).parameters[2].parameters[1][1].power

# Derivative of a unitful scalar function: ForwardDiff acts on the stripped value. That of a strain rate is in 1/(Pa s).
function derivative_with_units(f::F, x::Quantity) where {F}
    ux = unit(x)
    uy = unit(f(x))
    d = ForwardDiff.derivative(ξ -> ustrip(uy, f(ξ * ux)), ustrip(x))
    return simplify_rate(d * uy / ux)
end

# Strain rates in 1/s and derivatives dε̇/dτ in 1/(Pa s) where stresses and parameters mix units such as MPa and Pa.
# Plain numbers, and the results of laws whose parameters give other dimensions, are returned as they are.
@inline simplify_rate(x) = x
@inline simplify_rate(x::Quantity{<:Any, dimension(1 / s)}) = uconvert(s^-1, x)
@inline simplify_rate(x::Quantity{<:Any, dimension(1 / (Pa * s))}) = uconvert(Pa^-1 * s^-1, x)

# Result `x` of a power law `a` in the unit `u`. Unitful turns a floating-point exponent into a rational one that is not
# exact, so the exponents in the dimension of `x` are off by rounding: about 1e-16, or 1e-7 for Float32 parameters. The
# tolerance is far below the last digit of published exponents, so units of `A` that do not fit the law throw.
@inline function result_in_unit(a, x, u)
    residual = dimension(x) / dimension(u)
    all(d -> abs(d.power) <= 1.0e-4, Units.dimension_types(residual)) || throw_result_dimension(a, x, u)
    return ustrip(uconvert(u * upreferred(residual), x)) * u
end

@noinline function throw_result_dimension(a, x, u)
    throw(
        ArgumentError(
            "$(nameof(typeof(a))) \"$(unsafe_string(a.Name))\" gives a result of dimension $(dimension(x)) instead of " *
                "$(dimension(u)); check the units of its parameters, in particular of A, and of the arguments"
        )
    )
end

# Newton steps on the derivatives that a Dual root x carries, for nested Duals up to second order; its value stays.
# `f(x)` returns the residual and its slope.
@inline correct_partials(f::F, x) where {F} = x
@inline function correct_partials(f::F, x::ForwardDiff.Dual) where {F}
    for _ in 1:2
        y, dydx = f(x)
        x -= (y - _plain(y)) / dydx
    end
    return x
end

"""
    find_creep_law(mod::Module, name::AbstractString) -> Union{Function, Nothing}

Law-builder in `mod` whose law `Name` matches `name`, or `nothing`. Used by `param_info`,
since the `isbits` creep structs store the `Name`, not the builder `Function`.
"""
function find_creep_law(mod::Module, name::AbstractString)
    for s in names(mod; all = true, imported = false)
        (s === :eval || s === :include) && continue
        startswith(string(s), "#") && continue
        try
            f = getfield(mod, s)
            f isa Function || continue
            data = first(f())
            nm = data.Name isa Ptr ? unsafe_string(data.Name) : string(data.Name)
            nm == name && return f
        catch
        end
    end
    return nothing
end

# Grain size used by grain-size sensitive creep laws: a runtime keyword `d` overrides the
# grain size `a.d` stored in the law; `d = nothing` (the default) selects the stored value.
# Dispatch on `Nothing` resolves the choice at compile time.
@inline _grain_size(::Type{T}, a, ::Nothing) where {T} = Units._val_precision(T, a.d.val)
@inline _grain_size(::Type{T}, a, d) where {T} = convert_precision(T, d)
# Unitful variant: a runtime `d` must be a length and is converted to m.
@inline _grain_size_units(::Type{T}, a, ::Nothing) where {T} = Units._val_precision(T, a.d.val) * a.d.unit
@inline _grain_size_units(::Type{T}, a, d) where {T} = convert_precision(T, uconvert(m, d))

# Parameter checks for the inner constructors, which every way of building or copying a law passes
# through. `law` is the new law, so its fields are checked after conversion to their stored precision.
function check_positive_parameters(law, names::Vararg{Symbol})
    for name in names
        v = getfield(law, name)
        (NumValue(v) > 0 && isfinite(NumValue(v))) ||
            throw(ArgumentError("$(nameof(typeof(law))) requires a finite $name > 0; got $name = $(UnitValue(v))"))
    end
    return nothing
end

# The prefactor may be zero, which switches the mechanism off. `A` is the value before conversion: a
# nonzero one that the stored precision rounds to zero is an error.
function check_prefactor(law, A)
    v = NumValue(law.A)
    L = nameof(typeof(law))
    (v >= 0 && isfinite(v)) || throw(ArgumentError("$L requires a finite A ≥ 0; got A = $(UnitValue(law.A))"))
    iszero(v) && !iszero(NumValue(A)) &&
        throw(ArgumentError("$L cannot store A = $(UnitValue(A)), which is zero in $(typeof(v))"))
    return nothing
end

function check_finite_parameters(law, names::Vararg{Symbol})
    for name in names
        v = getfield(law, name)
        isfinite(NumValue(v)) ||
            throw(ArgumentError("$(nameof(typeof(law))) requires a finite $name; got $name = $(UnitValue(v))"))
    end
    return nothing
end

# Factors of a product and its partial products: the intermediates of `prod(factors)`.
@inline _intermediates(factors::Tuple) = (factors..., cumprod(factors)...)

@inline _all_normal(::Tuple{}) = true
@inline _all_normal(x::Tuple) = _isnormal(first(x)) && _all_normal(Base.tail(x))

# Value of `kernel(a, x, args...)`, which returns its result and a tuple of intermediates and evaluates
# in the precision of `x`. As with `retry_wider`, the result is recomputed from a wider `x` if it or an
# intermediate leaves the normal range. The kernel must not call back into this function: Julia 1.10
# allocates in such a recursion.
@inline function evaluate_widening(kernel::F, a, x, args::Vararg{Any, N}) where {F, N}
    y, intermediates = kernel(a, x, args...)
    Tc = precision_of(x)
    W = _wider(Tc)
    (W === Tc || !(_needs_wider(y, x) || !_all_normal(intermediates))) && return y
    y_wide, _ = kernel(a, Units.widen_precision(W, x), args...)
    return _narrow_like(y, y_wide)
end

include("DislocationCreep.jl")
include("DiffusionCreep.jl")
include("GrainBoundarySliding.jl")
include("VolumeBoundaryDiffusionCreep.jl")
include("PeierlsCreep.jl")
include("NonLinearPeierlsCreep.jl")
include("CustomRheology.jl")
include("MeltViscosity.jl")
include("HerschelBulkley.jl")
include("MeltWeakening.jl")
include("Suspension.jl")

# Linear viscous rheology ------------------------------------------------
"""
    LinearViscous(η=1e20Pa*s)

Defines a linear viscous creeplaw

The (isotopic) linear viscous rheology is given by
```math
    \\tau_{ij} = 2 \\eta \\dot{\\varepsilon}_{ij}
```
or
```math
    \\dot{\\varepsilon}_{ij} = \\frac{\\tau_{ij}}{2 \\eta}
```

where ``\\eta_0`` is the reference viscosity [Pa*s] at reference strain rate ``\\dot{\\varepsilon}_0``[1/s], and ``n`` the power law exponent [].
"""
@with_kw_noshow struct LinearViscous{T, U} <: AbstractCreepLaw{T}
    η::GeoUnit{T, U} = 1.0e20Pa * s                # viscosity
    η_val::T = 1.0
end
function LinearViscous(η, η_val)
    ηU = convert(GeoUnit, η)
    T = promote_type(typeof(ηU.val), typeof(η_val))
    U = typeof(ηU.unit)
    return LinearViscous{T, U}(GeoUnit{T, U}(T(ηU.val), ηU.unit, ηU.isdimensional), T(η_val))
end

function param_info(a::LinearViscous) # info about the struct
    return MaterialParamsInfo(; Equation = L"\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}")
end

# Calculation routines for linear viscous rheologies
@inline function compute_εII(a::LinearViscous, TauII; kwargs...)
    Tc = precision_of(TauII)
    @unpack_like TauII Tc η = a

    return TauII / η / 2
end

"""

    compute_εII!(EpsII::AbstractArray, s::LinearViscous, TauII::AbstractArray)
"""
function compute_εII!(
        EpsII::AbstractArray{_T, N}, a::LinearViscous, TauII::AbstractArray; kwargs...
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]))
    end

    return nothing
end

@inline function dεII_dτII(a::LinearViscous, TauII; kwargs...)
    Tc = precision_of(TauII)
    @unpack_like TauII Tc η = a

    return inv(2 * η)
end

"""
    compute_τII(s::LinearViscous, EpsII; kwargs...)

Returns second invariant of the stress tensor given a 2nd invariant of strain rate tensor
"""
@inline function compute_τII(a::LinearViscous, EpsII; kwargs...)
    Tc = precision_of(EpsII)
    @unpack_like EpsII Tc η = a

    return 2 * (η * EpsII)
end

function compute_τII!(
        TauII::AbstractArray{_T, N}, a::LinearViscous, EpsII::AbstractArray; kwargs...
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]))
    end

    return nothing
end

@inline function dτII_dεII(a::LinearViscous, EpsII; kwargs...)
    Tc = precision_of(EpsII)
    @unpack_like EpsII Tc η = a

    return 2 * η
end

# Print info
function show(io::IO, g::LinearViscous)
    return print(io, "Linear viscosity: η=$(g.η.val)")
end
#-------------------------------------------------------------------------

# ArrheniusType temperature dependent viscosity --------------------------
# The kernels of this and the following law return the result and its intermediates, for `evaluate_widening`.
# Unitful states, and arrays given to the derivative of a linear law, are evaluated in their own precision.
@inline _evaluate_kernel(kernel::F, a, x, args::Vararg{Any, N}) where {F, N} = evaluate_widening(kernel, a, x, args...)
@inline _evaluate_kernel(kernel::F, a, x::Union{Quantity, AbstractArray}, args::Vararg{Any, N}) where {F, N} = first(kernel(a, x, args...))

"""
    ArrheniusType(; η0 = 1.0NoUnits, E_η = 23.03NoUnits, T_O = 1.0NoUnits, T_η = 1.0NoUnits)

Defines an Arrhenius-type linear viscosity,
```math
    \\eta(T) = \\eta_0 \\exp\\left(\\frac{E_\\eta}{T + T_O} - \\frac{E_\\eta}{T_\\eta + T_O}\\right),
```
where
- ``\\eta_0`` is the viscosity at the reference temperature ``T_\\eta``
- ``E_\\eta`` is the activation energy divided by the gas constant, in the unit of temperature
- ``T_O`` is an offset added to the temperature
- ``T_\\eta`` is the reference temperature.

The (isotropic) linear viscous rheology is given by
```math
    \\tau_{ij} = 2 \\eta \\dot{\\varepsilon}_{ij}
```
or
```math
    \\dot{\\varepsilon}_{ij}  = \\frac{\\tau_{ij}}{2 \\eta }
```

The defaults are dimensionless. For a dimensional law give all four parameters with units, for example
`ArrheniusType(; η0 = 1e20Pa*s, E_η = 6e4K, T_O = 0K, T_η = 1273K)`.

For ``E_\\eta > 0`` the viscosity decreases with temperature. The temperature is passed at runtime, e.g.
`compute_εII(law, τII; T = 1500.0)`, and must satisfy ``T + T_O > 0``; its default is 1. The constructor throws an
`ArgumentError` unless `η0` and `T_η + T_O` are positive and all parameters are finite.
"""
@with_kw_noshow struct ArrheniusType{_T, U1, U2, U3} <: AbstractCreepLaw{_T}
    η0::GeoUnit{_T, U1} = 1.0NoUnits      # Viscosity at the reference temperature
    E_η::GeoUnit{_T, U2} = 23.03NoUnits    # Activation energy divided by the gas constant
    T_O::GeoUnit{_T, U3} = 1.0NoUnits      # Offset temperature
    T_η::GeoUnit{_T, U3} = 1.0NoUnits      # Reference temperature at which the viscosity is η0

    function ArrheniusType{_T, U1, U2, U3}(η0, E_η, T_O, T_η) where {_T, U1, U2, U3}
        law = new{_T, U1, U2, U3}(η0, E_η, T_O, T_η)
        check_positive_parameters(law, :η0)
        check_finite_parameters(law, :E_η, :T_O, :T_η)
        law.T_η.val + law.T_O.val > 0 ||
            throw(ArgumentError("ArrheniusType requires T_η + T_O > 0; got T_η = $(UnitValue(law.T_η)), T_O = $(UnitValue(law.T_O))"))
        return law
    end
end

ArrheniusType(args...) = promote_construct(ArrheniusType, args...)

function param_info(a::ArrheniusType) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"\tau_{ij} = 2 \eta_0 \exp\left(\frac{E_\eta}{T + T_O} - \frac{E_\eta}{T_\eta + T_O}\right) \dot{\varepsilon}_{ij}",
    )
end

# Default temperature: 1, in the unit of the law if the state `x` has one
@inline _unit_temperature(a::ArrheniusType, x) = one(precision(a))
@inline _unit_temperature(a::ArrheniusType, x::Quantity) = one(precision(a)) * a.T_O.unit

# A temperature with a unit is converted to that of the law: °C has an offset and cannot be added to T_O.
@inline _law_temperature(a::ArrheniusType, T) = T
@inline _law_temperature(a::ArrheniusType, T::Quantity) = uconvert(a.T_O.unit, T)

# Viscosity and Arrhenius factor in the precision and units of the state `x`
@inline function _arrhenius_viscosity(a::ArrheniusType, x, T)
    Tc = precision_of(x)
    T = _law_temperature(a, convert_precision(Tc, T))
    @unpack_like x Tc η0, E_η, T_O, T_η = a
    factor = exp(E_η / (T + T_O) - E_η / (T_η + T_O))
    return η0 * factor, factor
end

# Calculation routines for linear viscous rheologies
@inline function compute_εII(a::ArrheniusType, TauII; T = _unit_temperature(a, TauII), kwargs...)
    return simplify_rate(_evaluate_kernel(_εII, a, TauII, T))
end

@inline function _εII(a::ArrheniusType, TauII, T)
    η, factor = _arrhenius_viscosity(a, TauII, T)
    return TauII / (2 * η), (factor, 2 * η)
end

"""

    compute_εII!(EpsII::AbstractArray{_T,N}, s::ArrheniusType, TauII::AbstractArray{_T,N})
"""
function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::ArrheniusType,
        TauII::AbstractArray;
        T = _unit_temperature(a, zero(_T)),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]); T = argument_at(T, i))
    end

    return nothing
end

@inline function dεII_dτII(a::ArrheniusType, TauII; T = _unit_temperature(a, TauII), kwargs...)
    return simplify_rate(_evaluate_kernel(_dεII_dτII, a, TauII, T))
end

@inline function _dεII_dτII(a::ArrheniusType, TauII, T)
    η, factor = _arrhenius_viscosity(a, TauII, T)
    return inv(2 * η), (factor, 2 * η)
end

"""
    compute_τII(s::ArrheniusType, EpsII; kwargs...)

Returns second invariant of the stress tensor given a 2nd invariant of strain rate tensor
"""
@inline function compute_τII(a::ArrheniusType, EpsII; T = _unit_temperature(a, EpsII), kwargs...)
    return _evaluate_kernel(_τII, a, EpsII, T)
end

@inline function _τII(a::ArrheniusType, EpsII, T)
    η, factor = _arrhenius_viscosity(a, EpsII, T)
    τ = 2 * (η * EpsII)
    # At low temperature η overflows, and `Inf * 0` would be `NaN` at zero strain rate, where the stress is zero.
    # The largest finite viscosity keeps the slope of a dual strain rate infinite.
    if isinf(_plain(η)) && iszero(_plain(EpsII))
        τ = oftype(τ, 2 * (floatmax(precision_of(EpsII)) * unit(η) * EpsII))
    end
    return τ, (factor, η)
end

function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::ArrheniusType,
        EpsII::AbstractArray;
        T = _unit_temperature(a, zero(_T)),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, T)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]); T = argument_at(T, i))
    end

    return nothing
end

@inline function dτII_dεII(a::ArrheniusType, EpsII; T = _unit_temperature(a, EpsII), kwargs...)
    return _evaluate_kernel(_dτII_dεII, a, EpsII, T)
end

@inline function _dτII_dεII(a::ArrheniusType, EpsII, T)
    η, factor = _arrhenius_viscosity(a, EpsII, T)
    return 2 * η, (factor, η)
end

# Print info
function show(io::IO, g::ArrheniusType)
    return print(
        io,
        "ArrheniusType: η0 = $(Value(g.η0)), E_η = $(Value(g.E_η)), T_O = $(Value(g.T_O)), T_η = $(Value(g.T_η))",
    )
end

# Powerlaw viscous rheology ----------------------------------------------
"""
    PowerlawViscous(; η0 = 1e18Pa*s, n = 2.0NoUnits, ε0 = 1e-15/s)

Defines a power law viscous creeplaw as:

```math
        \\tau_{II} = \\eta_0 \\dot{\\varepsilon}_0 \\left( \\frac{\\dot{\\varepsilon}_{II}}{\\dot{\\varepsilon}_0} \\right)^n
```
where ``\\eta_0`` is the reference viscosity [Pa*s] and ``\\dot{\\varepsilon}_0`` the reference strain rate [1/s].

The exponent ``n`` is that of the strain rate: the law is shear thinning for ``n < 1``. In
[`DislocationCreep`](@ref) `n` is the exponent of the stress, the inverse of the one here. There is no factor 2 in the formula:
the effective viscosity ``\\tau_{II} / (2 \\dot{\\varepsilon}_{II})`` at ``\\dot{\\varepsilon}_0`` is ``\\eta_0 / 2``.

`compute_εII` and `compute_τII` are inverses of each other for a stress or strain rate that is not negative. The
constructor throws an `ArgumentError` unless `η0`, `n` and `ε0` are positive and finite.
"""
@with_kw_noshow struct PowerlawViscous{T, U1, U2, U3} <: AbstractCreepLaw{T}
    η0::GeoUnit{T, U1} = 1.0e18Pa * s       # reference viscosity
    n::GeoUnit{T, U2} = 2.0 * NoUnits     # powerlaw exponent
    ε0::GeoUnit{T, U3} = 1.0e-15 / s          # reference strainrate

    function PowerlawViscous{T, U1, U2, U3}(η0, n, ε0) where {T, U1, U2, U3}
        law = new{T, U1, U2, U3}(η0, n, ε0)
        check_positive_parameters(law, :η0, :n, :ε0)
        return law
    end
end
PowerlawViscous(a...) = promote_construct(PowerlawViscous, a...)

function param_info(a::PowerlawViscous) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"\tau_{II} = \eta_0 \dot{\varepsilon}_0 \left(\frac{\dot{\varepsilon}_{II}}{\dot{\varepsilon}_0}\right)^n",
    )
end

# Print info
function show(io::IO, g::PowerlawViscous)
    return print(io, "Powerlaw viscosity: η0=$(g.η0.val), n=$(g.n.val), ε0=$(g.ε0.val) ")
end

# Calculation routines for power-law viscous rheologies
@inline compute_εII(a::PowerlawViscous, TauII; kwargs...) = _evaluate_kernel(_εII, a, TauII)

# The ratios are plain numbers for a unitful state too, also where its unit differs from that of the law.
@inline function _εII(a::PowerlawViscous, TauII)
    Tc = precision_of(TauII)
    @unpack_like TauII Tc η0, n, ε0 = a

    r = uconvert(NoUnits, TauII / (η0 * ε0))
    p = @pow r^(1 / n)
    return p * ε0, (r, p)
end

"""
    compute_εII!(EpsII::AbstractArray, a::PowerlawViscous, TauII::AbstractArray)
"""
function compute_εII!(
        EpsII::AbstractArray{_T, N}, a::PowerlawViscous, TauII::AbstractArray; kwargs...
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]))
    end

    return nothing
end

@inline dεII_dτII(a::PowerlawViscous, TauII; kwargs...) = _evaluate_kernel(_dεII_dτII, a, TauII)

@inline function _dεII_dτII(a::PowerlawViscous, TauII)
    Tc = precision_of(TauII)
    @unpack_like TauII Tc η0, n, ε0 = a

    r = uconvert(NoUnits, TauII / (η0 * ε0))
    p = @pow r^((1 - n) / n)
    return p / (n * η0), (r, p)
end

"""
    compute_τII(s::PowerlawViscous, EpsII; kwargs...)

Returns second invariant of the stress tensor given a 2nd invariant of strain rate tensor
"""
@inline compute_τII(a::PowerlawViscous, EpsII; kwargs...) = _evaluate_kernel(_τII, a, EpsII)

@inline function _τII(a::PowerlawViscous, EpsII)
    Tc = precision_of(EpsII)
    @unpack_like EpsII Tc η0, n, ε0 = a

    r = uconvert(NoUnits, EpsII / ε0)
    p = @pow r^n
    return ε0 * η0 * p, (r, p)
end

"""
    compute_τII!(TauII::AbstractArray, a::PowerlawViscous, EpsII::AbstractArray)
"""
function compute_τII!(
        TauII::AbstractArray{_T, N}, a::PowerlawViscous, EpsII::AbstractArray; kwargs...
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]))
    end

    return nothing
end

@inline dτII_dεII(a::PowerlawViscous, EpsII; kwargs...) = _evaluate_kernel(_dτII_dεII, a, EpsII)

@inline function _dτII_dεII(a::PowerlawViscous, EpsII)
    Tc = precision_of(EpsII)
    @unpack_like EpsII Tc η0, n, ε0 = a

    r = uconvert(NoUnits, EpsII / ε0)
    p = @pow r^(n - 1)
    return n * η0 * p, (r, p)
end
#-------------------------------------------------------------------------

# Help info for the calculation routines
"""
    compute_εII(TauII, s::AbstractCreepLaw, p::CreepLawVariables)

Returns the strainrate invariant ``\\dot{\\varepsilon}_{II}`` for a given deviatoric stress
invariant ``\\tau_{II}`` for any of the viscous creep laws implemented.
``p`` is a struct that can hold various parameters (such as ``P``, ``T``) that the creep law
may need for the calculations

```math
    \\dot{\\varepsilon}_{II}   = f( \\tau_{II} )
```

"""
computeCreepLaw_EpsII

"""
    computeCreepLaw_TauII(EpsII, s::AbstractCreepLaw, p::CreepLawVariables)

Returns the deviatoric stress invariant ``\\tau_{II}`` for a given strain rate
invariant ``\\dot{\\varepsilon}_{II}`` for any of the viscous creep laws implemented.
``p`` is a struct that can hold various parameters (such as ``P``, ``T``) that the creep law
may need for the calculations

```math
    \\tau_{II}  = f( \\dot{\\varepsilon}_{II} )
```

"""
computeCreepLaw_TauII
