# This implements viscous creep laws for melt and partially molten rocks
using SpecialFunctions

export LinearMeltViscosity,
    ViscosityPartialMelt_Costa_etal_2009,
    GiordanoMeltViscosity,
    dεII_dτII,
    dτII_dεII,
    compute_εII!,
    compute_εII,
    compute_τII!,
    compute_τII

# Temperature in the unit `u` of the temperatures of a law, and a plain number if the state `x` is one
@inline _melt_temperature(x, T, u) = T
@inline _melt_temperature(x, T::Quantity, u) = ustrip(uconvert(u, T))
@inline _melt_temperature(x::Quantity, T::Quantity, u) = uconvert(u, T)

# Kernels of `evaluate_widening` for the laws whose viscosity `_melt_η` depends on the state only through
# its precision and units. The viscosity can exceed the range of Float32 where the result does not.
@inline function _melt_εII(a, TauII, args::Vararg{Any, N}) where {N}
    η = _melt_η(a, TauII, args...)
    return simplify_rate(TauII / (2 * η)), (η,)
end

@inline function _melt_dεII_dτII(a, TauII, args::Vararg{Any, N}) where {N}
    η = _melt_η(a, TauII, args...)
    return simplify_rate(inv(2 * η)), (η,)
end

@inline function _melt_τII(a, EpsII, args::Vararg{Any, N}) where {N}
    η = _melt_η(a, EpsII, args...)
    τ = 2 * η * EpsII
    # Just above the pole η overflows, and `Inf * 0` would be `NaN` at zero strain rate, where the stress is zero.
    # The largest finite viscosity keeps the slope of a dual strain rate infinite.
    if isinf(_plain(ustrip(η))) && iszero(_plain(EpsII))
        τ = oftype(τ, 2 * (floatmax(precision_of(EpsII)) * unit(η) * EpsII))
    end
    return τ, (η,)
end

@inline _melt_dτII_dεII(a, EpsII, args::Vararg{Any, N}) where {N} = 2 * _melt_η(a, EpsII, args...)

# `η` above the pole, and `NaN` of the same type at and below it; `dT` is the temperature above the pole.
@inline _above_pole(η, dT) = _plain(ustrip(dT)) > 0 ? η : η * precision_of(η)(NaN)

# Linear melt viscosity ------------------------------------------------
"""
    LinearMeltViscosity(; A = -9.6012, B = 1.3374e4K, T0 = 307.8043K, η0 = 1Pas)

Defines a simple temperature-dependent melt viscosity, given by
```math
    \\tau_{ij} = 2 \\eta \\dot{\\varepsilon}_{ij}
```
or
```math
    \\dot{\\varepsilon}_{ij}  = \\frac{\\tau_{ij}}{2 \\eta}
```
where
```math
    \\eta =   \\eta_0 10^{A + \\frac{B}{T - T_0}} ;
```
and ``\\eta_0`` is the scaling viscosity, ``A`` and ``B`` are constants, ``T_0`` is a reference temperature, and ``T`` is the temperature [in K].

The law describes melts at ``T > T_0``. There, with ``B > 0``, the viscosity decreases with temperature from infinity
at ``T_0`` towards ``\\eta_0 10^A``. At ``T \\le T_0`` the viscosity is not defined: the viscosity, the strain rate, the
stress and their derivatives are `NaN`.

Always pass `T`. A call without it takes `T = 1`, which is 1 K for a dimensional law and the characteristic temperature
for a nondimensional one. That call returns `NaN` only if ``T_0`` is at or above this temperature, and otherwise a
finite number without a warning, as for the rhyolite below.

The constructor throws an `ArgumentError` unless `η0` is positive and all parameters are finite.

Typical parameters for basalt (default) are: `A = -9.6012`, `B = 1.3374e+04K`, `T0 = 307.8043K` and `η0 = 1Pas`.

Typical parameters for rhyolite are: `A = -8.1590`, `B = 2.4050e+04K`, `T0 = -430.9606K` and `η0 = 1Pas`.
"""
@with_kw_noshow struct LinearMeltViscosity{T, U, U1, U2} <: AbstractCreepLaw{T}
    A::GeoUnit{T, U} = -9.6012NoUnits
    B::GeoUnit{T, U1} = 1.3374e+4K
    T0::GeoUnit{T, U1} = 307.8043K          # reference T
    η0::GeoUnit{T, U2} = 1Pas               # scaling viscosity

    function LinearMeltViscosity{T, U, U1, U2}(A, B, T0, η0) where {T, U, U1, U2}
        law = new{T, U, U1, U2}(A, B, T0, η0)
        check_finite_parameters(law, :A, :B, :T0)
        check_positive_parameters(law, :η0)
        return law
    end
end
LinearMeltViscosity(args...) = promote_construct(LinearMeltViscosity, args...)

function param_info(a::LinearMeltViscosity) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}; \eta=\eta_0 10^{A + \frac{B}{T - T_0}}",
    )
end

# Viscosity in the precision and units of the state `x`
@inline function _melt_η(a::LinearMeltViscosity, x, T)
    Tc = precision_of(x)
    T = convert_precision(Tc, _melt_temperature(x, T, a.T0.unit))
    @unpack_like x Tc A, B, T0, η0 = a
    return _above_pole(η0 * 10^(A + (B / (T - T0))), T - T0)
end

# Calculation routine
@inline compute_εII(a::LinearMeltViscosity, TauII; T = one(precision(a)), kwargs...) =
    evaluate_widening(_melt_εII, a, TauII, T)
@inline compute_εII(a::LinearMeltViscosity, TauII::Quantity; T = 1K, kwargs...) =
    first(_melt_εII(a, TauII, T))

"""
    compute_εII!(EpsII::AbstractArray{_T,N}, s::LinearMeltViscosity, TauII::AbstractArray{_T,N}; T, kwargs...)
"""
@inline function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::LinearMeltViscosity,
        TauII::AbstractArray;
        T = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]); T = argument_at(T, i))
    end

    return nothing
end

@inline dεII_dτII(a::LinearMeltViscosity, TauII; T = one(precision(a)), kwargs...) =
    evaluate_widening(_melt_dεII_dτII, a, TauII, T)
@inline dεII_dτII(a::LinearMeltViscosity, TauII::Quantity; T = 1K, kwargs...) =
    first(_melt_dεII_dτII(a, TauII, T))

"""
    compute_τII(s::LinearMeltViscosity, EpsII; kwargs...)

Returns second invariant of the stress tensor given a 2nd invariant of strain rate tensor
"""
@inline compute_τII(a::LinearMeltViscosity, EpsII; T = one(precision(a)), kwargs...) =
    evaluate_widening(_melt_τII, a, EpsII, T)
@inline compute_τII(a::LinearMeltViscosity, EpsII::Quantity; T = 1K, kwargs...) =
    first(_melt_τII(a, EpsII, T))

function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::LinearMeltViscosity,
        EpsII::AbstractArray;
        T = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, T)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]); T = argument_at(T, i))
    end

    return nothing
end

@inline dτII_dεII(a::LinearMeltViscosity, EpsII; T = one(precision(a)), kwargs...) = _melt_dτII_dεII(a, EpsII, T)
@inline dτII_dεII(a::LinearMeltViscosity, EpsII::Quantity; T = 1K, kwargs...) = _melt_dτII_dεII(a, EpsII, T)

# Print info
function show(io::IO, g::LinearMeltViscosity)
    return print(
        io,
        "Linear melt viscosity: η=$(UnitValue(g.η0)) * 10^($(UnitValue(g.A)) + ($(UnitValue(g.B)) / (T - $(UnitValue(g.T0)))))",
    )
end
#-------------------------------------------------------------------------

#-------------------------------------------------------------------------
"""
    ViscosityPartialMelt_Costa_etal_2009(η = LinearMeltViscosity(), ε0 = 1/s)
    ViscosityPartialMelt_Costa_etal_2009(; η = LinearMeltViscosity(), ε0 = 1/s)

The viscosity of a partially molten rock depends on the melt viscosity, melt fraction and strainrate.

This implements a parameterisation of Costa et al. [2009]. The characteristic strain rate `ε0` must be finite and
positive, otherwise the constructor throws an `ArgumentError`.

Reference
===
Costa, A., Caricchi, L., Bagdassarov, N., 2009. A model for the rheology of particle‐bearing suspensions and partially molten rocks. Geochem Geophys Geosyst 10, 2008GC002138. https://doi.org/10.1029/2008GC002138

"""
@with_kw_noshow struct ViscosityPartialMelt_Costa_etal_2009{T, U, S1 <: AbstractCreepLaw} <:
    AbstractCreepLaw{T}
    η::S1 = LinearMeltViscosity()     # Basalt melt viscosity
    ε0::GeoUnit{T, U} = 1.0 / s                           # characteristic strainrate

    function ViscosityPartialMelt_Costa_etal_2009{T, U, S1}(η, ε0) where {T, U, S1 <: AbstractCreepLaw}
        law = new{T, U, S1}(η, ε0)
        check_positive_parameters(law, :ε0)
        return law
    end
end
ViscosityPartialMelt_Costa_etal_2009(melt_viscosity::AbstractCreepLaw) =
    ViscosityPartialMelt_Costa_etal_2009(; η = melt_viscosity)
ViscosityPartialMelt_Costa_etal_2009(melt_viscosity::AbstractCreepLaw, ε0::Number) =
    ViscosityPartialMelt_Costa_etal_2009(melt_viscosity, convert(GeoUnit, ε0))
function param_info(a::ViscosityPartialMelt_Costa_etal_2009) # info about the struct
    return MaterialParamsInfo(;
        Equation = L"Costa et al. (2009) effective viscosity parameterisation"
    )
end

# viscosity correction; where c_vf=crystal volume fraction and strain_rate is the strainrate in s^-1
function viscosity_correction(c_vf, Strain_Rate)
    Tc = precision_of(Strain_Rate)
    c_vf = convert_precision(Tc, c_vf)
    # The tanh fits saturate long before floatmin; the floor keeps log10 finite
    # at zero strain rate, so its derivative there is zero instead of NaN.
    θ = log10(max(Strain_Rate, floatmin(Tc)))
    ϕ_max = Tc(0.066499) * tanh(Tc(0.913424) * θ + Tc(3.850623)) + Tc(0.591806)
    δ = Tc(-6.301095) * tanh(Tc(0.818496) * θ + Tc(2.86)) + Tc(7.462405)
    α = Tc(-0.000378) * tanh(Tc(1.148101) * θ + Tc(3.92)) + Tc(0.999572)
    γ = Tc(3.987815) * tanh(Tc(0.8908) * θ + Tc(3.24)) + Tc(5.099645)
    num = 1 + (c_vf / ϕ_max)^δ
    x = sqrt(Tc(π)) * c_vf / (2 * α * ϕ_max) * (1 + (c_vf / ϕ_max)^γ)
    den = (1 - α * erf(x))^(5 // 2 * ϕ_max)
    mu_r = num / den
    return mu_r
end

# Calculation routine
@inline function compute_εII(
        a::ViscosityPartialMelt_Costa_etal_2009, TauII; ϕ = one(precision(a)), kwargs...
    )
    Tc = precision_of(TauII)
    ϕ = convert_precision(Tc, ϕ)
    # melt viscosity
    ε = compute_εII(a.η, TauII, kwargs)
    η_melt = TauII / (2 * ε)
    # viscosity correction factor
    @unpack_like ε Tc ε0 = a
    ηr = viscosity_correction(1 - ϕ, convert_precision(Tc, ε / ε0))
    η = ηr * η_melt
    return TauII / (2 * η)
end

"""
    compute_εII!(EpsII::AbstractArray{_T,N}, s::ViscosityPartialMelt_Costa_etal_2009, TauII::AbstractArray{_T,N}; T, kwargs...)
"""
@inline function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::ViscosityPartialMelt_Costa_etal_2009,
        TauII::AbstractArray;
        ϕ = one(_T),
        T = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, ϕ, T)
        EpsII[i] = compute_εII(
            a,
            convert_precision(_T, TauII[i]);
            ϕ = argument_at(ϕ, i),
            T = argument_at(T, i),
        )
    end

    return nothing
end

"""
    compute_τII(s::ViscosityPartialMelt_Costa_etal_2009, EpsII; kwargs...)

Returns second invariant of the stress tensor given a 2nd invariant of strain rate tensor
"""
@inline function compute_τII(
        a::ViscosityPartialMelt_Costa_etal_2009, EpsII; ϕ = one(precision(a)), kwargs...
    )
    Tc = precision_of(EpsII)
    ϕ = convert_precision(Tc, ϕ)
    # melt viscosity
    τ = compute_τII(a.η, EpsII, kwargs)
    η_melt = τ / (2 * EpsII)
    # viscosity correction factor
    @unpack_val Tc ε0 = a
    ηr = viscosity_correction(1 - ϕ, convert_precision(Tc, EpsII / ε0))
    η = ηr * η_melt
    return 2 * η * EpsII
end

@inline function compute_τII(
        a::ViscosityPartialMelt_Costa_etal_2009, EpsII::Quantity; ϕ = 1.0, kwargs...
    )

    Tc = precision_of(EpsII)
    ϕ = convert_precision(Tc, ϕ)
    # melt viscosity
    τ = compute_τII(a.η, EpsII, kwargs)
    η_melt = τ / (2 * EpsII)

    # viscosity correction factor
    @unpack_units Tc ε0 = a
    ηr = viscosity_correction(1 - ϕ, convert_precision(Tc, EpsII / ε0))

    η = ηr * η_melt
    return 2 * η * EpsII
end

function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::ViscosityPartialMelt_Costa_etal_2009,
        EpsII::AbstractArray;
        ϕ = one(_T),
        T = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, ϕ, T)
        TauII[i] = compute_τII(
            a,
            convert_precision(_T, EpsII[i]);
            ϕ = argument_at(ϕ, i),
            T = argument_at(T, i),
        )
    end

    return nothing
end

#use AD to compute derivatives
@inline function dεII_dτII(a::ViscosityPartialMelt_Costa_etal_2009, τII; args...)
    return ForwardDiff.derivative(τII -> compute_εII(a, τII; args...), τII)
end

@inline function dτII_dεII(a::ViscosityPartialMelt_Costa_etal_2009, εII; args...)
    return ForwardDiff.derivative(εII -> compute_τII(a, εII; args...), εII)
end

# Print info
function show(io::IO, g::ViscosityPartialMelt_Costa_etal_2009)
    return print(
        io,
        "Viscosity of partially molten rocks (after Costa et al. [2009]) using melt viscosity: η=$(g.η)",
    )
end
#-------------------------------------------------------------------------
"""
    GiordanoMeltViscosity(; oxd_wt = oxd_wt, η0=1Pas)

Defines the melt viscosity model after Giordano et al. (2008) given by
```math
    \\tau_{ij} = 2 \\eta \\dot{\\varepsilon}_{ij}
```
or
```math
    \\dot{\\varepsilon}_{ij}  = \\frac{\\tau_{ij}}{2 \\eta}
```
where
```math
    \\eta = \\eta_0 10^{\\max\\left(-6, AT + \\frac{BT}{T - CT}\\right)}
```
with ``AT = -4.55``. ``BT`` and ``CT`` [K] are derived from the melt composition in mol%; passing either as a keyword
throws an `ArgumentError`.

The law describes melts at ``T > CT``. There, with ``BT > 0`` as in natural melts, the viscosity decreases with
temperature from infinity at ``CT`` towards ``\\eta_0 10^{AT}``. The floor ``10^{-6}`` of ``\\eta/\\eta_0`` is below
``10^{AT}`` for the default ``AT``, so it is reached only by laws with ``AT < -6``, at high temperature.
At ``T \\le CT`` the viscosity is not defined and the floor does not apply: the viscosity, the strain rate, the
stress and their derivatives are `NaN`.

Always pass `T`. A call without it takes `T = 1`, which is 1 K for a dimensional law and the characteristic temperature
for a nondimensional one. That call returns `NaN` only if ``CT``, which depends on the water content, is at or above
this temperature, and otherwise a finite number without a warning.

## Parameters
- `oxd_wt::NTuple{9,T}`: Melt composition as 9-element Tuple containing concentrations
            in [wt%] of the following oxides ordered in the exact sequence \n
            (SiO2 TiO2 Al2O3 FeO MgO CaO Na2O K2O H2O) \n
            Default values are for a hydrous N-MORB melt. The first eight oxides are
            normalized so that all nine sum to 100 wt%.

The constructor throws an `ArgumentError` unless `η0` and the molar weights are positive, no concentration is
negative, the first eight do not all vanish, H2O does not exceed 100 wt%, and all parameters are finite.

`compute_εII`/`compute_τII` (and their derivatives) also accept an `mH2O`
keyword (melt water content, mass fraction between 0 and 1) that overrides the struct's own
`oxd_wt[9]` for that call, recomputing only the water-dependent aggregates. The
in-place versions accept a number or an array. Outside [0, 1] the results are `NaN`, as they are at ``T \\le CT``.
Otherwise `mH2O` is accepted as given: GeoParams does not check it for consistency
with any `Solubility` or other closure's dissolved-water output — that is
the caller's/solver's responsibility.

## Reference
- Giordano D, Russell JK, & Dingwell DB (2008). Viscosity of Magmatic Liquids: A Model. Earth & Planetary Science Letters, 271, 123-134. (https://dx.doi.org/10.1016/j.epsl.2008.03.038)

"""
struct GiordanoMeltViscosity{T, T1, T2, U, U1, U2} <: AbstractCreepLaw{T}
    oxd_wt::NTuple{9, T} # SiO2 TiO2 Al2O3 FeO MgO CaO Na2O K2O H2O
    MW::NTuple{9, T} # Molar weights
    bb::NTuple{10, T1} # model constants
    cc::NTuple{7, T2}  # model constants
    AT::GeoUnit{T, U}
    BT::GeoUnit{T, U1}
    CT::GeoUnit{T, U1}
    η0::GeoUnit{T, U2} # scaling viscosity

    function GiordanoMeltViscosity(;
            oxd_wt = (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0),
            MW = (60.0843, 79.8658, 101.961276, 71.8444, 40.3044, 56.0774, 61.97894, 94.196, 18.01528), # Molar weights
            bb = (159.56, -173.34, 72.13, 75.69, -38.98, -84.08, 141.54, -2.43, -0.91, 17.62) .* K,
            cc = (2.75, 15.72, 8.32, 10.2, -12.29, -99.54, 0.3) .* K,
            AT = -4.55NoUnits,
            BT = nothing,
            CT = nothing,
            η0 = 1Pas
        )
        isnothing(BT) && isnothing(CT) ||
            throw(ArgumentError("GiordanoMeltViscosity: BT and CT are derived from the composition oxd_wt and cannot be set; got BT = $BT, CT = $CT"))
        check_melt_composition(oxd_wt, MW)

        ATU = convert(GeoUnit, AT)
        η0U = convert(GeoUnit, η0)

        bbU = ntuple(i -> convert(GeoUnit, bb[i]), 10)
        ccU = ntuple(i -> convert(GeoUnit, cc[i]), 7)

        # BT and CT carry the unit of the coefficients, also where these are nondimensional
        T = float(promote_type(map(typeof, oxd_wt)...))
        BT, CT = calculate_BT_CT(convert(NTuple{9, T}, oxd_wt), MW, unpack_vals(bbU), unpack_vals(ccU))
        BTU = GeoUnit(BT, first(bbU).unit, first(bbU).isdimensional)
        CTU = GeoUnit(CT, first(ccU).unit, first(ccU).isdimensional)

        T1 = eltype(bbU)
        T2 = eltype(ccU)
        U = typeof(ATU).types[2]
        U1 = typeof(BTU).types[2]
        U2 = typeof(η0U).types[2]

        law = new{T, T1, T2, U, U1, U2}(oxd_wt, MW, bbU, ccU, ATU, BTU, CTU, η0U)
        check_finite_parameters(law, :AT, :BT, :CT)
        check_positive_parameters(law, :η0)
        return law
    end

    # Rebuilds a law from its fields; BT and CT are derived again.
    function GiordanoMeltViscosity(oxd_wt, MW, bb, cc, AT, BT, CT, η0)
        return GiordanoMeltViscosity(; oxd_wt, MW, bb, cc, AT, η0)
    end

end

function param_info(a::GiordanoMeltViscosity) # info about the struct
    return MaterialParamsInfo(; Equation = L"\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}; \eta=\eta_0 10^{AT + \frac{BT}{T - CT}}")
end

function check_melt_composition(oxd_wt, MW)
    (oxd_wt isa NTuple{9, Real} && all(x -> 0 <= x < Inf, oxd_wt) && any(>(0), oxd_wt[1:8]) && oxd_wt[9] <= 100) ||
        throw(ArgumentError("GiordanoMeltViscosity requires oxd_wt to hold 9 finite concentrations ≥ 0 in wt%, the first eight not all zero and H2O ≤ 100; got oxd_wt = $oxd_wt"))
    all(x -> 0 < x < Inf, MW) ||
        throw(ArgumentError("GiordanoMeltViscosity requires finite molar weights MW > 0; got MW = $MW"))
    return nothing
end

# Parameters BT and CT of a melt with the concentrations `oxd_wt` in wt%
function calculate_BT_CT(oxd_wt, MW, bb, cc)
    tmp = ntuple(i -> oxd_wt[i], Val(8))
    sum_oxd_wt = sum(tmp)
    α = (100 - oxd_wt[9]) / sum_oxd_wt
    oxd_wt_norm = (
        @.(tmp * α)...,
        oxd_wt[9],
    )
    oxd_mol = oxd_wt_norm ./ MW
    oxd_mol = oxd_mol ./ sum(oxd_mol) .* 100
    # Load composition-basis matrix for multiplication against model-coefficients
    siti = oxd_mol[1] + oxd_mol[2]
    tial = oxd_mol[2] + oxd_mol[3]
    fmm = oxd_mol[4] + oxd_mol[5]
    nak = oxd_mol[7] + oxd_mol[8]
    b1 = siti
    b2 = oxd_mol[3]
    b3 = oxd_mol[4]
    b4 = oxd_mol[5]
    b5 = oxd_mol[6]
    b6 = oxd_mol[7] + oxd_mol[9]
    b7 = oxd_mol[9] + log(1 + oxd_mol[9])
    b12 = siti * fmm
    b13 = (siti + oxd_mol[3]) * (nak + oxd_mol[9])
    b14 = oxd_mol[3] * nak

    c1 = oxd_mol[1]
    c2 = tial
    c3 = fmm
    c4 = oxd_mol[6]
    c5 = nak
    c6 = log(1 + oxd_mol[9])
    c11 = (oxd_mol[3] + fmm + oxd_mol[6]) * (nak + oxd_mol[9])
    bcf = (b1, b2, b3, b4, b5, b6, b7, b12, b13, b14)
    ccf = (c1, c2, c3, c4, c5, c6, c11)

    BT = sum(bb .* bcf)
    CT = sum(cc .* ccf)
    return BT, CT
end

# Viscosity in the precision and units of the state `x`. BT and CT are recomputed only for a water
# content `mH2O` (mass fraction) other than the stored one. Outside [0, 1] the viscosity is `NaN`; there the
# composition is evaluated without water, since `calculate_BT_CT` takes the logarithm of the water content.
@inline function _melt_η(a::GiordanoMeltViscosity, x, T, mH2O)
    Tc = precision_of(x)
    T = convert_precision(Tc, _melt_temperature(x, T, a.CT.unit))
    mH2O = convert_precision(Tc, mH2O)
    in_range = 0 <= _plain(mH2O) <= 1
    mH2O = ifelse(in_range, mH2O, zero(mH2O))
    @unpack_like x Tc AT, BT, CT, η0 = a
    if mH2O != convert_precision(Tc, a.oxd_wt[9] / 100)
        oxd_wt = convert_precision(Tc, (a.oxd_wt[1:8]..., 100 * mH2O))
        bb, cc = x isa Quantity ? convert_precision(Tc, (unpack_units(a.bb), unpack_units(a.cc))) :
            (unpack_vals(Tc, a.bb), unpack_vals(Tc, a.cc))
        BT, CT = calculate_BT_CT(oxd_wt, convert_precision(Tc, a.MW), bb, cc)
    end
    η = _above_pole(η0 * exp10(max(-6, AT + BT / (T - CT))), T - CT)
    return in_range ? η : η * Tc(NaN)
end

#calculation routine
@inline compute_εII(a::GiordanoMeltViscosity, TauII; T = one(precision(a)), mH2O = a.oxd_wt[9] / 100, kwargs...) =
    evaluate_widening(_melt_εII, a, TauII, T, mH2O)
@inline compute_εII(a::GiordanoMeltViscosity, TauII::Quantity; T = 1K, mH2O = a.oxd_wt[9] / 100, kwargs...) =
    first(_melt_εII(a, TauII, T, mH2O))

"""
    compute_εII!(EpsII::AbstractArray{_T,N}, s::GiordanoMeltViscosity, TauII::AbstractArray{_T,N}; T, mH2O, kwargs...)
"""
@inline function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::GiordanoMeltViscosity,
        TauII::AbstractArray;
        T = one(_T),
        mH2O = a.oxd_wt[9] / 100,
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T, mH2O)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]); T = argument_at(T, i), mH2O = argument_at(mH2O, i))
    end
    return nothing
end

@inline dεII_dτII(a::GiordanoMeltViscosity, TauII; T = one(precision(a)), mH2O = a.oxd_wt[9] / 100, kwargs...) =
    evaluate_widening(_melt_dεII_dτII, a, TauII, T, mH2O)
@inline dεII_dτII(a::GiordanoMeltViscosity, TauII::Quantity; T = 1K, mH2O = a.oxd_wt[9] / 100, kwargs...) =
    first(_melt_dεII_dτII(a, TauII, T, mH2O))

"""
    compute_τII(s::GiordanoMeltViscosity, EpsII; kwargs...)

Returns second invariant of the stress tensor given a 2nd invariant of strain rate tensor
"""
@inline compute_τII(a::GiordanoMeltViscosity, EpsII; T = one(precision(a)), mH2O = a.oxd_wt[9] / 100, kwargs...) =
    evaluate_widening(_melt_τII, a, EpsII, T, mH2O)
@inline compute_τII(a::GiordanoMeltViscosity, EpsII::Quantity; T = 1K, mH2O = a.oxd_wt[9] / 100, kwargs...) =
    first(_melt_τII(a, EpsII, T, mH2O))

@inline function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::GiordanoMeltViscosity,
        EpsII::AbstractArray;
        T = one(_T),
        mH2O = a.oxd_wt[9] / 100,
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, T, mH2O)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]); T = argument_at(T, i), mH2O = argument_at(mH2O, i))
    end
    return nothing
end

@inline dτII_dεII(a::GiordanoMeltViscosity, EpsII; T = one(precision(a)), mH2O = a.oxd_wt[9] / 100, kwargs...) =
    _melt_dτII_dεII(a, EpsII, T, mH2O)
@inline dτII_dεII(a::GiordanoMeltViscosity, EpsII::Quantity; T = 1K, mH2O = a.oxd_wt[9] / 100, kwargs...) =
    _melt_dτII_dεII(a, EpsII, T, mH2O)

# Print info
function show(io::IO, g::GiordanoMeltViscosity)
    return print(
        io,
        "GiordanoMeltViscosity: η= $(UnitValue(g.η0)) * 10^(AT + BT / (T - CT)) with Oxide Comp $(g.oxd_wt)",
    )
end
#-------------------------------------------------------------------------
