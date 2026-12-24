# This implements viscous creep laws and routines to compute with them
#
# Note that various simple creep laws are defined in this file;
# more complex ones (such as DislocationCreep) are in separate files
# in the same directory
#
# In case you want to add new creep laws, have a look at how the ones
# here are implemented. Please add tests as well!

# include("Data/DislocationCreep_data.jl")

export DislocationCreep,
    Transform_DislocationCreep,
    remove_tensor_correction,
    dεII_dτII,
    dτII_dεII

# Dislocation Creep ------------------------------------------------
"""
    DislocationCreep(; n = 1NoUnits, r = 0NoUnits, A = 1.5e6Pa^(-n - r) / s, E = 476kJ/mol, V = 6e-6m^3/mol, R = 8.3145J/mol/K, Apparatus = AxialCompression)

Defines the flow law parameter of a dislocation creep law.

The (isotropic) dislocation creep law, as used by experimentalists, is given by
```math
     \\dot{\\gamma} = A \\sigma_\\mathrm{d}^n f_\\mathrm{H2O}^r \\exp\\left(-\\frac{E+PV}{RT}\\right)
```
where
- ``n`` is the power law exponent
- ``r`` is the exponent of fugacity dependence
- ``A`` is a pre-exponential factor ``[\\mathrm{MPa}^{-(n+r)}s^{-1}]``; the water fugacity ``f_\\mathrm{H2O}`` is a stress (if manually defined, ``n`` and ``r`` must be either pre-defined or substituted)
- ``E`` is the activation energy ``\\mathrm{[kJ/mol]}``
- ``V`` is the activation volume ``\\mathrm{[m^3/mol]}``
- ``\\dot{\\gamma}`` is the strain rate ``\\mathrm{[1/s]}``
- ``\\sigma_\\mathrm{d}`` is the differential stress ``\\mathrm{[MPa]}`` which are converted into second invariants using the `Apparatus` variable that can be
either `AxialCompression`, `SimpleShear` or `Invariant`. If the flow law parameters are already given as a function of second invariants, choose `Apparatus=Invariant`.

The constructor throws an `ArgumentError` unless `n` and `R` are positive, `A` is not negative and all parameters are
finite. It does not compare the unit of `A` with the exponents. `nondimensionalize` scales `A` by its unit, so a law
is only scaled consistently if `A` carries `Pa^(-n - r) / s`, or `Pa^-n / s` for a
law written with a dimensionless water content in place of the fugacity.

`A = 0` switches the mechanism off: the strain rate and `dεII_dτII` are zero at any finite stress
(for `n < 1`, `dεII_dτII` is `NaN` at zero stress), and `compute_τII` returns `Inf` for a positive strain
rate and `NaN` for a strain rate of zero.

`compute_εII` and `compute_τII` are inverses of each other for `A > 0`, `T > 0` (in Kelvin), `f > 0`
and a positive stress or strain rate. With `f = 0` and `r > 0` the strain rate is zero at any stress, and
`compute_τII` returns `Inf`.

# Example
```jldoctest
julia> x2 = DislocationCreep(n=3)
DislocationCreep: Name = , n=3.0, r=0.0, A=1.5e6 Pa⁻³·⁰ s⁻¹·⁰, E=476000.0 J mol⁻¹·⁰, V=6.0e-6 m³·⁰ mol⁻¹·⁰, FT=1.7320508075688772, FE=1.1547005383792517, Apparatus=1
```
"""
struct DislocationCreep{T, U1, U2, U3, U4, U5} <: AbstractCreepLaw{T}
    Name::Ptr{UInt8}
    n::GeoUnit{T, U1} # power-law exponent
    r::GeoUnit{T, U1} # exponent of water-fugacity
    A::GeoUnit{T, U2} # material specific rheological parameter
    E::GeoUnit{T, U3} # activation energy
    V::GeoUnit{T, U4} # activation volume
    R::GeoUnit{T, U5} # universal gas constant
    Apparatus::Int8 # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant
    FT::T # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant
    FE::T # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant

    function DislocationCreep(;
            Name = "",
            n = 1NoUnits,
            r = 0NoUnits,
            A = 1.5e6Pa^(-n - r) / s,
            E = 476.0e3J / mol,
            V = 6.0e-6m^3 / mol,
            R = 8.3145J / mol / K,
            Apparatus = AxialCompression,
        )
        # Corrections from lab experiments
        FT, FE = CorrectionFactor(Apparatus)
        # Convert to GeoUnits
        nU = convert(GeoUnit, rat2float(n))
        rU = convert(GeoUnit, r)
        AU = convert(GeoUnit, A)
        EU = convert(GeoUnit, E)
        VU = convert(GeoUnit, V)
        RU = convert(GeoUnit, R)
        # Extract struct types
        T = typeof(nU).types[1]
        U1 = typeof(nU).types[2]
        U2 = typeof(AU).types[2]
        U3 = typeof(EU).types[2]
        U4 = typeof(VU).types[2]
        U5 = typeof(RU).types[2]
        name = pointer(ptr2string(Name))
        # Create struct
        law = new{T, U1, U2, U3, U4, U5}(
            name, nU, rU, AU, EU, VU, RU, Int8(Apparatus), FT, FE
        )
        check_positive_parameters(law, :n, :R)
        check_prefactor(law, AU)
        check_finite_parameters(law, :r, :E, :V)
        return law
    end

    function DislocationCreep(Name, n, r, A, E, V, R, Apparatus, FT, FE)
        return DislocationCreep(;
            Name = Name, n = n, r = r, A = A, E = E, V = V, R = R, Apparatus = Apparatus
        )
    end
end

"""
    s = remove_tensor_correction(s::DislocationCreep)

Removes the tensor correction of the creeplaw, which is useful to compare the implemented creeplaws
with the curves of the original publications, as those publications usually do not transfer their data to tensor format
"""
function remove_tensor_correction(s::DislocationCreep)
    name = ptr2string(s.Name)

    return DislocationCreep(;
        Name = name, n = s.n, r = s.r, A = s.A, E = s.E, V = s.V, R = s.R, Apparatus = Invariant
    )
end

# Calculation routines for linear viscous rheologies
# All inputs must be non-dimensionalized (or converted to consistent units) GeoUnits
@inline function compute_εII(
        a::DislocationCreep,
        TauII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        args...,
    )
    return evaluate_widening(_εII, a, TauII, T, P, f)
end

@inline function _εII(a::DislocationCreep, TauII, T, P, f)
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    factors = @pow (A, (TauII * FT)^n, f^r, exp(-(E + P * V) / (R * T)))
    ε = prod(factors) / FE
    return ε, _intermediates(factors)
end

@inline function compute_εII(
        a::DislocationCreep, TauII::Quantity; T = 1K, P = 0Pa, f = 1NoUnits, args...
    )
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_units Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    ε = @pow A * (TauII * FT)^n * f^r * exp(-(E + P * V) / (R * T)) / FE

    return result_in_unit(a, ε, s^-1)
end

function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::DislocationCreep,
        TauII::AbstractArray;
        P = zero(_T),
        T = one(_T),
        f = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T, P, f)
        EpsII[i] = compute_εII(
            a,
            convert_precision(_T, TauII[i]);
            T = argument_at(T, i),
            P = argument_at(P, i),
            f = argument_at(f, i),
        )
    end

    return nothing
end

@inline function dεII_dτII(
        a::DislocationCreep,
        TauII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        args...,
    )
    return evaluate_widening(_dεII_dτII, a, TauII, T, P, f)
end

@inline function _dεII_dτII(a::DislocationCreep, TauII, T, P, f)
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    factors = @pow ((FT * TauII)^(n - 1), f^r, A, FT, n, exp(-(E + P * V) / (R * T)), inv(FE))
    dε = prod(factors)
    return dε, _intermediates(factors)
end

@inline function dεII_dτII(
        a::DislocationCreep, TauII::Quantity; T = 1K, P = 0Pa, f = 1NoUnits, args...
    )
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_units Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    dε = @pow (FT * TauII)^(n - 1) *
        f^r *
        A *
        FT *
        n *
        exp(-(E + P * V) / (R * T)) *
        inv(FE)

    return result_in_unit(a, dε, Pa^-1 * s^-1)
end

"""
    compute_τII(a::DislocationCreep, EpsII; P, T, f, args...)

Computes the stress for a Dislocation creep law given a certain strain rate

"""
@inline function compute_τII(
        a::DislocationCreep,
        EpsII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        args...,
    )
    return evaluate_widening(_τII, a, EpsII, T, P, f)
end

@inline function _τII(a::DislocationCreep, EpsII, T, P, f)
    Tc = precision_of(EpsII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, A, E, V, R = a

    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)
    _n = inv(n)

    factors = @pow (A^-_n, (EpsII * FE)^_n, f^(-r * _n), exp((E + P * V) / (n * R * T)))
    τ = prod(factors) / FT
    return τ, (A, _intermediates(factors)...)
end

@inline function compute_τII(
        a::DislocationCreep, EpsII::Quantity; P = 0Pa, T = 1K, f = 1NoUnits, args...
    )
    Tc = precision_of(EpsII)
    P, T, f = convert_precision(Tc, P), convert_precision(Tc, T), convert_precision(Tc, f)
    @unpack_units Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)
    _n = inv(n)

    τ = @pow A^-_n * f^(-r * _n) * (EpsII * FE)^_n * exp((E + P * V) / (n * R * T)) / FT

    return result_in_unit(a, τ, Pa)
end

"""
    compute_τII!(TauII::AbstractArray{_T,N}, a::DislocationCreep, EpsII::AbstractArray;
        P = zero(_T),
        T = one(_T),
        f = one(_T))

Computes the deviatoric stress invariant for a dislocation creep law.

Each of `P`, `T`, and `f` may be a scalar, applied to every element, or an array
indexed alongside `EpsII`.
"""
function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::DislocationCreep,
        EpsII::AbstractArray;
        T = one(_T),
        P = zero(_T),
        f = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, T, P, f)
        TauII[i] = compute_τII(
            a,
            convert_precision(_T, EpsII[i]);
            T = argument_at(T, i),
            P = argument_at(P, i),
            f = argument_at(f, i),
        )
    end

    return nothing
end

@inline function dτII_dεII(
        a::DislocationCreep,
        EpsII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        args...,
    )
    return evaluate_widening(_dτII_dεII, a, EpsII, T, P, f)
end

@inline function _dτII_dεII(a::DislocationCreep, EpsII, T, P, f)
    Tc = precision_of(EpsII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)
    _n = inv(n)

    factors = @pow (FE, A^-_n, f^(-r * _n), (EpsII * FE)^(_n - 1), exp((E + P * V) / (R * T * n)))
    dτ = prod(factors) / (FT * n)
    return dτ, (A, _intermediates(factors)...)
end

@inline function dτII_dεII(
        a::DislocationCreep, EpsII::Quantity; P = 0Pa, T = 1K, f = 1NoUnits, args...
    )
    Tc = precision_of(EpsII)
    P, T, f = convert_precision(Tc, P), convert_precision(Tc, T), convert_precision(Tc, f)
    @unpack_units Tc n, r, A, E, V, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)
    _n = inv(n)

    dτ = @pow (
        FE * A^-_n * f^(-r * _n) * (EpsII * FE)^(_n - 1) * exp((E + P * V) / (R * T * n))
    ) / (FT * n)

    return result_in_unit(a, dτ, Pa * s)
end

# Print info
function show(io::IO, g::DislocationCreep)
    return print(
        io,
        "DislocationCreep: Name = $(unsafe_string(g.Name)), n=$(Value(g.n)), r=$(Value(g.r)), A=$(Value(g.A)), E=$(Value(g.E)), V=$(Value(g.V)), FT=$(g.FT), FE=$(g.FE), Apparatus=$(g.Apparatus)",
    )
end
#-------------------------------------------------------------------------

# load collection of dislocation creep laws
include("Data/DislocationCreep.jl")

using .Dislocation
export SetDislocationCreep

function param_info(s::DislocationCreep)
    name = unsafe_string(s.Name)
    eq = L"\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}"
    if name == ""
        return MaterialParamsInfo(; Equation = eq)
    end
    f = find_creep_law(Dislocation, name)
    isnothing(f) && return MaterialParamsInfo(; Equation = eq)
    inf = dislocation_database_info(f)
    return MaterialParamsInfo(;
        Equation = eq, Comment = inf.Comment, BibTex_Reference = inf.BibTex_Reference
    )
end

"""
    SetDislocationCreep(name::AbstractString; n, r, A, E, V)
    SetDislocationCreep(name::AbstractString, CharDim::GeoUnits; n, r, A, E, V)

Returns a `DislocationCreep` rheology built from the pre-defined creep law `name` (e.g. one of
the entries in `Dislocation`), converting its parameters from the units used in the literature
(MPa, kJ, …) to SI units. Any of the keyword arguments `n`, `r`, `A`, `E`, `V` overrides the
corresponding tabulated parameter. If `CharDim` is supplied, the result is nondimensionalized
with those characteristic dimensions.
"""
function SetDislocationCreep(
        name::F;
        n = nothing,
        r = nothing,
        A = nothing,
        E = nothing,
        V = nothing,
    ) where {F}
    kwargs = (; n, r, A, E, V)
    return Transform_DislocationCreep(name, kwargs)
end

function SetDislocationCreep(
        name::F,
        CharDim::GeoUnits{T};
        n = nothing,
        r = nothing,
        A = nothing,
        E = nothing,
        V = nothing,
    ) where {F, T <: Union{GEO, SI}}
    kwargs = (; n, r, A, E, V)
    return nondimensionalize(Transform_DislocationCreep(name, kwargs), CharDim)
end

"""
    Transforms units from MPa, kJ etc. to basic units such as Pa, J etc.
"""
Transform_DislocationCreep(name::F) where {F} = Transform_DislocationCreep(dislocation_database(name))
Transform_DislocationCreep(name::F, kwargs::NamedTuple) where {F} = Transform_DislocationCreep(dislocation_database(name), kwargs)

function Transform_DislocationCreep(name::F, CharDim::GeoUnits{U}) where {U <: Union{GEO, SI}} where {F}
    return Transform_DislocationCreep(dislocation_database(name), CharDim)
end

function Transform_DislocationCreep(p::AbstractCreepLaw{T}, CharDim::GeoUnits{U}) where {T, U <: Union{GEO, SI}}
    return nondimensionalize(Transform_DislocationCreep(p), CharDim)
end

function Transform_DislocationCreep(p::AbstractCreepLaw{T}) where {T}
    n = Value(p.n)
    A_Pa = uconvert(Pa^unit_power(p.A) / s, Value(p.A))
    E_J = uconvert(J / mol, Value(p.E))
    V_m3 = uconvert(m^3 / mol, Value(p.V))
    R = uconvert(J / mol / K, Value(p.R))
    Apparatus = p.Apparatus
    r = Value(p.r)
    # args from database
    args = (Name = unsafe_string(p.Name), n = n, r = r, A = A_Pa, E = E_J, V = V_m3, R = R, Apparatus = Apparatus)

    return DislocationCreep(; args...)
end

function Transform_DislocationCreep(p::AbstractCreepLaw{T}, kwargs::NamedTuple) where {T}

    (; n, r, A, E, V) = kwargs

    n_new = isnothing(n) ? Value(p.n) : Value(GeoUnit(n))
    r_new = isnothing(r) ? Value(p.r) : Value(GeoUnit(r))
    A_new = isnothing(A) ? p.A : GeoUnit(A)
    E_new = isnothing(E) ? Value(p.E) : Value(GeoUnit(E))
    V_new = isnothing(V) ? Value(p.V) : Value(GeoUnit(V))

    A_Pa = uconvert(Pa^unit_power(A_new) / s, Value(A_new))
    E_J = uconvert(J / mol, E_new)
    V_m3 = uconvert(m^3 / mol, V_new)
    R = uconvert(J / mol / K, Value(p.R))
    Apparatus = p.Apparatus
    # args from database
    args = (Name = unsafe_string(p.Name), n = n_new, r = r_new, A = A_Pa, E = E_J, V = V_m3, R = R, Apparatus = Apparatus)

    return DislocationCreep(; args...)
end
