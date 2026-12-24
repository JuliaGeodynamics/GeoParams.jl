export PeierlsCreep,
    remove_tensor_correction,
    dεII_dτII,
    dτII_dεII,
    Transform_PeierlsCreep

# Peierls Creep ------------------------------------------------
"""
    PeierlsCreep(; n = 1.0NoUnits, q = 2.0NoUnits, o = 1.0NoUnits, TauP = 8.5e9Pa, A = 5.7e11/s, E = 476.0e3J/mol,
                 R = 8.3145J/mol/K, Apparatus = AxialCompression)

Defines the flow law parameter of a peierls creep law.

The peierls creep law, as used by experimentalists, is given by
```math
    \\dot{\\gamma} = A \\exp{\\left( -\\frac{E}{RT} \\left( 1 - \\left( \\frac{\\sigma_d}{\\sigma_p} \\right) ^o \\right)^q\\right)}
```
where
- ``n`` is a power law exponent, which this law does not use
- ``q`` is the stress relation exponent
- ``o`` is the stress relation exponent (normally called p)
- ``A`` is a pre-exponential factor ``[\\mathrm{s}^{-1}]``
- ``E`` is the activation energy ``\\mathrm{[kJ/mol]}``
- ``\\dot{\\gamma}`` is the strain rate ``\\mathrm{[1/s]}``
- ``\\sigma_\\mathrm{p}`` is the Peierls stress ``\\mathrm{[MPa]}``
- ``\\sigma_\\mathrm{d}`` is the differential stress ``\\mathrm{[MPa]}`` which are converted into second invariants using the `Apparatus` variable that can be
either `AxialCompression`, `SimpleShear` or `Invariant`. If the flow law parameters are already given as a function of second invariants, choose `Apparatus=Invariant`.

For stresses ``0 ≤ \\sigma_d ≤ \\sigma_p`` the strain rate increases with stress from ``A e^{-E/RT}`` to ``A``, and
`compute_τII` inverts `compute_εII`. Above the Peierls stress the term ``1 - (\\sigma_d/\\sigma_p)^o`` is replaced by
zero, so that the strain rate is ``A``. `compute_τII` returns zero stress for strain rates ``\\dot{\\gamma} ≤ A e^{-E/RT}``,
the rate at zero stress, and the Peierls stress ``\\sigma_d = \\sigma_p`` for ``\\dot{\\gamma} ≥ A``. The derivatives are
zero where the law or its inverse is constant.

The stress is a second invariant: `compute_εII` throws a `DomainError` for a negative stress if `o` is not an integer.

The constructor throws an `ArgumentError` unless `q`, `o`, `TauP`, `A`, `E` and `R` are finite and positive.

# Example
```jldoctest
julia> x2 = PeierlsCreep(n=1)
PeierlsCreep: Name = , n=1.0, q=2.0, o=1.0, TauP=8.5e9 Pa, A=5.7e11 s⁻¹·⁰, E=476000.0 J mol⁻¹·⁰, FT=1.7320508075688772, FE=1.1547005383792517, Apparatus=1
```
"""
struct PeierlsCreep{T, U1, U2, U3, U4, U5} <: AbstractCreepLaw{T}
    Name::Ptr{UInt8} # name of the creep law
    n::GeoUnit{T, U1} # power-law exponent
    q::GeoUnit{T, U1} # stress relation exponent
    o::GeoUnit{T, U1} # ... (normally called p but used as 'o' since p already exists)
    TauP::GeoUnit{T, U2} # Peierls stress
    A::GeoUnit{T, U3} # material specific rheological parameter
    E::GeoUnit{T, U4} # activation energy
    R::GeoUnit{T, U5} # universal gas constant
    Apparatus::Int8 # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant
    FT::T # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant
    FE::T # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant

    function PeierlsCreep(;
            Name = "",
            n = 1.0NoUnits,
            q = 2.0NoUnits,
            o = 1.0NoUnits,
            TauP = 8.5e9Pa,
            A = 5.7e11s^(-1),
            E = 476.0e3J / mol,
            R = 8.3145J / mol / K,
            Apparatus = AxialCompression,
        )
        # Corrections from lab experiments
        FT, FE = CorrectionFactor(Apparatus)
        # Convert to GeoUnits
        nU = convert(GeoUnit, n)
        qU = convert(GeoUnit, q)
        oU = convert(GeoUnit, o)
        TauPU = convert(GeoUnit, TauP)
        AU = convert(GeoUnit, A)
        EU = convert(GeoUnit, E)
        RU = convert(GeoUnit, R)
        # Extract struct types
        T = typeof(nU).types[1]
        U1 = typeof(nU).types[2]
        U2 = typeof(TauPU).types[2]
        U3 = typeof(AU).types[2]
        U4 = typeof(EU).types[2]
        U5 = typeof(RU).types[2]
        name = pointer(ptr2string(Name))
        # Create struct
        p = new{T, U1, U2, U3, U4, U5}(
            name, nU, qU, oU, TauPU, AU, EU, RU, Int8(Apparatus), FT, FE
        )
        require_positive(p, :q, :o, :TauP, :A, :E, :R)
        return p
    end

    function PeierlsCreep(Name, n, q, o, TauP, A, E, R, Apparatus, FT, FE)
        return PeierlsCreep(;
            Name = Name, n = n, q = q, o = o, TauP = TauP, A = A, E = E, R = R, Apparatus = Apparatus
        )
    end
end

"""
    s = remove_tensor_correction(s::PeierlsCreep)

Removes the tensor correction of the creeplaw, which is useful to compare the implemented creeplaws
with the curves of the original publications, as those publications usually do not transfer their data to tensor format.
"""
function remove_tensor_correction(s::PeierlsCreep)
    name = ptr2string(s.Name)

    return PeierlsCreep(;
        Name = name, n = s.n, q = s.q, o = s.o, TauP = s.TauP, A = s.A, E = s.E, R = s.R, Apparatus = Invariant
    )
end

function param_info(s::PeierlsCreep)
    name = ptr2string(s.Name)
    eq = L"\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}"
    if name == ""
        return MaterialParamsInfo(; Equation = eq)
    end
    f = find_creep_law(Peierls, name)
    isnothing(f) && return MaterialParamsInfo(; Equation = eq)
    inf = peierls_database_info(f)
    return MaterialParamsInfo(;
        Equation = eq, Comment = inf.Comment, BibTex_Reference = inf.BibTex_Reference
    )
end

# Calculation routines for linear viscous rheologies
# All inputs must be non-dimensionalized (or converted to consistent units) GeoUnits
@inline function compute_εII(
        a::PeierlsCreep, TauII; T = one(precision(a)), args...
    )
    Tc = precision_of(TauII)
    Tk = convert_precision(Tc, T)
    @unpack_val Tc n, q, o, TauP, A, E, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    # The barrier vanishes above the Peierls stress; clamping also keeps ^q real for non-integer q.
    barrier = @pow max(1 - ((FT * TauII) / TauP)^o, 0)
    arrhenius = @pow exp(-(E / (R * Tk)) * barrier^q)
    ε = A * arrhenius / FE
    # The strain rate is positive at any stress, zero included, so a zero result is an underflow.
    # `one(TauII)` says so to `retry_wider`, which takes a zero result at a zero argument as exact.
    _needs_wider(ε, one(TauII), arrhenius) || return ε
    return retry_wider(ε, one(TauII), arrhenius) do u
        compute_εII(a, u * TauII; T, args...)
    end
end

@inline function compute_εII(a::PeierlsCreep, TauII::Quantity; T = 1K, args...)
    Tc = precision_of(TauII)
    T = convert_precision(Tc, T)
    @unpack_units Tc n, q, o, TauP, A, E, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    barrier = @pow max(1 - ((FT * TauII) / TauP)^o, 0)
    ε = @pow (A * exp(-(E / (R * T)) * barrier^q)) / FE

    return ε
end

function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::PeierlsCreep,
        TauII::AbstractArray;
        T = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]); T = argument_at(T, i))
    end

    return nothing
end

@inline function dεII_dτII(a::PeierlsCreep, TauII; args...)
    return ForwardDiff.derivative(x -> compute_εII(a, x; args...), TauII)
end

@inline function dεII_dτII(a::PeierlsCreep, TauII::Quantity; args...)
    return derivative_with_units(x -> compute_εII(a, x; args...), TauII)
end

# τ F_T / τ_P for the inverse Arrhenius term y = -RT log(ε F_E / A) / E, which is 1 at the strain rate of zero
# stress and 0 at the Peierls stress. Outside 0 < y < 1 the stress is constant, with zero derivative. Comparing
# plain values keeps the infinite slopes of log and ^ at the ends out of the partials of dual numbers.
@inline function peierls_stress_fraction(y, q_inv, o_inv)
    x = _plain(y) >= 1 ? zero(y) : _plain(y) <= 0 ? one(y) : @pow 1 - y^q_inv
    return @pow x^o_inv
end

"""
    compute_τII(a::PeierlsCreep, EpsII; T, args...)

Computes the stress for a peierls creep law given a certain strain rate. It is zero for strain rates up to the one at
zero stress, and the Peierls stress for strain rates from the one at the Peierls stress, which is the highest.

"""
@inline function compute_τII(
        a::PeierlsCreep, EpsII; T = one(precision(a)), args...
    )
    Tc = precision_of(EpsII)
    Tk = convert_precision(Tc, T)
    @unpack_val Tc n, q, o, TauP, A, E, R = a

    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    r = (FE * EpsII) / A
    y = -((R * Tk * log(max(r, 0))) / E)
    τ = TauP * peierls_stress_fraction(y, inv(q), inv(o)) / FT
    # A zero stress is exact unless `r` or `y` left the normal range; `one(τ)` keeps it from being retried.
    _needs_wider(one(τ), EpsII, r, y) || return τ
    return retry_wider(τ, EpsII, r, y) do ε
        compute_τII(a, ε; T, args...)
    end
end

@inline function compute_τII(a::PeierlsCreep, EpsII::Quantity; T = 1K, args...)
    Tc = precision_of(EpsII)
    T = convert_precision(Tc, T)
    @unpack_units Tc n, q, o, TauP, A, E, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    r = uconvert(NoUnits, (FE * EpsII) / A)
    y = uconvert(NoUnits, -((R * T * log(max(r, 0))) / E))
    τ = TauP * peierls_stress_fraction(y, inv(q), inv(o)) / FT

    return τ
end

"""
    compute_τII!(TauII::AbstractArray{_T,N}, a::PeierlsCreep, EpsII::AbstractArray;
        T = one(_T), args...)

Computes the deviatoric stress invariant for a peierls creep law.

`T` may be a scalar, applied to every element, or an array indexed alongside `EpsII`.

"""
function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::PeierlsCreep,
        EpsII::AbstractArray;
        T = one(_T),
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, T)
        TauII[i] = compute_τII(a, convert_precision(_T, EpsII[i]); T = argument_at(T, i))
    end

    return nothing
end

"""
    dτII_dεII(v::PeierlsCreep, EpsII; args...)

Computes the derivative `dτII/dεII` for a peierls creep law using automatic differentiation. It is zero for the
strain rates at which `compute_τII` is constant.

"""
@inline function dτII_dεII(v::PeierlsCreep, EpsII; args...)
    dτ = ForwardDiff.derivative(x -> compute_τII(v, x; args...), EpsII)
    # A zero derivative is the exact one where the stress is constant.
    _needs_wider(iszero(dτ) ? one(dτ) : dτ, EpsII) || return dτ
    return retry_wider(dτ, EpsII) do ε
        dτII_dεII(v, ε; args...)
    end
end

@inline function dτII_dεII(v::PeierlsCreep, EpsII::Quantity; args...)
    return derivative_with_units(x -> compute_τII(v, x; args...), EpsII)
end

# Print info
function show(io::IO, g::PeierlsCreep)
    return print(
        io,
        "PeierlsCreep: Name = $(unsafe_string(g.Name)), n=$(Value(g.n)), q=$(Value(g.q)), o=$(Value(g.o)), TauP=$(Value(g.TauP)), A=$(Value(g.A)), E=$(Value(g.E)), FT=$(g.FT), FE=$(g.FE), Apparatus=$(g.Apparatus)",
    )
end
#-------------------------------------------------------------------------

# load collection of peierls creep laws
include("Data/PeierlsCreep.jl")

using .Peierls
export SetPeierlsCreep

"""
    SetPeierlsCreep["Name of peierls creep law"]
This is a dictionary with pre-defined creep laws
"""
function SetPeierlsCreep(
        name::F;
        n = nothing,
        q = nothing,
        o = nothing,
        A = nothing,
        E = nothing,
        TauP = nothing,
    ) where {F}
    kwargs = (; n, q, o, A, E, TauP)
    return Transform_PeierlsCreep(name, kwargs)
end

function SetPeierlsCreep(
        name::F,
        CharDim::GeoUnits{T};
        n = nothing,
        q = nothing,
        o = nothing,
        A = nothing,
        E = nothing,
        TauP = nothing,
    ) where {F, T <: Union{GEO, SI}}
    kwargs = (; n, q, o, A, E, TauP)
    return nondimensionalize(Transform_PeierlsCreep(name, kwargs), CharDim)
end

"""
    Transforms units from GPa, MPa, kJ etc. to basic units such as Pa, J etc.
"""
Transform_PeierlsCreep(name::F) where {F} = Transform_PeierlsCreep(peierls_database(name))
Transform_PeierlsCreep(name::F, kwargs::NamedTuple) where {F} = Transform_PeierlsCreep(peierls_database(name), kwargs)

function Transform_PeierlsCreep(name::F, CharDim::GeoUnits{U}) where {U <: Union{GEO, SI}} where {F}
    return Transform_PeierlsCreep(peierls_database(name), CharDim)
end

function Transform_PeierlsCreep(p::AbstractCreepLaw{T}, CharDim::GeoUnits{U}) where {T, U <: Union{GEO, SI}}
    return nondimensionalize(Transform_PeierlsCreep(p), CharDim)
end

function Transform_PeierlsCreep(p::AbstractCreepLaw{T}) where {T}
    n = Value(p.n)
    q = Value(p.q)
    o = Value(p.o)
    TauP = uconvert(Pa, Value(p.TauP))
    A_Pa = uconvert(s^(-1), Value(p.A))
    E_J = uconvert(J / mol, Value(p.E))

    R = uconvert(J / mol / K, Value(p.R))
    Apparatus = p.Apparatus

    # args from database
    args = (Name = p.Name, n = n, q = q, o = o, TauP = TauP, A = A_Pa, E = E_J, R = R, Apparatus = Apparatus)

    return PeierlsCreep(; args...)
end

function Transform_PeierlsCreep(p::AbstractCreepLaw{T}, kwargs::NamedTuple) where {T}
    (; n, q, o, A, E, TauP) = kwargs

    n_new = isnothing(n) ? Value(p.n) : Value(GeoUnit(n))
    q_new = isnothing(q) ? Value(p.q) : Value(GeoUnit(q))
    o_new = isnothing(o) ? Value(p.o) : Value(GeoUnit(o))
    A_new = isnothing(A) ? p.A : GeoUnit(A)
    E_new = isnothing(E) ? Value(p.E) : Value(GeoUnit(E))
    TauP_new = isnothing(TauP) ? Value(p.TauP) : Value(GeoUnit(TauP))

    A_Pa = uconvert(s^(-1), Value(A_new))
    E_J = uconvert(J / mol, E_new)
    R = uconvert(J / mol / K, Value(p.R))
    Apparatus = p.Apparatus

    # args from database
    args = (Name = p.Name, n = n_new, q = q_new, o = o_new, TauP = TauP_new, A = A_Pa, E = E_J, R = R, Apparatus = Apparatus)

    return PeierlsCreep(; args...)
end
