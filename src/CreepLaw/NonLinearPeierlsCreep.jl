export NonLinearPeierlsCreep,
    dεII_dτII,
    remove_tensor_correction,
    Peierls_stress_iterations,
    Transform_NonLinearPeierlsCreep

# NonLinearPeierls Creep ------------------------------------------------
"""
    NonLinearPeierlsCreep(; n = 2NoUnits, q = 1.0NoUnits, o = 0.5NoUnits, TauP = 8.5e9Pa, A = 0.57Pa^(-n)/s, E = 476.0e3J/mol,
                          R = 8.3145J/mol/K, Apparatus = AxialCompression)

Defines the flow law parameter of a non linear peierls creep law.

The non linear peierls creep law, as used by experimentalists, is given by
```math
    \\dot{\\gamma} = A \\sigma_d^n \\exp{\\left( -\\frac{E}{RT} \\left( 1 - \\left( \\frac{\\sigma_d}{\\sigma_p} \\right) ^o \\right)^q\\right)}
```
where
- ``n`` is the power law exponent
- ``q`` is the stress relation exponent
- ``o`` is the stress relation exponent (normally called p)
- ``A`` is a pre-exponential factor ``[\\mathrm{MPa}^{-n}s^{-1}]`` (if manually defined, ``n`` must be either pre-defined or substituted)
- ``E`` is the activation energy ``\\mathrm{[kJ/mol]}``
- ``\\dot{\\gamma}`` is the strain rate ``\\mathrm{[1/s]}``
- ``\\sigma_\\mathrm{p}`` is the Peierls stress ``\\mathrm{[MPa]}``
- ``\\sigma_\\mathrm{d}`` is the differential stress ``\\mathrm{[MPa]}`` which are converted into second invariants using the `Apparatus` variable that can be
either `AxialCompression`, `SimpleShear` or `Invariant`. If the flow law parameters are already given as a function of second invariants, choose `Apparatus=Invariant`.

Above the Peierls stress the term ``1 - (\\sigma_d/\\sigma_p)^o`` is replaced by zero, so that the strain rate is
``A \\sigma_d^n``. With ``A = 0`` the mechanism is switched off and the strain rate is zero.

The stress is a second invariant: `compute_εII` throws a `DomainError` for a negative stress if `n` or `o` is not an
integer.

The constructor throws an `ArgumentError` unless `q`, `o`, `TauP` and `R` are finite and positive, and `n`, `A`
and `E` are finite and not negative.

# Example
```jldoctest
julia> x2 = NonLinearPeierlsCreep(n=1)
NonLinearPeierlsCreep: Name = , n=1.0, q=1.0, o=0.5, TauP=8.5e9 Pa, A=0.57 Pa⁻¹·⁰ s⁻¹·⁰, E=476000.0 J mol⁻¹·⁰, FT=1.7320508075688772, FE=1.1547005383792517, Apparatus=1
```
"""
struct NonLinearPeierlsCreep{T, U1, U2, U3, U4, U5} <: AbstractCreepLaw{T}
    Name::Ptr{UInt8}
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

    function NonLinearPeierlsCreep(;
            Name = "",
            n = 2NoUnits,
            q = 1.0NoUnits,
            o = 0.5NoUnits,
            TauP = 8.5e9Pa,
            A = 0.57Pa^(-n) * s^(-1),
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
        require_positive(p, :q, :o, :TauP, :R)
        require_nonnegative(p, :n, :A, :E)
        return p
    end

    function NonLinearPeierlsCreep(Name, n, q, o, TauP, A, E, R, Apparatus, FT, FE)
        return NonLinearPeierlsCreep(;
            Name = Name, n = n, q = q, o = o, TauP = TauP, A = A, E = E, R = R, Apparatus = Apparatus
        )
    end
end

"""
    s = remove_tensor_correction(s::NonLinearPeierlsCreep)

Removes the tensor correction of the creeplaw, which is useful to compare the implemented creeplaws
with the curves of the original publications, as those publications usually do not transfer their data to tensor format
"""
function remove_tensor_correction(s::NonLinearPeierlsCreep)
    name = ptr2string(s.Name)

    return NonLinearPeierlsCreep(;
        Name = name, n = s.n, q = s.q, o = s.o, TauP = s.TauP, A = s.A, E = s.E, R = s.R, Apparatus = Invariant
    )
end

function param_info(s::NonLinearPeierlsCreep)
    name = ptr2string(s.Name)
    eq = ""
    if name == ""
        return MaterialParamsInfo(; Equation = eq)
    end
    f = find_creep_law(NonLinearPeierls, name)
    isnothing(f) && return MaterialParamsInfo(; Equation = eq)
    inf = nonlinear_peierls_database_info(f)
    return MaterialParamsInfo(;
        Equation = eq, Comment = inf.Comment, BibTex_Reference = inf.BibTex_Reference
    )
end

# Calculation routines for linear viscous rheologies
# All inputs must be non-dimensionalized (or converted to consistent units) GeoUnits
@inline function compute_εII(
        a::NonLinearPeierlsCreep, TauII; T = one(precision(a)), args...
    )
    Tc = precision_of(TauII)
    T = convert_precision(Tc, T)
    @unpack_val Tc n, q, o, TauP, A, E, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    # The barrier vanishes above the Peierls stress; clamping also keeps ^q real for non-integer q.
    # At zero stress it is constant where its derivative does not enter that of the strain rate, being multiplied by
    # σ^n = 0 or E = 0: for o < 1 that derivative is infinite and the product would be `NaN`.
    barrier = iszero(_plain(TauII)) && !(iszero(n) && !iszero(E)) ? one(TauII) : max(1 - ((TauII * FT) / TauP)^o, 0)
    arrhenius = @pow exp(-(E / (R * T)) * barrier^q)
    ε = @pow A * (TauII * FT)^n * arrhenius / FE
    # A = 0 switches the mechanism off, also where the derivative of σ^n is infinite.
    ε = iszero(A) ? zero(ε) : ε
    return retry_wider(ε, TauII, arrhenius) do τ
        compute_εII(a, τ; T, args...)
    end
end

@inline function compute_εII(a::NonLinearPeierlsCreep, TauII::Quantity; T = 1K, args...)
    Tc = precision_of(TauII)
    T = convert_precision(Tc, T)
    @unpack_units Tc n, q, o, TauP, A, E, R = a
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    barrier = iszero(_plain(ustrip(TauII))) && !(iszero(n) && !iszero(E)) ? one(TauII) : max(1 - ((TauII * FT) / TauP)^o, 0)
    ε = @pow A * (TauII * FT)^n * exp(-(E / (R * T)) * barrier^q) / FE

    return iszero(A) ? zero(ε) : ε
end

function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::NonLinearPeierlsCreep,
        TauII::AbstractArray;
        T = one(_T),
        args...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T)
        EpsII[i] = compute_εII(a, convert_precision(_T, TauII[i]); T = argument_at(T, i))
    end

    return nothing
end

@inline function dεII_dτII(a::NonLinearPeierlsCreep, TauII; args...)
    return ForwardDiff.derivative(x -> compute_εII(a, x; args...), TauII)
end

@inline function dεII_dτII(a::NonLinearPeierlsCreep, TauII::Quantity; args...)
    return derivative_with_units(x -> compute_εII(a, x; args...), TauII)
end

"""
    Peierls_stress_iterations(rheo::NonLinearPeierlsCreep, Tau, EpsII, args)

Nonlinear iterations for Peierls creep stress using Newton-Raphson Iterations. Every number needs to be a child of type Real (don't use units here).
The initial stress guess Tau should be at least in the same order of magnitude as the value of TauP is in the used creep law. Example: 1.75e9 is a
good initial guess for the preexisting "Wet Olivine | Mei et al. (2010)" creep law. Find the sweet spot in the Tau/TauP relation (initial guess/TauP)
if the stress is diverging. Maximum iterations are by default 500 but can be changed as optional argument.
"""
function PeierlsResidual(rheo::NonLinearPeierlsCreep, TauII, EpsII, args)
    return EpsII - compute_εII(rheo, TauII; args...)
end

# implement nonlinear iterations function to iterate until stable stress value
"""
    Peierls_stress_iterations(rheo::NonLinearPeierlsCreep, Tau, EpsII, args; max_iter=500)

Iteratively solves for the deviatoric stress consistent with the strain rate `EpsII` for the
nonlinear Peierls creep law `rheo`, starting from `Tau`, using Newton iterations up to `max_iter`.
"""
function Peierls_stress_iterations(
        rheo::NonLinearPeierlsCreep, Tau, EpsII, args; max_iter = 500
    )
    err = 1.0
    dfdtau = 0.0
    i = 0
    while err > 1.0e-6
        i += 1
        if i > max_iter
            print("Stress iterations did not converge.\n")
            break
        end
        Tau_old = Tau

        fTau_n, dfdtau = value_and_partial(x -> PeierlsResidual(rheo, x, EpsII, args), Tau)
        Tau = Tau - (fTau_n / dfdtau)
        err = abs(Tau_old - Tau)

        if err < 1.0e-6
            println("Converged in $i iterations with err = $err.")
        end
    end
    return Tau
end

# Print info
function show(io::IO, g::NonLinearPeierlsCreep)
    return print(
        io,
        "NonLinearPeierlsCreep: Name = $(unsafe_string(g.Name)), n=$(Value(g.n)), q=$(Value(g.q)), o=$(Value(g.o)), TauP=$(Value(g.TauP)), A=$(Value(g.A)), E=$(Value(g.E)), FT=$(g.FT), FE=$(g.FE), Apparatus=$(g.Apparatus)",
    )
end
#-------------------------------------------------------------------------

# load collection of peierls creep laws
include("Data/NonLinearPeierlsCreep.jl")

using .NonLinearPeierls
export SetNonLinearPeierlsCreep

"""
    SetNonLinearPeierlsCreep["Name of non linear peierls creep law"]
This is a dictionary with pre-defined creep laws
"""
function SetNonLinearPeierlsCreep(
        name::F;
        n = nothing,
        q = nothing,
        o = nothing,
        A = nothing,
        E = nothing,
        TauP = nothing,
    ) where {F}
    kwargs = (; n, q, o, A, E, TauP)
    return Transform_NonLinearPeierlsCreep(name, kwargs)
end

function SetNonLinearPeierlsCreep(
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
    return nondimensionalize(Transform_NonLinearPeierlsCreep(name, kwargs), CharDim)
end

"""
    Transforms units from GPa, MPa, kJ etc. to basic units such as Pa, J etc.
"""
Transform_NonLinearPeierlsCreep(name::F) where {F} = Transform_NonLinearPeierlsCreep(nonlinear_peierls_database(name))
Transform_NonLinearPeierlsCreep(name::F, kwargs::NamedTuple) where {F} = Transform_NonLinearPeierlsCreep(nonlinear_peierls_database(name), kwargs)

function Transform_NonLinearPeierlsCreep(name::F, CharDim::GeoUnits{U}) where {F, U <: Union{GEO, SI}}
    return Transform_NonLinearPeierlsCreep(nonlinear_peierls_database(name), CharDim)
end

function Transform_NonLinearPeierlsCreep(p::AbstractCreepLaw{T}, CharDim::GeoUnits{U}) where {T, U <: Union{GEO, SI}}
    return nondimensionalize(Transform_NonLinearPeierlsCreep(p), CharDim)
end

function Transform_NonLinearPeierlsCreep(p::AbstractCreepLaw)
    n = Value(p.n)
    q = Value(p.q)
    o = Value(p.o)
    TauP = uconvert(Pa, Value(p.TauP))
    A_Pa = uconvert(Pa^(unit_power(p.A)) / s, Value(p.A))
    E_J = uconvert(J / mol, Value(p.E))
    R = uconvert(J / mol / K, Value(p.R))
    Apparatus = p.Apparatus

    # args from database
    args = (Name = p.Name, n = n, q = q, o = o, TauP = TauP, A = A_Pa, E = E_J, R = R, Apparatus = Apparatus)

    return NonLinearPeierlsCreep(; args...)
end

function Transform_NonLinearPeierlsCreep(p::AbstractCreepLaw, kwargs::NamedTuple)
    (; n, q, o, A, E, TauP) = kwargs

    n_new = isnothing(n) ? Value(p.n) : Value(GeoUnit(n))
    q_new = isnothing(q) ? Value(p.q) : Value(GeoUnit(q))
    o_new = isnothing(o) ? Value(p.o) : Value(GeoUnit(o))
    A_new = isnothing(A) ? p.A : GeoUnit(A)
    E_new = isnothing(E) ? Value(p.E) : Value(GeoUnit(E))
    TauP_new = isnothing(TauP) ? Value(p.TauP) : Value(GeoUnit(TauP))

    TauP = uconvert(Pa, TauP_new)
    A_Pa = uconvert(Pa^(unit_power(A_new)) / s, Value(A_new))
    E_J = uconvert(J / mol, E_new)
    R = uconvert(J / mol / K, Value(p.R))
    Apparatus = p.Apparatus

    # args from database
    args = (Name = p.Name, n = n_new, q = q_new, o = o_new, TauP = TauP_new, A = A_Pa, E = E_J, R = R, Apparatus = Apparatus)

    return NonLinearPeierlsCreep(; args...)
end
