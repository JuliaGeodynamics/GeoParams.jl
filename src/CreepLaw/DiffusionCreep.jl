export DiffusionCreep,
    SetDiffusionCreep,
    Transform_DiffusionCreep,
    remove_tensor_correction,
    dεII_dτII,
    dτII_dεII,
    compute_εII!,
    compute_εII,
    compute_τII!,
    compute_τII

#=----Diffusion Creep---
Defines diffusion creep law parameters

r is the water-fugacity exponent
p is the grain size exponent as it enters the flow law, so negative for grain size sensitive weakening
A is a   material specific rheological parameter
E is the activation energy
V is the activation volume
R is the universal gas constant
Apparatus defines the appartus type that shall be recreated (Axial Compression, Simple Shear, Invariant)
=#
"""
    DiffusionCreep(; d = 5mm, n = 1NoUnits, r = 0NoUnits, p = -3NoUnits, A = 1.5e6Pa^(-n - r) * m^(-p) / s, E = 500kJ/mol, V = 24e-6m^3/mol, R = 8.3145J/mol/K, Apparatus = AxialCompression)

Defines the flow law parameters of a diffusion creep law.

The (isotropic) diffusion creep law, as used by experimentalists, is given by
```math
     \\dot{\\gamma} = A \\sigma_\\mathrm{d}^n d^{\\mathrm{p}} f_\\mathrm{H2O}^r \\exp\\left(-\\frac{E+PV}{RT}\\right)
```
where
- ``d`` is the grain size ``[\\mathrm{m}]`` (default 5 mm), stored in the law
- ``n`` is the power law exponent
- ``r`` is the exponent of fugacity dependence
- ``p`` is the exponent of grain size, negative if a smaller grain size weakens the material
- ``A`` is a pre-exponential factor ``[\\mathrm{MPa}^{-(n+r)}m^{-p}s^{-1}]``; the water fugacity ``f_\\mathrm{H2O}`` is a stress (if manually defined, ``n``, ``r`` and ``p`` must be either pre-defined or substituted)
- ``E`` is the activation energy ``\\mathrm{[kJ/mol]}``
- ``V`` is the activation volume ``\\mathrm{[m^3/mol]}``
- ``\\dot{\\gamma}`` is the strain rate ``\\mathrm{[1/s]}``
- ``\\sigma_\\mathrm{d}`` is the differential stress ``\\mathrm{[MPa]}``

The experimental parameters are converted into second invariants using the `Apparatus` variable that can be
either `AxialCompression`, `SimpleShear` or `Invariant`. If the flow law parameters are already given as a function of second invariants, choose `Apparatus=Invariant`.

The grain size used in the computations is the stored field `d`, unless a grain size is passed at
runtime as keyword (or in the `args` NamedTuple), e.g. `compute_εII(law, τII; T, P, d = 1e-4)`, in which case
the runtime value (scalar or array) overrides the stored one. In the Unitful methods `d` must be a length
(e.g. `d = 100μm`).

The constructor throws an `ArgumentError` unless `d`, `n` and `R` are positive, `A` is not negative and all parameters are
finite. It does not compare the unit of `A` with the exponents. `nondimensionalize` scales `A` by its unit, so a law
is only scaled consistently if `A` carries `Pa^(-n - r) * m^(-p) / s`, or
`Pa^-n * m^(-p) / s` for a law written with a dimensionless water content in place of the fugacity.

`A = 0` switches the mechanism off: the strain rate and `dεII_dτII` are zero at any finite stress
(for `n < 1`, `dεII_dτII` is `NaN` at zero stress), and `compute_τII` returns `Inf` for a positive strain
rate and `NaN` for a strain rate of zero.

`compute_εII` and `compute_τII` are inverses of each other for `A > 0`, `T > 0` (in Kelvin), `f > 0`,
`d > 0` and a positive stress or strain rate. With `f = 0` and `r > 0` the strain rate is zero at any stress, and
`compute_τII` returns `Inf`.

# Example
```jldoctest
julia> x2 = DiffusionCreep(Name="test")
DiffusionCreep: Name = test, n=1.0, r=0.0, p=-3.0, A=1.5e6 m³·⁰ Pa⁻¹·⁰ s⁻¹·⁰, E=500000.0 J mol⁻¹·⁰, V=2.4e-5 m³·⁰ mol⁻¹·⁰, FT=1.7320508075688772, FE=1.1547005383792517
```
"""
struct DiffusionCreep{T, U0, U1, U2, U3, U4, U5} <: AbstractCreepLaw{T}
    Name::Ptr{UInt8}
    d::GeoUnit{T, U0} # grain size
    n::GeoUnit{T, U1} # powerlaw exponent
    r::GeoUnit{T, U1} # exponent of water-fugacity
    p::GeoUnit{T, U1} # grain size exponent
    A::GeoUnit{T, U2} # material specific rheological parameter
    E::GeoUnit{T, U3} # activation energy
    V::GeoUnit{T, U4} # activation volume
    R::GeoUnit{T, U5} # universal gas constant
    Apparatus::Int8 # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant
    FT::T # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant
    FE::T # type of experimental apparatus, either AxialCompression, SimpleShear or Invariant

    function DiffusionCreep(;
            Name = "",
            d = 5.0e-3m,
            n = 1NoUnits,
            r = 0NoUnits,
            p = -3NoUnits,
            A = 1.5e6Pa^(-n - r) / s * m^(-p),
            E = 500.0e3J / mol,
            V = 24.0e-6m^3 / mol,
            R = 8.3145J / mol / K,
            Apparatus = AxialCompression,
        )

        # Corrections from lab experiments
        FT, FE = CorrectionFactor(Apparatus)
        # Convert to GeoUnits
        dU = convert(GeoUnit, d)
        nU = convert(GeoUnit, rat2float(n))
        rU = convert(GeoUnit, r)
        pU = convert(GeoUnit, p)
        AU = convert(GeoUnit, A)
        EU = convert(GeoUnit, E)
        VU = convert(GeoUnit, V)
        RU = convert(GeoUnit, R)
        # Extract struct types
        T = typeof(rU).types[1]
        U0 = typeof(dU).types[2]
        U1 = typeof(rU).types[2]
        U2 = typeof(AU).types[2]
        U3 = typeof(EU).types[2]
        U4 = typeof(VU).types[2]
        U5 = typeof(RU).types[2]
        name = pointer(ptr2string(Name))
        # Create struct
        law = new{T, U0, U1, U2, U3, U4, U5}(
            name, dU, nU, rU, pU, AU, EU, VU, RU, Int8(Apparatus), FT, FE
        )
        check_positive_parameters(law, :d, :n, :R)
        check_prefactor(law, AU)
        check_finite_parameters(law, :r, :p, :E, :V)
        return law
    end

end

function DiffusionCreep(Name, d, n, r, p, A, E, V, R, Apparatus, FT, FE)
    return DiffusionCreep(;
        Name = Name, d = d, n = n, r = r, p = p, A = A, E = E, V = V, R = R, Apparatus = Apparatus
    )
end

"""
    s = remove_tensor_correction(s::DiffusionCreep)

Removes the tensor correction of the creeplaw, which is useful to compare the implemented creeplaws
with the curves of the original publications, as those publications usually do not transfer their data to tensor format
"""
function remove_tensor_correction(s::DiffusionCreep)
    # name = String(collect(s.Name))
    return DiffusionCreep(;
        Name = unsafe_string(s.Name), d = s.d, n = s.n, r = s.r, p = s.p, A = s.A, E = s.E, V = s.V, R = s.R, Apparatus = Invariant
    )
end

function param_info(s::DiffusionCreep)
    name = unsafe_string(s.Name)
    eq = L"\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}"
    if name == ""
        return MaterialParamsInfo(; Equation = eq)
    end

    f = find_creep_law(Diffusion, name)
    isnothing(f) && return MaterialParamsInfo(; Equation = eq)
    inf = diffusion_database_info(f)
    return MaterialParamsInfo(;
        Equation = eq, Comment = inf.Comment, BibTex_Reference = inf.BibTex_Reference
    )
end

# Calculation routines for linear viscous rheologies
"""
    compute_εII(a::DiffusionCreep, TauII; T, P = 0, f = 1, d = a.d, kwargs...)

Returns diffusion creep strainrate as a function of 2nd invariant of the stress tensor ``\\tau_{II}``
```math
    \\dot{ε}_{II} = A τ_{II}^n d^{p} f_{H_2O}^r \\exp \\left(- \\frac{E + PV}{RT} \\right)
```
The grain size `d` defaults to the value stored in `a`; a runtime `d` (scalar) overrides it.

"""
@inline function compute_εII(
        a::DiffusionCreep,
        TauII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        d = nothing,
        kwargs...,
    )
    return evaluate_widening(_εII, a, TauII, T, P, f, d)
end

@inline function _εII(a::DiffusionCreep, TauII, T, P, f, d)
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, p, A, E, V, R = a
    d = _grain_size(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    factors = @pow (A, (TauII * FT)^n, f^r, d^p, exp(-(E + P * V) / (R * T)))
    ε = prod(factors) / FE
    return ε, _intermediates(factors)
end

@inline function compute_εII(
        a::DiffusionCreep, TauII::Quantity; T = 1K, P = 0Pa, f = 1NoUnits, d = nothing, args...
    )
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_units Tc n, r, p, A, E, V, R = a
    d = _grain_size_units(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    ε = @pow A * (TauII * FT)^n * f^r * d^p * exp(-(E + P * V) / (R * T)) / FE

    return result_in_unit(a, ε, s^-1)
end

"""
    compute_εII!(EpsII::AbstractArray{_T,N}, a::DiffusionCreep, TauII::AbstractArray{_T,N}; T, P, f, d, kwargs...)

Computes strainrate as a function of stress. `T`, `P`, `f` and `d` can be scalars or arrays; if `d` is
not given, the grain size stored in `a` is used.
"""
function compute_εII!(
        EpsII::AbstractArray{_T, N},
        a::DiffusionCreep,
        TauII::AbstractArray;
        T = one(_T),
        P = zero(_T),
        f = one(_T),
        d = nothing,
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(EpsII, TauII, T, P, f, d)
        EpsII[i] = compute_εII(
            a,
            convert_precision(_T, TauII[i]);
            T = argument_at(T, i),
            P = argument_at(P, i),
            f = argument_at(f, i),
            d = argument_at(d, i),
        )
    end

    return nothing
end

"""
    dεII_dτII(a::DiffusionCreep, TauII; T, P = 0, f = 1, d = a.d, kwargs...)

returns the derivative of strainrate versus stress
"""
@inline function dεII_dτII(
        a::DiffusionCreep,
        TauII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        d = nothing,
        kwargs...,
    )
    return evaluate_widening(_dεII_dτII, a, TauII, T, P, f, d)
end

@inline function _dεII_dτII(a::DiffusionCreep, TauII, T, P, f, d)
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, p, A, E, V, R = a
    d = _grain_size(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    factors = @pow (
        (TauII * FT)^(n - 1), f^r, d^p, A, FT, n, exp((-E - P * V) / (R * T)), inv(FE),
    )
    dε = prod(factors)
    return dε, _intermediates(factors)
end

@inline function dεII_dτII(
        a::DiffusionCreep, TauII::Quantity; T = 1K, P = 0Pa, f = 1NoUnits, d = nothing, kwargs...
    )
    Tc = precision_of(TauII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_units Tc n, r, p, A, E, V, R = a
    d = _grain_size_units(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    dε = @pow (TauII * FT)^(n - 1) *
        f^r *
        d^p *
        A *
        FT *
        n *
        exp((-E - P * V) / (R * T)) *
        inv(FE)

    return result_in_unit(a, dε, Pa^-1 * s^-1)
end

"""
    compute_τII(a::DiffusionCreep, EpsII; T, P = 0, f = 1, d = a.d, kwargs...)

Returns diffusion creep stress as a function of 2nd invariant of the strain rate
"""
@inline function compute_τII(
        a::DiffusionCreep,
        EpsII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        d = nothing,
        kwargs...,
    )
    return evaluate_widening(_τII, a, EpsII, T, P, f, d)
end

@inline function _τII(a::DiffusionCreep, EpsII, T, P, f, d)
    Tc = precision_of(EpsII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, p, A, E, V, R = a
    d = _grain_size(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    n_inv = inv(n)

    factors = @pow (
        A^-n_inv, (EpsII * FE)^n_inv, f^(-r * n_inv), d^(-p * n_inv), exp((E + P * V) / (n * R * T)),
    )
    τ = prod(factors) / FT
    return τ, (A, _intermediates(factors)...)
end

@inline function compute_τII(
        a::DiffusionCreep, EpsII::Quantity; T = 1K, P = 0Pa, f = 1NoUnits, d = nothing, kwargs...
    )
    Tc = precision_of(EpsII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_units Tc n, r, p, A, E, V, R = a
    d = _grain_size_units(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    n_inv = inv(n)

    τ = @pow A^(-n_inv) *
        (EpsII * FE)^n_inv *
        f^(-r * n_inv) *
        d^(-p * n_inv) *
        exp((E + P * V) / (n * R * T)) / FT

    return result_in_unit(a, τ, Pa)
end

function compute_τII!(
        TauII::AbstractArray{_T, N},
        a::DiffusionCreep,
        EpsII::AbstractArray;
        T = one(_T),
        P = zero(_T),
        f = one(_T),
        d = nothing,
        kwargs...,
    ) where {N, _T}
    for i in each_argument_index(TauII, EpsII, T, P, f, d)
        TauII[i] = compute_τII(
            a,
            convert_precision(_T, EpsII[i]);
            T = argument_at(T, i),
            P = argument_at(P, i),
            f = argument_at(f, i),
            d = argument_at(d, i),
        )
    end

    return nothing
end

@inline function dτII_dεII(
        a::DiffusionCreep,
        EpsII;
        T = one(precision(a)),
        P = zero(precision(a)),
        f = one(precision(a)),
        d = nothing,
        kwargs...,
    )
    return evaluate_widening(_dτII_dεII, a, EpsII, T, P, f, d)
end

@inline function _dτII_dεII(a::DiffusionCreep, EpsII, T, P, f, d)
    Tc = precision_of(EpsII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_val Tc n, r, p, A, E, V, R = a
    d = _grain_size(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    n_inv = inv(n)

    factors = @pow (
        FE, A^(-n_inv), f^(-r * n_inv), d^(-p * n_inv), (EpsII * FE)^(n_inv - 1),
        exp((E + P * V) / (n * R * T)),
    )
    dτ = prod(factors) / (FT * n)
    return dτ, (A, _intermediates(factors)...)
end

@inline function dτII_dεII(
        a::DiffusionCreep, EpsII::Quantity; T = 1K, P = 0Pa, f = 1NoUnits, d = nothing, kwargs...
    )
    Tc = precision_of(EpsII)
    T, P, f = convert_precision(Tc, T), convert_precision(Tc, P), convert_precision(Tc, f)
    @unpack_units Tc n, r, p, A, E, V, R = a
    d = _grain_size_units(Tc, a, d)
    FT, FE = convert_precision(Tc, a.FT), convert_precision(Tc, a.FE)

    n_inv = inv(n)

    dτ = @pow (
        FE *
            A^(-n_inv) *
            f^(-r * n_inv) *
            d^(-p * n_inv) *
            (EpsII * FE)^(n_inv - 1) *
            exp((E + P * V) / (n * R * T))
    ) / (FT * n)

    return result_in_unit(a, dτ, Pa * s)
end

# Print info
function show(io::IO, g::DiffusionCreep)
    return print(
        io,
        "DiffusionCreep: Name = $(unsafe_string(g.Name)), n=$(Value(g.n)), r=$(Value(g.r)), p=$(Value(g.p)), A=$(Value(g.A)), E=$(Value(g.E)), V=$(Value(g.V)), FT=$(g.FT), FE=$(g.FE)",
    )
end

# load collection of diffusion creep laws
include("Data/DiffusionCreep.jl")

using .Diffusion

"""
    SetDiffusionCreep["Name of Diffusion Creep"]
This is a dictionary with pre-defined creep laws
"""
function SetDiffusionCreep(
        name::F;
        d = nothing,
        n = nothing,
        r = nothing,
        p = nothing,
        A = nothing,
        E = nothing,
        V = nothing,
    ) where {F}
    kwargs = (; d, n, r, p, A, E, V)
    return Transform_DiffusionCreep(name, kwargs)
end

function SetDiffusionCreep(
        name::F,
        CharDim::GeoUnits{T};
        d = nothing,
        n = nothing,
        r = nothing,
        p = nothing,
        A = nothing,
        E = nothing,
        V = nothing,
    ) where {F, T <: Union{GEO, SI}}
    kwargs = (; d, n, r, p, A, E, V)
    return nondimensionalize(Transform_DiffusionCreep(name, kwargs), CharDim)
end

"""
    Transform_DiffusionCreep(name)
Transforms units from MPa, kJ etc. to basic units such as Pa, J etc.
"""
Transform_DiffusionCreep(name::F) where {F} = Transform_DiffusionCreep(diffusion_database(name))
Transform_DiffusionCreep(name::F, kwargs::NamedTuple) where {F} = Transform_DiffusionCreep(diffusion_database(name), kwargs)

function Transform_DiffusionCreep(name::F, CharDim::GeoUnits{U}) where {F, U <: Union{GEO, SI}}
    return Transform_DiffusionCreep(diffusion_database(name), CharDim)
end

function Transform_DiffusionCreep(p::AbstractCreepLaw{T}, CharDim::GeoUnits{U}) where {T, U <: Union{GEO, SI}}
    return nondimensionalize(Transform_DiffusionCreep(p), CharDim)
end

function Transform_DiffusionCreep(pp::AbstractCreepLaw{T}) where {T}

    @inline f1(A::T) where {T} = typeof(A).parameters[2].parameters[1][2].power
    @inline f2(A::T) where {T} = typeof(A).parameters[2].parameters[1][1].power

    d = uconvert(m, Value(pp.d))
    n = Value(pp.n)
    r = Value(pp.r)
    p = Value(pp.p)
    power_Pa = f1(pp.A)
    power_m = f2(pp.A)
    A_Pa = uconvert(Pa^(power_Pa) * m^(power_m) / s, Value(pp.A))
    E_J = uconvert(J / mol, Value(pp.E))
    V_m3 = uconvert(m^3 / mol, Value(pp.V))
    R = uconvert(J / mol / K, Value(pp.R))
    Apparatus = pp.Apparatus
    args = (Name = unsafe_string(pp.Name), d = d, n = n, p = p, r = r, A = A_Pa, E = E_J, V = V_m3, R = R, Apparatus = Apparatus)

    return DiffusionCreep(; args...)
end

function Transform_DiffusionCreep(pp::AbstractCreepLaw{T}, kwargs::NamedTuple) where {T}

    @inline f1(A::T) where {T} = typeof(A).parameters[2].parameters[1][2].power
    @inline f2(A::T) where {T} = typeof(A).parameters[2].parameters[1][1].power

    (; d, n, r, p, A, E, V) = kwargs

    d_new = uconvert(m, isnothing(d) ? Value(pp.d) : Value(GeoUnit(d)))

    n_new = isnothing(n) ? Value(pp.n) : Value(GeoUnit(n))
    r_new = isnothing(r) ? Value(pp.r) : Value(GeoUnit(r))
    p_new = isnothing(p) ? Value(pp.p) : Value(GeoUnit(p))
    A_new = isnothing(A) ? pp.A : GeoUnit(A)
    E_new = isnothing(E) ? Value(pp.E) : Value(GeoUnit(E))
    V_new = isnothing(V) ? Value(pp.V) : Value(GeoUnit(V))

    power_Pa = f1(A_new)
    power_m = f2(A_new)
    A_Pa = uconvert(Pa^(power_Pa) * m^(power_m) / s, Value(A_new))
    E_J = uconvert(J / mol, E_new)
    V_m3 = uconvert(m^3 / mol, V_new)
    R = uconvert(J / mol / K, Value(pp.R))
    Apparatus = pp.Apparatus
    args = (Name = unsafe_string(pp.Name), d = d_new, n = n_new, p = p_new, r = r_new, A = A_Pa, E = E_J, V = V_m3, R = R, Apparatus = Apparatus)

    return DiffusionCreep(; args...)
end
