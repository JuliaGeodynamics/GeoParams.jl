using Test
using GeoParams
using LaTeXStrings
using Unitful: DimensionError
import GeoParams.GBS

# measure inside a function: on Julia 1.10, @allocated at test scope counts boxing of the result
allocs(f::F, args::Vararg{Any, N}) where {F, N} = (f(args...); @allocated f(args...))

# Bytes allocated by keyword calls in a loop. The fixed arity matters: on Julia 1.10, a `Vararg` wrapper
# of a keyword call allocates by itself.
function total(law_function::F, law, xs, T, P) where {F}
    s = zero(eltype(xs))
    for x in xs
        s += law_function(law, x; T, P)
    end
    return s
end
function loop_allocs(law_function::F, law, xs, T, P) where {F}
    total(law_function, law, xs, T, P)
    return @allocated total(law_function, law, xs, T, P)
end

@testset "GrainBoundarySliding" begin

    # This tests the MaterialParameters structure
    CharUnits_GEO = GEO_units(; viscosity = 1Pa * s, length = 1m)

    # Define a linear viscous creep law ---------------------------------
    x1 = GrainBoundarySliding()
    @test isbits(x1)
    # the default A carries Pa^-n m^-p for any n, p
    @test GrainBoundarySliding(; n = 3, p = -3).A.unit == Pa^-3 * s^-1 * m^3
    @test param_info(x1).Equation === L"$\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}$"
    str = sprint(show, x1)
    @test occursin("GrainBoundarySliding:", str)
    @test Value(x1.n) == 3.5
    @test Value(x1.p) == -2.0
    @test Value(x1.A) == 6500.0MPa^(-3.5) * s^(-1) * µm^(2)
    @test Value(x1.d) == 1.0e-3m
    @test occursin("d=0.001 m", str)
    @test repr("text/plain", x1) isa String

    # perform a computation with the dislocation creep laws
    # Calculate EpsII, using a set of pre-defined values
    CharDim = GEO_units(;
        length = 1000km, viscosity = 1.0e19Pa * s, stress = 100MPa, temperature = 1000C
    )
    EpsII = GeoUnit(1.0s^-1)
    TauII = GeoUnit(0.3MPa)
    P = GeoUnit(1.0e9Pa)
    T = GeoUnit(1400.0C)
    d = GeoUnit(10.0mm)
    d_nd = nondimensionalize(d, CharDim)

    # compute a pure diffusion creep rheology
    p = SetGrainBoundarySliding(GBS.cold_dry_olivine_Hirth_2003; n = 3.1)
    @test p.n.val == 3.1

    # compute a pure diffusion creep rheology
    p = SetGrainBoundarySliding(GBS.cold_dry_olivine_Hirth_2003)
    T = 650.0 + 273.15
    args = (; T = T)
    TauII = 1.0e6
    ε = compute_εII(p, TauII, args)
    @test ε ≈ 8.968730687982234e-25 # stored default grain size d = 1 mm

    # same but while removing the tensor correction
    ε_notensor = compute_εII(remove_tensor_correction(p), TauII, args)
    @test ε_notensor ≈ 1.5143914737172087e-25

    # test with arrays
    τII_array = ones(10) * 1.0e6
    ε_array = similar(τII_array)
    T_array = ones(size(τII_array)) * (650.0 + 273.15)
    args_array = (; T = T_array)
    compute_εII!(ε_array, p, τII_array, args_array)
    @test ε_array[1] ≈ ε

    # compute when args are scalars
    compute_εII!(ε_array, p, τII_array, args)
    @test ε_array[1] ≈ ε

    # # test overriding the default values
    # a = SetGrainBoundarySliding(
    #     "Dry Olivine >= 1523K | Hirth and Kohlstedt (2003)"; V=1e-6m^3 / mol
    # )
    # @test Value(a.V) == 1.0e-6m^3 / mol

    # Do some basic checks on all creeplaws in the DB
    CharDim = GEO_units()
    creeplaw_list = grainboundarysliding_law_list()              # all creeplaws in database
    for fun in creeplaw_list
        p = SetGrainBoundarySliding(fun)                # original creep law
        p_nd = nondimensionalize(p, CharDim)                # non-dimensionalized
        @test isfinite(NumValue(p_nd.A))         # extreme n can over- or underflow the scaling
        @test p_nd == SetGrainBoundarySliding(fun, CharDim) # check that the non-dimensionalized version is the same as the original
        p_dim = dimensionalize(p, CharDim)                   # dimensionalized

        # Check that values are the same after non-dimensionalisation & dimensionalisation
        for field in fieldnames(typeof(p_dim))
            val_original = getfield(p, field)
            val_final = getfield(p_dim, field)
            if isa(val_original, GeoUnit)
                @test Value(val_original) == Value(val_final)
            end
        end

        # Perform computations with the rheology
        args = (T = 900.0, d = 100.0e-6)
        ε = 1.0e-15
        τ = compute_τII(p, ε, args)
        ε_test = compute_εII(p, τ, args)
        @test ε ≈ ε_test
    end

    # param_info resolves the builder from the stored Name (find_creep_law)
    info_named = param_info(SetGrainBoundarySliding(GBS.cold_dry_olivine_Hirth_2003))
    @test info_named isa MaterialParamsInfo
    @test !isempty(info_named.BibTex_Reference)
    @test isempty(param_info(GrainBoundarySliding()).BibTex_Reference)                # empty-name early return
    @test isempty(param_info(GrainBoundarySliding(; Name = "nope_xyz")).BibTex_Reference)  # unknown -> fallback

    # array stress computation + nondimensional unit transform
    g = SetGrainBoundarySliding(GBS.cold_dry_olivine_Hirth_2003)
    ε = fill(1.0e-15, 4)
    τ = zeros(4)
    compute_τII!(τ, g, ε; T = fill(1000.0, 4), P = zeros(4), d = fill(1.0e-3, 4))
    @test τ[1] ≈ 1.2245742476954252e8 rtol = 1.0e-6
    @test GeoParams.Transform_GrainBoundarySliding(GBS.cold_dry_olivine_Hirth_2003, GEO_units()) isa AbstractCreepLaw

    # grain size: stored value by default, a runtime `d` overrides it
    g = SetGrainBoundarySliding(GBS.hot_dry_olivine_Hirth_2003)
    @test Value(g.d) == 1.0e-3m
    g2 = SetGrainBoundarySliding(GBS.hot_dry_olivine_Hirth_2003; d = 0.1mm)
    @test Value(g2.d) ≈ 1.0e-4m # converted to m
    args = (; T = 1600.0, P = 1.0e9)
    τ0, ε0 = 1.0e7, 1.0e-15
    ε_stored = compute_εII(g, τ0, args)
    @test ε_stored ≈ compute_εII(g, τ0, (; args..., d = 1.0e-3))       # omitting d == stored d
    @test compute_εII(g, τ0, (; args..., d = 1.0e-4)) ≈ 100 * ε_stored  # p = -2
    @test compute_εII(g2, τ0, args) ≈ 100 * ε_stored
    τ_stored = compute_τII(g, ε0, args)
    @test τ_stored ≈ compute_τII(g, ε0, (; args..., d = 1.0e-3))
    @test compute_τII(g, ε0, (; args..., d = 1.0e-4)) ≈ τ_stored * 100^(-1 / 3.5)
    @test dεII_dτII(g, τ0, (; args..., d = 1.0e-4)) ≈ 100 * dεII_dτII(g, τ0, args)
    @test dτII_dεII(g, ε0, (; args..., d = 1.0e-4)) ≈ dτII_dεII(g, ε0, args) * 100^(-1 / 3.5)

    # Unitful methods
    uargs = (; T = 1600.0K, P = 1.0e9Pa)
    @test ustrip(compute_εII(g, τ0 * Pa, uargs)) ≈ ε_stored
    @test ustrip(compute_εII(g, τ0 * Pa; uargs..., d = 0.1mm)) ≈ 100 * ε_stored
    @test ustrip(Pa, compute_τII(g, ε0 / s; uargs..., d = 1mm)) ≈ τ_stored
    @test ustrip(Pa, compute_τII(g, ε0 / s, uargs)) ≈ τ_stored
    @test ustrip(dεII_dτII(g, τ0 * Pa; uargs..., d = 1mm)) ≈ dεII_dτII(g, τ0, args)
    @test ustrip(dτII_dεII(g, ε0 / s; uargs..., d = 1mm)) ≈ dτII_dεII(g, ε0, args)

    # arrays: runtime d as array, or the stored value
    τv = fill(τ0, 3)
    εv = zeros(3)
    compute_εII!(εv, g, τv; args...)
    @test all(εv .≈ ε_stored)
    compute_εII!(εv, g, τv; args..., d = [1.0e-3, 1.0e-4, 1.0e-3])
    @test εv ≈ [1, 100, 1] .* ε_stored

    # allocation-free and type stable, with and without runtime d
    f_stored(g, τ, T) = compute_εII(g, τ; T = T)
    f_rt(g, τ, T, d) = compute_εII(g, τ; T = T, d = d)
    f_stored(g, τ0, 1600.0)
    f_rt(g, τ0, 1600.0, 1.0e-3)
    @test allocs(f_stored, g, τ0, 1600.0) == 0
    @test allocs(f_rt, g, τ0, 1600.0, 1.0e-3) == 0
    @test (@inferred f_rt(g, τ0, 1600.0, 1.0e-3)) isa Float64
    @test f_rt(g, Float32(τ0), 1600.0f0, 1.0f-3) isa Float32

    # the stored grain size is nondimensionalized with the law
    CharDim = GEO_units()
    g_nd = SetGrainBoundarySliding(GBS.hot_dry_olivine_Hirth_2003, CharDim)
    @test g_nd.d.val ≈ nondimensionalize(1.0e-3m, CharDim)
end

# Each entry evaluated through GeoParams reproduces the printed law of its paper (σ in MPa, differential stress)
@testset "GBS database vs. printed laws" begin
    σ, T, P, d = 10.0, 250.0, 1.0e8, 100.0e-6
    for (law, A, n, dfac, m, Q, V) in (
            (GBS.dry_olivine_disGBS_Hansen_2011, 10^4.8, 2.9, d * 1.0e6, 0.7, 445.0e3, 0.0),     # d in μm
            (GBS.ice_GBS_warm_Goldsby_2001, 3.0e26, 1.8, d, 1.4, 192.0e3, -13.0e-6),             # d in m
            (GBS.ice_GBS_cold_Goldsby_2001, 3.9e-3, 1.8, d, 1.4, 49.0e3, -13.0e-6),
        )
        p = SetGrainBoundarySliding(law)
        ε = compute_εII(p, σ * 1.0e6 / p.FT, (; T, P, d)) * p.FE
        @test ε ≈ A * σ^n * dfac^-m * exp(-(Q + P * V) / (NumValue(p.R) * T)) rtol = 1.0e-6
    end
end

@testset "GrainBoundarySliding parameter checks" begin
    for (name, kw) in (
            ("d > 0", (; d = 0.0m)),
            ("n > 0", (; n = 0)),
            ("A ≥ 0", (; A = -1.0Pa^(-3.5) * m^2 / s)),
            ("R > 0", (; R = 0.0J / mol / K)),
            ("p", (; p = NaN, A = 1.0Pa^(-3.5) * m^2 / s)),
            ("E", (; E = NaN * J / mol)),
            ("V", (; V = Inf * m^3 / mol)),
        )
        @test_throws ArgumentError GrainBoundarySliding(; kw...)
        @test_throws "GrainBoundarySliding requires a finite $name" GrainBoundarySliding(; kw...)
    end
end

@testset "GrainBoundarySliding with A = 0" begin
    @test_throws "cannot store A" GrainBoundarySliding(; n = 3.5f0, A = 1.0e-55Pa^(-3.5) * m^2 / s)
    off = GrainBoundarySliding(; n = 3.5, A = 0.0Pa^(-3.5) * m^2 / s)
    off32 = GrainBoundarySliding(; n = 3.5f0, A = 0.0f0Pa^(-3.5) * m^2 / s)
    CharDim = GEO_units()
    for (law, T, P) in ((off, 1500.0, 1.0e9), (nondimensionalize(off, CharDim), 1.0, 1.0), (off32, 1500.0f0, 1.0f9))
        for x in (zero(T), one(T), 1.0f7 * one(T))
            @test compute_εII(law, x; T, P) === zero(T)
            @test dεII_dτII(law, x; T, P) === zero(T)
        end
        for x in (1.0f-15 * one(T), one(T))
            @test compute_τII(law, x; T, P) === typeof(T)(Inf)
            @test dτII_dεII(law, x; T, P) === typeof(T)(Inf)
        end
    end
    # in series with a viscous element, the law carries no strain rate
    viscous = LinearViscous(; η = 1.0e21Pa * s)
    args = (; T = 1500.0, P = 1.0e9)
    @test compute_τII(CompositeRheology(off, viscous), 1.0e-15, args) ≈ compute_τII(viscous, 1.0e-15, args)
end

@testset "copies of GrainBoundarySliding keep the gas constant" begin
    custom = GrainBoundarySliding(; R = 8.0J / mol / K)
    @test remove_tensor_correction(custom).R.val == 8.0
    CharDim = GEO_units()
    @test Transform_GrainBoundarySliding(custom, CharDim).R.val ≈ nondimensionalize(8.0J / mol / K, CharDim)
    unchanged = (; d = nothing, n = nothing, p = nothing, A = nothing, E = nothing, V = nothing)
    for law in (custom, nondimensionalize(custom, CharDim))
        @test Transform_GrainBoundarySliding(law).R.val == law.R.val
        @test Transform_GrainBoundarySliding(law, unchanged).R.val == law.R.val
    end
    law = nondimensionalize(custom, CharDim)
    @test remove_tensor_correction(law).R.val == law.R.val
end

@testset "GrainBoundarySliding derivatives at zero stress and strain rate" begin
    g = GrainBoundarySliding()
    args, uargs = (; T = 1500.0, P = 1.0e9), (; T = 1500.0K, P = 1.0e9Pa)
    @test dεII_dτII(g, 0.0; args...) == 0
    @test dτII_dεII(g, 0.0; args...) == Inf
    @test iszero(dεII_dτII(g, 0.0Pa; uargs...))
    linear = GrainBoundarySliding(; n = 1)
    @test dεII_dτII(linear, 0.0; args...) ≈ dεII_dτII(linear, 1.0e6; args...)
    @test dτII_dεII(linear, 0.0; args...) ≈ dτII_dεII(linear, 1.0e-15; args...)
end

# exp(-Q/RT) and σⁿ leave the Float32 range for strain rates and stresses inside it.
@testset "GrainBoundarySliding in Float32" begin
    for (law, args, τ) in (
            (
                SetGrainBoundarySliding(GBS.hot_dry_olivine_Hirth_2003),
                (; T = 800.0f0, P = 1.0f9, d = 1.0f-4), 1.0f9,
            ),
            (
                SetGrainBoundarySliding(GBS.ice_GBS_warm_Goldsby_2001, GEO_units()),
                (; T = 0.3927267f0, P = 100.0f0, d = 1.0f-8), 1.0f-3,
            ),
        )
        args64 = map(Float64, args)
        ε = Float32(compute_εII(law, Float64(τ); args64...))
        for (g, x) in ((compute_εII, τ), (dεII_dτII, τ), (compute_τII, ε), (dτII_dεII, ε))
            y = @inferred g(law, x; args...)
            @test y isa Float32
            @test y ≈ g(law, Float64(x); args64...) rtol = 1.0e-4
            @test loop_allocs(g, law, [x, x], args.T, args.P) == 0
        end
    end
end

@testset "SetGrainBoundarySliding needs a length in the unit of A" begin
    law = GBS.cold_dry_olivine_Hirth_2003
    @test_throws DimensionError SetGrainBoundarySliding(law; p = 0NoUnits, A = 1.0e-10Pa^(-3.5) / s)
end
