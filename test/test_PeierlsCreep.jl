using Test
using GeoParams
using LaTeXStrings
import GeoParams.Peierls

@testset "PeierlsCreep" begin

    # This tests the MaterialParameters structure
    CharUnits_GEO = GEO_units(; viscosity = 1Pa * s, length = 1m)

    # Define a linear viscous creep law ---------------------------------
    x1 = PeierlsCreep()
    @test isbits(x1)
    @test param_info(x1).Equation === L"$\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}$"
    str = sprint(show, x1)
    @test occursin("PeierlsCreep:", str)
    @test Value(x1.n) == 1.0
    @test Value(x1.q) == 2.0
    @test Value(x1.A) == 5.7e11s^(-1.0)
    @test repr("text/plain", x1) isa String

    # perform a computation with the dislocation creep laws
    # Calculate EpsII, using a set of pre-defined values
    CharDim = GEO_units(;
        length = 1000km, viscosity = 1.0e19Pa * s, stress = 100MPa, temperature = 1000C
    )
    EpsII = GeoUnit(1.0s^-1.0)
    TauII = GeoUnit(1.0e6MPa)
    T = GeoUnit(600C)

    # compute a pure diffusion creep rheology
    p = SetPeierlsCreep(Peierls.dry_olivine_Goetze_1979)
    T = 600 + 273.15
    args = (; T = T)
    TauII = 1.0e9
    ε = compute_εII(p, TauII, args)
    @test ε ≈ 2.3181145468270706e-9

    # same but while removing the tensor correction
    ε_notensor = compute_εII(remove_tensor_correction(p), TauII, args)
    @test ε_notensor ≈ 6.197048346429745e-14

    # test with arrays
    τII_array = ones(10) * 1.0e9
    ε_array = similar(τII_array)
    T_array = ones(size(τII_array)) * (600.0 + 273.15)
    args_array = (; T = T_array)

    compute_εII!(ε_array, p, τII_array, args_array)
    @test ε_array[1] ≈ ε

    # compute when args are scalars
    compute_εII!(ε_array, p, τII_array, args)
    @test ε_array[1] ≈ ε
    # ===

    # test overriding the default values
    # a = SetPeierlsCreep("Dry Olivine | Goetze and Evans (1979)"; E=535.0kJ / mol)
    # @test Value(a.E) == 535.0kJ / mol

    # Do some basic checks on all creeplaws in the DB
    CharDim = GEO_units()
    creeplaw_list = peierls_law_list()       # all creeplaws in database
    for fun in creeplaw_list
        p = SetPeierlsCreep(fun)                # original creep law
        p_nd = nondimensionalize(p, CharDim)        # non-dimensionalized
        @test p_nd == SetPeierlsCreep(fun, CharDim) # check that the non-dimensionalized version is the same as the original
        p_dim = dimensionalize(p, CharDim)           # dimensionalized

        # Check that values are the same after non-dimensionalisation & dimensionalisation
        for field in fieldnames(typeof(p_dim))
            val_original = getfield(p, field)
            val_final = getfield(p_dim, field)
            if isa(val_original, GeoUnit)
                @test Value(val_original) == Value(val_final)
            end
        end

        # Perform computations with the rheology
        args = (T = 500.0, τII_old = 2.2e9)
        ε = 1.0e-7
        τ = compute_τII(p, ε, args)
        ε_test = compute_εII(p, τ, args)
        @test ε ≈ ε_test
    end

    # param_info resolves the builder from the stored Name (find_creep_law)
    info_named = param_info(SetPeierlsCreep(Peierls.dry_olivine_Goetze_1979))
    @test info_named isa MaterialParamsInfo
    @test !isempty(info_named.BibTex_Reference)
    @test isempty(param_info(PeierlsCreep()).BibTex_Reference)                # empty-name early return
    @test isempty(param_info(PeierlsCreep(; Name = "nope_xyz")).BibTex_Reference)  # unknown -> fallback

    @testset "PeierlsCreep stress paths" begin
        a = SetPeierlsCreep(Peierls.dry_olivine_Goetze_1979)
        # dimensional (Quantity) compute_τII — regression value
        τq = compute_τII(a, 1.0e-15 / s; T = 1000K)
        @test ustrip(uconvert(u"Pa", τq)) ≈ 1.1562073728905828e8 rtol = 1.0e-6
        # array compute_τII! matches the scalar result
        ε = fill(1.0e-15, 4)
        τ = similar(ε)
        compute_τII!(τ, a, ε; T = fill(1000.0, 4))
        @test τ[1] ≈ 1.1562073728905828e8 rtol = 1.0e-6
        # AD derivative — regression value
        @test dτII_dεII(a, 1.0e-15; T = 1000.0) ≈ 3.898110451060781e22 rtol = 1.0e-6
    end

    # Database laws against the papers: ε̇ = A exp(-E/RT (1 - (σ/σP)^p)^q), with σ the differential stress
    # (σ = √3 τII) and ε̇ the axial strain rate (ε̇II = ε̇ / (2/√3)). σ = 1 GPa, T = 873 K.
    σ, T = 1.0e9, 873.0
    for (law, A, E, σP, pp, q) in (
            (Peierls.dry_olivine_Goetze_1979, 5.7e11, 536.0e3, 8.5e9, 1.0, 2.0),     # Goetze & Evans (1979), eq. (1a)
            (Peierls.dry_olivine_Demouchy_2013, 1.0e6, 450.0e3, 15.0e9, 0.5, 2.0),   # Demouchy et al. (2013), eq. (4)
            (Peierls.dry_olivine_Idrissi_2016, 1.0e6, 566.0e3, 3.8e9, 0.5, 2.0),     # Idrissi et al. (2016), eq. (1)
        )
        a = SetPeierlsCreep(law)
        @test compute_εII(a, σ / sqrt(3); T) ≈ A * exp(-E / (NumValue(a.R) * T) * (1 - (σ / σP)^pp)^q) / (2 / sqrt(3)) rtol = 1.0e-6
    end
end

@testset "PeierlsCreep parameter checks" begin
    for (kw, msg) in (
            ((; q = 0.0), "requires a finite q > 0; got q = 0.0"),
            ((; o = -1.0), "requires a finite o > 0; got o = -1.0"),
            ((; TauP = 0.0Pa), "requires a finite TauP > 0"),
            ((; A = -1.0 / s), "requires a finite A > 0"),
            ((; E = 0.0J / mol), "requires a finite E > 0"),
            ((; R = NaN * J / mol / K), "requires a finite R > 0"),
        )
        @test_throws ArgumentError PeierlsCreep(; kw...)
        @test_throws msg PeierlsCreep(; kw...)
    end
end

@testset "PeierlsCreep keeps its gas constant" begin
    a = PeierlsCreep(; R = 8.0J / mol / K)
    @test Value(remove_tensor_correction(a).R) == 8.0J / mol / K
    @test Value(Transform_PeierlsCreep(a).R) == 8.0J / mol / K
    a_nd = nondimensionalize(PeierlsCreep(), GEO_units())
    @test remove_tensor_correction(a_nd).R == a_nd.R
end

@testset "PeierlsCreep Float32 underflow of the exponential" begin
    a = SetPeierlsCreep(Peierls.dry_olivine_Goetze_1979)
    # exp(-E/RT (...)^q) is zero or subnormal in Float32, the strain rate is not
    for (τ, T) in ((5.0e8, 500.0), (1.0e8, 600.0), (0.0, 600.0))
        ε32 = @inferred compute_εII(a, Float32(τ); T = Float32(T))
        @test ε32 isa Float32
        @test ε32 ≈ compute_εII(a, τ; T) rtol = 1.0e-4
    end
end

@testset "PeierlsCreep derivative at zero stress" begin
    # σ^o has an infinite slope at zero for o < 1
    a = SetPeierlsCreep(Peierls.dry_olivine_Demouchy_2013)
    @test dεII_dτII(a, 0.0; T = 1000.0) == Inf
end

@testset "PeierlsCreep at and above the Peierls stress" begin
    T = 1600.0
    laws = (map(SetPeierlsCreep, peierls_law_list())..., PeierlsCreep(; q = 1.5), PeierlsCreep(; q = 1.4, o = 0.7))
    for a in laws
        τP = NumValue(a.TauP) / a.FT
        highest = NumValue(a.A) / a.FE
        @test issorted(compute_εII(a, x * τP; T) for x in 0:0.1:2)
        for x in (1.1, 2.0)
            @test compute_εII(a, x * τP; T) ≈ highest
            @test compute_εII(a, x * τP * Pa; T = T * K) ≈ highest / s
            @test dεII_dτII(a, x * τP; T) == 0
            @test dεII_dτII(a, x * τP * Pa; T = T * K) == 0 / (Pa * s)
        end
        # slope below the Peierls stress, by central differences
        τ, h = 0.6τP, 1.0e-6τP
        @test dεII_dτII(a, τ; T) ≈ (compute_εII(a, τ + h; T) - compute_εII(a, τ - h; T)) / 2h rtol = 1.0e-6
    end
end

@testset "PeierlsCreep inverse" begin
    T = 1600.0
    laws = (
        map(SetPeierlsCreep, peierls_law_list())..., PeierlsCreep(; q = 1.4, o = 0.7), PeierlsCreep(; q = 0.6, o = 2.0),
        PeierlsCreep(; o = 1.5),
    )
    for a in laws
        τP = NumValue(a.TauP) / a.FT
        lowest, highest = compute_εII(a, 0.0; T), NumValue(a.A) / a.FE
        for x in (0.01, 0.3, 0.9, 1.0)
            ε = compute_εII(a, x * τP; T)
            @test compute_τII(a, ε; T) ≈ x * τP rtol = 1.0e-6
        end
        for x in (0.01, 0.3, 0.9)
            ε = compute_εII(a, x * τP; T)
            @test dτII_dεII(a, ε; T) * dεII_dτII(a, x * τP; T) ≈ 1 rtol = 1.0e-6
        end
        # `nextfloat` and `prevfloat`: rounding at the ends must not leave the domain of ^
        for ε in (0.0, 1.0e-15 * lowest, prevfloat(lowest), lowest, nextfloat(lowest))
            @test 0 <= compute_τII(a, ε; T) < 1.0e-4τP
        end
        for ε in (0.0, 0.5lowest)
            @test compute_τII(a, ε; T) == 0
            @test dτII_dεII(a, ε; T) == 0
            @test compute_τII(a, ε / s; T = T * K) == 0Pa
        end
        for ε in (nextfloat(highest), 2highest)
            @test compute_τII(a, ε; T) ≈ τP
            @test dτII_dεII(a, ε; T) == 0
            @test compute_τII(a, ε / s; T = T * K) ≈ τP * Pa
        end
    end
end

@testset "PeierlsCreep inverse in Float32" begin
    # ε F_E / A is zero or subnormal in Float32, the stress and its slope are not
    a = SetPeierlsCreep(Peierls.dry_olivine_Goetze_1979)
    for (f, ε, T) in (
            (compute_τII, 1.0f-36, 300.0f0), (compute_τII, 1.0f-28, 300.0f0), (dτII_dεII, 1.0f-28, 300.0f0),
            (compute_τII, 1.0f-15, 1600.0f0), (dτII_dεII, 1.0f-15, 1600.0f0), (compute_τII, 0.0f0, 300.0f0),
        )
        y = @inferred f(a, ε; T)
        @test y isa Float32
        @test y ≈ f(a, Float64(ε); T = Float64(T)) rtol = 1.0e-4
    end
end

function peierls_allocations(f::F, a, x, args) where {F}
    f(a, x, args)
    return @allocated f(a, x, args)
end

@testset "PeierlsCreep does not allocate" begin
    a = SetPeierlsCreep(Peierls.dry_olivine_Demouchy_2013)
    for law in (a, convert_precision(Float32, a)), R in (Float32, Float64), T in (1000.0, 1600.0)
        args = (; T = R(T))
        for (f, x) in (
                (compute_εII, R(1.0e9)), (dεII_dτII, R(1.0e9)), (compute_εII, R(1.0e10)),
                (compute_τII, R(1.0e-15)), (dτII_dεII, R(1.0e-15)), (compute_τII, R(1.0e-30)), (compute_τII, R(1.0e7)),
            )
            @test peierls_allocations(f, law, x, args) == 0
        end
    end
end

@testset "PeierlsCreep in dimensional and nondimensional units" begin
    CharDim = GEO_units()
    for law in peierls_law_list()
        a, a_nd = SetPeierlsCreep(law), SetPeierlsCreep(law, CharDim)
        τP = NumValue(a.TauP) / a.FT
        for T in (900.0, 1600.0), x in (0.0, 0.5, 1.5)
            τ_nd, T_nd = nondimensionalize(x * τP * Pa, CharDim), nondimensionalize(T * K, CharDim)
            ε = compute_εII(a, x * τP; T)
            @test ustrip(s^-1, dimensionalize(compute_εII(a_nd, τ_nd; T = T_nd), s^-1, CharDim)) ≈ ε rtol = 1.0e-9
            for c in (0.5, 2.0)
                ε_nd = nondimensionalize(c * ε / s, CharDim)
                @test ustrip(Pa, dimensionalize(compute_τII(a_nd, ε_nd; T = T_nd), Pa, CharDim)) ≈ compute_τII(a, c * ε; T) rtol = 1.0e-9
            end
        end
    end
end

@testset "PeierlsCreep in a composite" begin
    v, el = LinearViscous(; η = 1.0e21Pa * s), ConstantElasticity()
    for law in peierls_law_list()
        a = SetPeierlsCreep(law)
        # every stress strains the Peierls element faster than 1e-15 / s
        for c in (CompositeRheology(a, v), CompositeRheology(a, el)), f in (compute_τII, compute_τII_AD)
            args = (; T = 1600.0, τII_old = 0.0, dt = 1.0e10)
            @test compute_εII(c, 0.0, args) > 1.0e-15
            @test f(c, 1.0e-15, args) == 0
        end
        # an elastic stress to relax gives a stress above zero although compute_τII(a, 1e-18) == 0
        c = CompositeRheology(a, el)
        args = (; T = 1000.0, τII_old = 1.0e7, dt = 1.0e10)
        τ = compute_τII(c, 1.0e-18, args)
        @test τ > 0
        @test compute_εII(c, τ, args) - 1.0e-18 ≈ 0 atol = 1.0e-6 * args.τII_old / (2 * NumValue(el.G) * args.dt)
    end
end
