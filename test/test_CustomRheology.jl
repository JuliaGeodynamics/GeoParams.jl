using Test, GeoParams

## HOW TO DEFINE CUSTOM RHEOLOGY

# function to compute strain rate (compulsory)
@inline function custom_εII(a::CustomRheology, TauII; args...)
    η = custom_viscosity(a; args...)
    return (TauII / η) * 0.5
end

# function to compute deviatoric stress (compulsory)
@inline function custom_τII(a::CustomRheology, EpsII; args...)
    η = custom_viscosity(a; args...)
    return 2.0 * (η * EpsII)
end

# helper function (optional)
@inline function custom_viscosity(a::CustomRheology; P = 0.0, T = 273.0, depth = 0.0, kwargs...)
    η0, Ea, Va, T0, R, cutoff = a.args.η0,
        a.args.Ea, a.args.Va, a.args.T0, a.args.R,
        a.args.cutoff
    η = η0 * exp((Ea + P * Va) / (R * T) - Ea / (R * T0))
    correction = (depth ≤ 660.0e3) + (depth > 660.0e3) * 1.0e1
    return clamp(η * correction, cutoff...)
end

# constant parameters, these are typically wrapped into a struct (compulsory)
v_args = (; η0 = 5.0e20, Ea = 200.0e3, Va = 2.6e-6, T0 = 1.6e3, R = 8.3145, cutoff = (1.0e16, 1.0e25))

# create rheology struct
v1 = CustomRheology(custom_εII, custom_τII, v_args)

@testset "CustomRheology" begin
    args = (; depth = 1.0e3, P = 1.0e3 * 3300 * 9.81, T = 1.6e3)
    τII, εII = 1.0e3, 1.0e-15
    ε = compute_εII(v1, τII, args)
    τ = compute_τII(v1, εII, args)
    dεdτ = dεII_dτII(v1, τII, args)
    dτdε = dτII_dεII(v1, εII, args)
    @test (ε, τ, dεdτ, dτdε) == (
        9.936929394365625e-19,
        1.0063470920574456e6,
        9.936929394365625e-22,
        1.0063470920574455e21,
    )

    # CompositeRheologies
    v2 = ConstantElasticity()
    c = CompositeRheology(v1, v2)
    args = (; dt = Inf, depth = 1.0e3, P = 1.0e3 * 3300 * 9.81, T = 1.6e3)
    ε = compute_εII(c, τII, args)
    τ = compute_τII(c, εII, args)
    @test (ε, τ) == (9.936929394365625e-19, 1.0063470920574456e6)

    # in-place array routines (compute_εII! / compute_τII! for CustomRheology)
    sc = (; depth = 1.0e3, P = 1.0e3 * 3300 * 9.81, T = 1.6e3)
    arr_args = (; depth = fill(1.0e3, 4), P = fill(sc.P, 4), T = fill(1.6e3, 4))
    τarr = fill(1.0e3, 4)
    εarr = similar(τarr)
    compute_εII!(εarr, v1, τarr, arr_args)
    @test all(εarr .≈ compute_εII(v1, 1.0e3, sc))
    εin = fill(1.0e-15, 4)
    τout = similar(εin)
    compute_τII!(τout, v1, εin, arr_args)
    @test all(τout .≈ compute_τII(v1, 1.0e-15, sc))
end

# user functions with no, named, and arbitrary keywords
plain_εII(a, τII) = τII / 2a.args.η
plain_τII(a, εII) = 2a.args.η * εII
named_εII(a, τII; T = 0.0) = τII / 2(a.args.η + T)
named_τII(a, εII; T = 0.0) = 2(a.args.η + T) * εII
slurp_εII(a, τII; kwargs...) = named_εII(a, τII; T = get(kwargs, :T, 0.0))
slurp_τII(a, εII; kwargs...) = named_τII(a, εII; T = get(kwargs, :T, 0.0))
# keywords on a method of another arity do not affect the two-argument method
arity_εII(a; T = 0.0) = a.args.η + T
arity_εII(a, τII) = τII / 2a.args.η
arity_τII(a; T = 0.0) = a.args.η + T
arity_τII(a, εII) = 2a.args.η * εII

compute_allocs(v, x, args) =
    (@allocated compute_εII(v, x, args)) + (@allocated compute_τII(v, x, args))

@testset "CustomRheology keyword forms" begin
    # ηT is the viscosity the law must see when T = 1 is passed in args
    @testset "$strain" for (strain, stress, ηT) in (
            (plain_εII, plain_τII, 1.0),
            (arity_εII, arity_τII, 1.0),
            (named_εII, named_τII, 2.0),
            (slurp_εII, slurp_τII, 2.0),
        )
        v = CustomRheology(strain, stress, (; η = 1.0))
        for (args, η) in (((;), 1.0), ((; T = 1.0), ηT))
            @test @inferred(compute_εII(v, 1.0, args)) == 1 / 2η
            @test @inferred(compute_τII(v, 1.0, args)) == 2η
            @test dεII_dτII(v, 1.0, args) == 1 / 2η
            @test dτII_dεII(v, 1.0, args) == 2η
            compute_allocs(v, 1.0, args)
            @test compute_allocs(v, 1.0, args) == 0
        end
        out = zeros(2)
        compute_εII!(out, v, ones(2), (; T = ones(2)))
        @test out == fill(1 / 2ηT, 2)
        compute_τII!(out, v, ones(2), (; T = ones(2)))
        @test out == fill(2ηT, 2)
    end

    # state that a function with only named keywords does not declare is an error
    v = CustomRheology(named_εII, named_τII, (; η = 1.0))
    @test_throws MethodError compute_εII(v, 1.0, (; P = 1.0))
    @test_throws MethodError compute_τII(v, 1.0, (; P = 1.0))
end
