using Test
using GeoParams
using RheologyCalculator
using ForwardDiff
const RC = RheologyCalculator
const RM = RheologyCalculator.RheologyModels

@testset "RheologyCalculator extension" begin
    @test Base.get_extension(GeoParams, :GeoParamsRheologyCalculatorExt) !== nothing
    @test_throws "has no RheologyCalculator equivalent" to_rcmodel(ConstantDensity())
end

@testset "viscous wrapper" begin
    dislocation = SetDislocationCreep(GeoParams.Dislocation.dry_olivine_Hirth_2003)
    laws = (
        dislocation,
        SetDiffusionCreep(GeoParams.Diffusion.dry_anorthite_Rybacki_2006),
        LinearViscous(; η = 1.0e21),
        SetPeierlsCreep(GeoParams.Peierls.dry_olivine_Goetze_1979),
        SetGrainBoundarySliding(GeoParams.GBS.hot_dry_olivine_Hirth_2003),
    )
    args = (; T = 1400.0, P = 1.0e9, d = 1.0e-3)
    τ, ε = 1.0e7, 1.0e-15
    for law in laws
        r = to_rcmodel(law)
        @test r isa RC.AbstractViscosity
        @test RC.compute_strain_rate(r; τ, args...) ≈ compute_εII(law, τ, args)
        @test RC.compute_stress(r; ε, args...) ≈ compute_τII(law, ε, args)
        @test RC.compute_viscosity(r; ε, args...) ≈ compute_τII(law, ε, args) / (2ε)
        @test RC.compute_viscosity_parallel(r; τ, args...) ≈ τ / (2 * compute_εII(law, τ, args))
        @test ForwardDiff.derivative(t -> RC.compute_strain_rate(r; τ = t, args...), τ) ≈
            dεII_dτII(law, τ, args)
    end
    # a linear law has a finite viscosity at zero strain rate and zero stress
    lin = to_rcmodel(LinearViscous(; η = 1.0e21))
    @test RC.compute_viscosity(lin; ε = 0.0, args...) == 1.0e21
    @test RC.compute_viscosity_parallel(lin; τ = 0.0, args...) == 1.0e21
    @test !RC.viscosity_depends_on_state(to_rcmodel(LinearViscous()))
    @test RC.viscosity_depends_on_state(to_rcmodel(dislocation))
end

@testset "elastic and plastic conversion" begin
    @test to_rcmodel(ConstantElasticity()) isa RM.IncompressibleElasticity
    e = to_rcmodel(ConstantElasticity(; G = 5.0e10, ν = 0.3))
    @test e isa RM.Elasticity
    @test e.G == 5.0e10
    @test e.K ≈ 2 * 5.0e10 * 1.3 / (3 * 0.4)

    p = to_rcmodel(DruckerPrager(; C = 1.0e6, ϕ = 30))
    @test p isa RM.DruckerPrager
    @test p.η_vp == 0
    @test p.C == 1.0e6
    @test p.ϕ == 30
    @test p.ψ == 0
    @test to_rcmodel(DruckerPrager_regularised(; η_vp = 1.0e20)).η_vp == 1.0e20
    cap = to_rcmodel(DruckerPragerCap(; pT = -2.0e5Pa, η_vp = 1.0e19Pa * s))
    @test cap isa RM.DruckerPragerCap
    @test cap.Pt == -2.0e5
    @test cap.η_vp == 1.0e19

    # softened parameters are evaluated at the accumulated plastic strain `EII`
    soft = DruckerPrager(;
        ϕ = 30, softening_ϕ = LinearSoftening(15.0, 30.0, 0.0, 1.0),
        softening_C = LinearSoftening((0.0, 1.0e7), (0.0, 1.0)),
    )
    @test to_rcmodel(soft).ϕ == 30
    @test to_rcmodel(soft, (; EII = 1.0)).ϕ ≈ 15
    @test to_rcmodel(soft, (; EII = 1.0)).C ≈ 0
    @test to_rcmodel(DruckerPragerCap(; Ψ = 10, softening_Ψ = LinearSoftening(0.0, 10.0, 0.0, 1.0)), (; EII = 1.0)).ψ ≈ 0
end

@testset "composite conversion" begin
    m = to_rcmodel(CompositeRheology(LinearViscous(), ConstantElasticity()))
    @test m isa RC.SeriesModel
    @test size(m) == (2, 0)
    @test m.leafs[1] isa RC.AbstractViscosity
    @test m.leafs[2] isa RM.IncompressibleElasticity

    m = to_rcmodel(CompositeRheology(LinearViscous(), Parallel(LinearViscous(; η = 1.0e21), ConstantElasticity())))
    @test size(m) == (1, 1)
    @test m.branches[1] isa RC.ParallelModel
    @test size(m.branches[1]) == (2, 0)

    # args reach every element
    soft = DruckerPrager(; ϕ = 30, softening_ϕ = LinearSoftening(15.0, 30.0, 0.0, 1.0))
    m = to_rcmodel(CompositeRheology(LinearViscous(), soft), (; EII = 1.0))
    @test m.leafs[2].ϕ ≈ 15

    mp = SetMaterialParams(; Phase = 1, CompositeRheology = CompositeRheology(LinearViscous(), ConstantElasticity()))
    @test to_rcmodel(mp) isa RC.SeriesModel
    @test_throws "has no RheologyCalculator equivalent" to_rcmodel(SetMaterialParams(; Phase = 1))

    inverse = InverseCreepLaw(LinearViscous(), LinearViscous())
    @test_throws "has no RheologyCalculator equivalent" to_rcmodel(CompositeRheology(LinearViscous(), inverse))
end

@testset "conformance with GeoParams engine" begin
    dislocation = SetDislocationCreep(GeoParams.Dislocation.dry_olivine_Hirth_2003)
    diffusion = SetDiffusionCreep(GeoParams.Diffusion.dry_anorthite_Rybacki_2006)
    peierls = SetPeierlsCreep(GeoParams.Peierls.dry_olivine_Goetze_1979)
    args = (; T = 1400.0, P = 1.0e9, d = 1.0e-3, dt = 1.0e11, τII_old = 1.0e6, P_old = 1.0e9)

    cases = (
        (dislocation, args),
        (CompositeRheology(diffusion, dislocation), args),
        (CompositeRheology(dislocation, ConstantElasticity()), args),
        (CompositeRheology(dislocation, ConstantElasticity(; ν = 0.3)), args),
        (CompositeRheology(LinearViscous(), Parallel(LinearViscous(; η = 1.0e21), ConstantElasticity())), args),
        (CompositeRheology(LinearViscous(; η = 1.0e22), ConstantElasticity(), DruckerPrager_regularised(; C = 1.0e6, η_vp = 1.0e19)), args),
        (CompositeRheology(peierls, dislocation), merge(args, (; T = 1000.0))),
    )
    for (c, a) in cases, εII in (1.0e-15, 1.0e-13)
        @test compute_τII_rc(c, εII, a) ≈ first(compute_τII(c, εII, a)) rtol = 1.0e-6
    end

    # nondimensional parameters and arguments
    CharDim = GEO_units()
    mp = SetMaterialParams(;
        Phase = 1, CharDim,
        CompositeRheology = CompositeRheology(dislocation, ConstantElasticity()),
    )
    c = mp.CompositeRheology[1]
    nd = (;
        T = nondimensionalize(1400.0K, CharDim), P = nondimensionalize(1.0e9Pa, CharDim),
        d = nondimensionalize(1.0e-3m, CharDim), dt = nondimensionalize(1.0e11s, CharDim),
        τII_old = nondimensionalize(1.0e6Pa, CharDim), P_old = nondimensionalize(1.0e9Pa, CharDim),
    )
    εII = nondimensionalize(1.0e-15 / s, CharDim)
    @test compute_τII_rc(mp, εII, nd) ≈ compute_τII(c, εII, nd) rtol = 1.0e-6

    # zero strain rate
    @test compute_τII_rc(CompositeRheology(diffusion, dislocation), 0.0, args) == 0
    @test compute_τII_rc(dislocation, 0.0, args) == 0
    maxwell = CompositeRheology(dislocation, ConstantElasticity())
    @test compute_τII_rc(maxwell, 0.0, args) ≈ compute_τII(maxwell, 0.0, args) rtol = 1.0e-6
    kelvin = CompositeRheology(LinearViscous(), Parallel(LinearViscous(; η = 1.0e21), ConstantElasticity()))
    @test compute_τII_rc(kelvin, 0.0, args) ≈ first(compute_τII(kelvin, 0.0, args)) rtol = 1.0e-6
end

@testset "compute_τII_rc argument checks" begin
    maxwell = CompositeRheology(LinearViscous(), ConstantElasticity())
    @test_throws "must contain the time step `dt`" compute_τII_rc(maxwell, 1.0e-15, (; T = 1000.0))
end
