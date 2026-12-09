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
    @test !RC.viscosity_depends_on_state(to_rcmodel(LinearViscous()))
    @test RC.viscosity_depends_on_state(to_rcmodel(dislocation))
end
