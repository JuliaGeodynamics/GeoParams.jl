using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: SimpleViscous" begin
    laws = (
        (
            ArrheniusType(),
            ArrheniusType(; η0 = 1.0e20Pa * s, E_η = 6.0e4K, T_O = 0K, T_η = 1273K),
            ArrheniusType(; η0 = 500Pa * s, E_η = 1.1e4K, T_O = -400K, T_η = 1400K),
            ArrheniusType(; η0 = 3.0e19Pa * s, E_η = 0K, T_O = 10K, T_η = 0K),
        ),
        (
            PowerlawViscous(),
            PowerlawViscous(; η0 = 1.0e22Pa * s, n = 0.3, ε0 = 1.0e-14 / s),
            PowerlawViscous(; η0 = 3.0e19Pa * s, n = 1, ε0 = 2.0e-15 / s),
            PowerlawViscous(; η0 = 10Pa * s, n = 2.3, ε0 = 1 / s),
            PowerlawViscous(; n = 30),
        ),
    )
    # function, unit of the invariant, unit of the result
    kinds = (
        (compute_εII, Pa, s^-1), (compute_τII, s^-1, Pa),
        (dεII_dτII, Pa, Pa^-1 * s^-1), (dτII_dεII, s^-1, Pa * s),
    )
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    for (; law, set, kind, x, T, value) in read_golden("SimpleViscous.csv")
        p = laws[Int(law)][Int(set)]
        f, ux, uy = kinds[Int(kind)]
        @test f(p, x; T) ≈ value rtol = RTOL
        # the default Arrhenius law is dimensionless
        law == 1 && set == 1 && continue
        @test ustrip(uconvert(uy, f(p, x * ux; T = T * K))) ≈ value rtol = RTOL
        y = f(nondimensionalize(p, CD), nondimensionalize(x * ux, CD); T = nondimensionalize(T * K, CD))
        @test ustrip(dimensionalize(y, uy, CD)) ≈ value rtol = RTOL
    end
end
