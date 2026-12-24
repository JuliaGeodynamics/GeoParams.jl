using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: MeltWeakening" begin
    thinning = PowerlawViscous(; η0 = 1.0e22Pa * s, n = 0.3, ε0 = 1.0e-14 / s)
    laws = (
        MeltWeakening(PowerlawViscous(); α = 26),
        MeltWeakening(thinning; α = 31),
        MeltWeakening(ArrheniusType(; η0 = 1.0e20Pa * s, E_η = 6.0e4K, T_O = 0K, T_η = 1273K); α = 0),
        MeltWeakening(
            DislocationCreep(; n = 3.5NoUnits, A = 1.1e-16Pa^(-7 // 2) / s, E = 5.3e5J / mol, V = 1.4e-5m^3 / mol);
            α = 31,
        ),
        MeltWeakening(MeltWeakening(thinning; α = 26); α = 4.5),
    )
    # function, unit of the invariant, unit of the result
    kinds = (
        (compute_εII, Pa, s^-1), (compute_τII, s^-1, Pa),
        (dεII_dτII, Pa, Pa^-1 * s^-1), (dτII_dεII, s^-1, Pa * s),
    )
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    T, P = 1500.0, 1.0e9
    T_nd, P_nd = nondimensionalize(T * K, CD), nondimensionalize(P * Pa, CD)
    for (; law, kind, x, phi, value) in read_golden("MeltWeakening.csv")
        p = laws[Int(law)]
        f, ux, uy = kinds[Int(kind)]
        @test f(p, x; T, P, ϕ = phi) ≈ value rtol = RTOL
        @test ustrip(uconvert(uy, f(p, x * ux; T = T * K, P = P * Pa, ϕ = phi))) ≈ value rtol = RTOL
        y = f(nondimensionalize(p, CD), nondimensionalize(x * ux, CD); T = T_nd, P = P_nd, ϕ = phi)
        @test ustrip(dimensionalize(y, uy, CD)) ≈ value rtol = RTOL
    end
end
