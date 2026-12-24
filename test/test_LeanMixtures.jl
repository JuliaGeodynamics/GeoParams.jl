using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: Mixtures" begin
    ρ(x) = ConstantDensity(; ρ = x * kg / m^3)
    rock = PT_Density(; ρ0 = 2700.0kg / m^3, α = 2.0e-5 / K, β = 5.0e-11 / Pa, T0 = 300.0K, P0 = 1.0e5Pa)
    liquid = Compressible_Density(; ρ0 = 2300.0kg / m^3, β = 1.0e-10 / Pa, P0 = 1.0e5Pa)
    warm = T_Density(; ρ0 = 2400.0kg / m^3, α = 6.0e-5 / K, T0 = 1200.0K)
    gas = IdealGas_Density()
    a(x) = x * Pa^(-1 // 2)
    laws = (
        (PT_Density(), rock),
        (Compressible_Density(), liquid),
        (T_Density(), warm),
        (MeltDependent_Density(), MeltDependent_Density(; ρsolid = rock, ρmelt = liquid)),
        (
            BubbleFlow_Density(),
            BubbleFlow_Density(; c0 = 0.05),
            BubbleFlow_Density(; ρmelt = rock, ρgas = warm, c0 = 0.03, a = a(6.4e-6)),
            BubbleFlow_Density(; ρmelt = liquid, ρgas = ρ(20.0), c0 = 1.0, a = a(8.0e-5)),
            BubbleFlow_Density(; c0 = 0.05, a = a(0.0)),
            BubbleFlow_Density(; c0 = 0.0, a = a(0.0)),
            BubbleFlow_Density(; ρmelt = rock, ρgas = gas, c0 = 0.05),
            BubbleFlow_Density(; ρmelt = rock, ρgas = HalbachChatterjee_Density(), c0 = 0.0),
        ),
        (
            GasPyroclast_Density(),
            GasPyroclast_Density(; ρmelt = liquid, ρgas = gas, δ = 0.4, β = 0.3),
            GasPyroclast_Density(; ρmelt = rock, ρgas = gas, δ = 0.0, β = 1.0),
            GasPyroclast_Density(; ρmelt = rock, ρgas = gas, δ = 1.0, β = 0.5),
        ),
        (
            ThreePhase_Density(),
            ThreePhase_Density(; ρmelt = liquid, ρsolid = rock, ρgas = HalbachChatterjee_Density()),
        ),
    )
    phases = map((1, 2, 3)) do i
        SetMaterialParams(; Phase = i, Density = laws[i][1])
    end
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    phases_nd = map(p -> nondimensionalize(p, CD), phases)
    ρ_char = ustrip(dimensionalize(1.0, kg / m^3, CD))
    for (; law, set, P, T, x, y, value) in read_golden("Mixtures.csv")
        nd = (; P = nondimensionalize(P * Pa, CD), T = nondimensionalize(T * K, CD))
        if law >= 8
            ratios = (x, y, law == 8 ? 1 - x - y : y)
            @test compute_density_ratio(ratios, phases, (; P, T)) ≈ value rtol = RTOL
            @test compute_density(phases, ratios, (; P, T)) ≈ value rtol = RTOL
            @test ustrip(kg / m^3, compute_density_ratio(ratios, phases, (; P = P * Pa, T = T * K))) ≈ value rtol = RTOL
            @test compute_density_ratio(ratios, phases_nd, nd) * ρ_char ≈ value rtol = RTOL
            continue
        end
        p = laws[Int(law)][Int(set)]
        fractions = law == 4 ? (; ϕ = x) : law == 7 ? (; ϕ_gas = x, ϕ_x = y) : (;)
        @test compute_density(p, (; P, T, fractions...)) ≈ value rtol = RTOL
        @test compute_density(nondimensionalize(p, CD), (; nd..., fractions...)) * ρ_char ≈ value rtol = RTOL
        @test ustrip(kg / m^3, compute_density(p, (; P = P * Pa, T = T * K, fractions...))) ≈ value rtol = RTOL
    end
end
