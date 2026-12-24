using Test, GeoParams
using ForwardDiff: derivative
include("lean_golden/common.jl")

@testset "Lean conformance: EquationOfState" begin
    root = GeoParams.MaterialParameters.Density.largest_cubic_root
    rhyolite = (62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0)
    i = ntuple(i -> i - 1, 9)
    laws = (
        (IdealGas_Density(), IdealGas_Density(; Rs = 188.9J / kg / K)),
        (
            RedlichKwong_Density(),
            RedlichKwong_Density(;
                coeffs = (-100.0, 120.0, 110.0), T0 = 300.0K, Tref = 2.0K, Pref = 2.0e5Pa, ρref = 900.0kg / m^3
            ),
        ),
        (
            HalbachChatterjee_Density(),
            HalbachChatterjee_Density(; Tref = 1.8K, Pref = 101325.0Pa, ρref = 900.0kg / m^3),
        ),
        (
            Melt_DensityX(),
            Melt_DensityX(; oxd_wt = rhyolite),
            Melt_DensityX(;
                oxd_wt = rhyolite,
                MW = (0.05 .+ 0.01 .* i) .* (kg / mol),
                MV = (2.0e-5 .+ 1.0e-6 .* i) .* (m^3 / mol),
                dVdT = (1.0e-9 .* i) .* (m^3 / (mol * K)),
                dVdP = (-1.0e-16 .* i) .* (m^3 / (mol * Pa)),
                Tref = (1500.0 .+ 10.0 .* i) .* K,
                P0 = 2.0e5Pa,
            ),
            Melt_DensityX(; oxd_wt = (ntuple(_ -> 0.0, 8)..., 1.0)),
        ),
    )
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    ρ_char = ustrip(dimensionalize(1.0, kg / m^3, CD))
    for (; law, set, x, y, z, value) in read_golden("EquationOfState.csv")
        # the law passes coefficients that are both plain or both dual numbers
        if law == 5
            @test close_to(root(x, y), value, 1)
        elseif law == 6
            @test close_to(derivative(c -> root(c, y + zero(c)), x), value, 1)
        elseif law == 7
            @test close_to(derivative(d -> root(x + zero(d), d), y), value, 1)
        else
            p = laws[Int(law)][Int(set)]
            P, T = x, y
            water = law == 4 && z != -1 ? (; mH2O = z) : (;)   # -1: the stored content
            if isnan(value)
                @test isnan(compute_density(p, (; P, T, water...)))
                @test isnan(ustrip(kg / m^3, compute_density(p, (; P = P * Pa, T = T * K, water...))))
                continue
            end
            @test compute_density(p, (; P, T, water...)) ≈ value rtol = RTOL
            @test ustrip(kg / m^3, compute_density(p, (; P = P * Pa, T = T * K, water...))) ≈ value rtol = RTOL
            nd = (; P = nondimensionalize(P * Pa, CD), T = nondimensionalize(T * K, CD), water...)
            @test compute_density(nondimensionalize(p, CD), nd) * ρ_char ≈ value rtol = RTOL
        end
    end
end
