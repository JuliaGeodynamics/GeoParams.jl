using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: HeatCapacity" begin
    whittington(Tcutoff) = T_HeatCapacity_Whittington(;
        a0 = 180.0J / mol / K, a1 = 240.0J / mol / K, b0 = 0.1J / mol / K^2, b1 = 0.02J / mol / K^2,
        c0 = 4.0e6J / mol * K, c1 = 1.0e5J / mol * K, molmass = 0.25kg / mol, Tcutoff
    )
    fields(Tg) = (;
        a0 = 1900.0J / kg / K, b0 = -0.1J / kg / K^2, c0 = 4.0e6J * K / kg, d0 = -18000.0J / kg / K^(1 // 2),
        a1 = 1400.0J / kg / K, b1 = 0.2J / kg / K^2, Tg,
    )
    whittingtons = (T_HeatCapacity_Whittington(), whittington(700.0K), whittington(0.0K))
    moitras = (T_HeatCapacity_Moitra(), T_HeatCapacity_Moitra(; fields(900.0K)...), T_HeatCapacity_Moitra(; fields(0.0K)...))
    smoothed = (
        T_HeatCapacity_Moitra_smoothed(),
        T_HeatCapacity_Moitra_smoothed(; fields(900.0K)..., ΔTg = 50.0K),
        T_HeatCapacity_Moitra_smoothed(; fields(0.0K)..., ΔTg = 5.0K),
    )
    constant(ρ) = ConstantDensity(; ρ = ρ * kg / m^3)
    mixtures = (
        ThreePhase_HeatCapacity(),
        ThreePhase_HeatCapacity(;
            ρ = ThreePhase_Density(; ρmelt = constant(2450.0), ρsolid = constant(3100.0), ρgas = constant(150.0)),
            Cpmelt = T_HeatCapacity_Whittington(),
            Cpsolid = ConstantHeatCapacity(; Cp = 950.0J / kg / K),
            Cpgas = ConstantHeatCapacity(; Cp = 2000.0J / kg / K),
        ),
    )
    densities = map(m -> m.ρ, mixtures)
    latents = map(Q_L -> Latent_HeatCapacity(; Cp = T_HeatCapacity_Whittington(), Q_L), (400.0e3J / kg, 250.0e3J / kg))
    laws = (whittingtons, whittingtons, moitras, moitras, smoothed, mixtures, densities, latents, latents)
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)

    for (; law, set, x, y, z, value) in read_golden("HeatCapacity.csv")
        compute, unit = law in (2, 4, 9) ? (compute_enthalpy, J / kg) :
            law == 7 ? (compute_density, kg / m^3) : (compute_heatcapacity, J / kg / K)
        p = laws[Int(law)][Int(set)]
        # `z` is 0 for a call without `dϕdT`
        more = law in (6, 7) ? (; ϕ_gas = y, ϕ_x = z) : (;)
        slope = law in (8, 9) && z == 1
        plain = (; T = x, P = 1.0e7, more..., (slope ? (; dϕdT = y) : (;))...)
        units = (; T = x * K, P = 1.0e7Pa, more..., (slope ? (; dϕdT = y / K) : (;))...)
        nondim = (;
            T = nondimensionalize(x * K, CD), P = nondimensionalize(1.0e7Pa, CD), more...,
            (slope ? (; dϕdT = nondimensionalize(y / K, CD)) : (;))...,
        )
        scale = ustrip(dimensionalize(1.0, unit, CD))
        results = (
            compute(p, plain), ustrip(unit, compute(p, units)),
            compute(nondimensionalize(p, CD), nondim) * scale,
        )
        for result in results
            @test isequal(isnan(result), isnan(value))
            isnan(value) || @test result ≈ value rtol = RTOL
        end
    end
end
