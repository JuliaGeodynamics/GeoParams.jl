using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: Conductivity" begin
    unit = Watt / m / K
    sublaws(ρ, cp) = (; ρ = ConstantDensity(; ρ = ρ * kg / m^3), Cp = ConstantHeatCapacity(; Cp = cp * J / kg / K))
    other = (; a0 = 5.0e-6m^2 / s * K^(41 // 100), b0 = 1.0e-10m^2 / s / K, a1 = -5.0e-8m^2 / s, b1 = 5.0e-10m^2 / s / K, Tg = 900.0K)
    constant(k) = ConstantConductivity(; k = k * unit)
    L0 = (3.0e-3, 1.0e-2, 5.0e-3, -2.0e-3, 5.0e-4)
    L1 = ntuple(i -> ntuple(j -> 0.1 * (i - 1) - 0.01 * (j - 1), 6), 5)

    crust = (
        (
            T_Conductivity_Whittington(),
            T_Conductivity_Whittington(;
                a0 = 210.0J / mol / K, a1 = 220.0J / mol / K, b0 = 0.09J / mol / K^2, b1 = 0.04J / mol / K^2,
                c0 = 4.0e6J / mol * K, c1 = 1.0e5J / mol * K, molmass = 0.25kg / mol, Tcutoff = 700.0K,
                rho = 2900.0kg / m^3, d = 6.0e-4m^2 / s * K, e = 5.0e-8m^2 / s, f = 8.0e-7m^2 / s, g = 2.0e-10m^2 / s / K
            ),
        ),
        (
            T_Conductivity_Whittington_parameterised(),
            T_Conductivity_Whittington_parameterised(;
                a = -1.0e-9Watt / m / K^4, b = 5.0e-6Watt / m / K^3, c = -0.007Watt / m / K^2, d = 4.5Watt / m / K, Ts = 280.0K
            ),
        ),
        (
            TP_Conductivity(),
            Set_TP_Conductivity("Mantle"),
            TP_Conductivity(; a = 1.0Watt / K / m, b = 100.0Watt / m, c = 50.0K, d = 0.0003 / MPa),
        ),
    )

    # the law of a row and its arguments, `P` in the unit that is the third element
    function setup((; law, set, P, T, u, v))
        if law <= 3
            return crust[Int(law)][Int(set)], (; P, T), MPa
        elseif law in (4, 5) && set == 3   # the default density and heat capacity
            return (law == 4 ? T_Conductivity_Moitra() : T_Conductivity_Moitra_smoothed()), (; T), Pa
        elseif law == 4
            params = set == 1 ? (;) : other
            return T_Conductivity_Moitra(; sublaws(u, v)..., params...), (; T), Pa
        elseif law == 5
            params = set == 1 ? (;) : (; other..., ΔTg = 1.0K)
            return T_Conductivity_Moitra_smoothed(; sublaws(u, v)..., params...), (; T), Pa
        elseif law == 6
            params = set == 1 ? (;) : (; Tref = 600.0K, ρref = 300.0kg / m^3, kref = 0.002Watt / m / K, L0, L1)
            return IAPWS_H2O_Conductivity(; ρ = ConstantDensity(; ρ = u * kg / m^3), params...), (; P = 1.0e5, T), Pa
        elseif law == 7
            return GasMixture_Conductivity(; kh2o = constant(u), kco2 = constant(v)), (; T = 1000.0, X_co2 = P), Pa
        elseif law == 8
            return Maxwell_Conductivity(; kmatrix = constant(u), kgas = constant(v)), (; T = 1000.0, ϕ_gas = P), Pa
        else
            return Maxwell_Conductivity(; kmatrix = T_Conductivity_Moitra(; sublaws(3000.0, 1050.0)...)), (; P, T, ϕ_gas = u, X_co2 = v), Pa
        end
    end

    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    k_char = ustrip(unit, dimensionalize(1.0, unit, CD))
    for row in read_golden("Conductivity.csv")
        law, args, P_unit = setup(row)
        args_u = haskey(args, :P) ? (; args..., T = args.T * K, P = args.P * P_unit) : (; args..., T = args.T * K)
        args_nd = map(x -> x isa Real ? x : nondimensionalize(x, CD), args_u)
        k = compute_conductivity(law, args)
        k_u = ustrip(unit, compute_conductivity(law, args_u))
        k_nd = compute_conductivity(nondimensionalize(law, CD), args_nd) * k_char
        if isnan(row.value)
            @test isnan(k) && isnan(k_u) && isnan(k_nd)
        else
            @test k ≈ row.value rtol = RTOL
            @test k_u ≈ row.value rtol = RTOL
            @test k_nd ≈ row.value rtol = RTOL
        end
        # the array methods have formulas of their own
        if row.law <= 2
            @test only(compute_conductivity(law, [row.T])) ≈ row.value rtol = RTOL
        elseif row.law == 3
            @test only(compute_conductivity(law, [row.P], [row.T])) ≈ row.value rtol = RTOL
        end
    end
end
