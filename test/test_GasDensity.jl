using Test, GeoParams, StaticArrays, LaTeXStrings
using ForwardDiff: derivative

@testset "GasDensity.jl" begin

    # Redlich-Kwong gas density -------------------------------------------
    rk = RedlichKwong_Density()
    @test isbits(rk)
    @test isdimensional(rk) === true
    @test param_info(rk).Equation isa LaTeXString
    @test sprint(show, rk) isa String
    @test occursin("Redlich-Kwong", sprint(show, rk))

    # reference value: ~360 kg/m³ at 200 MPa, 1200 K
    @test rk(; P = 2.0e8, T = 1200.0) ≈ 3.6e2 rtol = 0.1
    @test compute_density(rk, (; P = 2.0e8, T = 1200.0)) ≈ rk(; P = 2.0e8, T = 1200.0)
    @test rk((; P = 2.0e8, T = 1200.0)) ≈ rk(; P = 2.0e8, T = 1200.0)

    # monotonicity (plan acceptance)
    @test rk(; P = 1.0e8, T = 1123.15) > rk(; P = 1.0e8, T = 1173.15)   # hotter -> lighter
    @test rk(; P = 3.0e8, T = 1123.15) > rk(; P = 1.0e8, T = 1123.15)   # higher P -> denser

    # dimensional Quantity input hits the @unpack_units branch
    @test ustrip(kg / m^3, rk(; P = 200.0MPa, T = 1200.0K)) ≈ rk(; P = 2.0e8, T = 1200.0) rtol = 1.0e-6

    # degenerate P/T return NaN instead of silently returning Inf (P=0) or
    # throwing an opaque complex-exponentiation error
    @test isnan(rk(; P = 0.0, T = 1200.0))
    @test isnan(rk(; P = -1.0e5, T = 1200.0))
    @test isnan(rk(; P = 2.0e8, T = 200.0))          # T below the 273.15K reference
    @test isnan(rk(; P = 2.0e8, T = 273.15))          # exactly at the reference (τ=0)
    @test isnan(rk(; P = 0.0Pa, T = 1200.0K))         # Quantity path, not silently dropped
    # a cell with no gas phase must not depend on the gas EOS at all: ρgas is
    # only evaluated when ϕ_gas != 0, so an out-of-domain P/T never reaches a
    # strict EOS like RedlichKwong_Density when there is no gas to poison
    tp_guard = ThreePhase_Density(; ρgas = RedlichKwong_Density())
    @test isfinite(compute_density(tp_guard, (; P = 0.0, T = 1200.0, ϕ_gas = 0.0, ϕ_x = 0.3)))
    # but a genuinely gas-bearing cell still hits (and must respect) the guard
    @test isnan(compute_density(tp_guard, (; P = 0.0, T = 1200.0, ϕ_gas = 0.2, ϕ_x = 0.3)))

    # custom coefficients through the keyword constructor
    rk2 = RedlichKwong_Density(; coeffs = (-100.0, 120.0, 110.0))
    @test rk2.coeffs == (-100.0, 120.0, 110.0)

    # nondimensionalization round-trip: dimensionalized result matches
    CharDim = GEO_units(; viscosity = 1.0e19, length = 1000km)
    rk_nd = nondimensionalize(rk, CharDim)
    @test isdimensional(rk_nd) === false
    ρ_nd = rk_nd(;
        P = nondimensionalize(2.0e8Pa, CharDim),
        T = nondimensionalize(1200.0K, CharDim),
    )
    @test ustrip(dimensionalize(ρ_nd, kg / m^3, CharDim)) ≈ rk(; P = 2.0e8, T = 1200.0)

    # Ideal-gas density ----------------------------------------------------
    ig = IdealGas_Density()
    @test isbits(ig)
    @test isdimensional(ig) === true
    @test param_info(ig).Equation === L"\rho_g = P/(R_s T)"
    @test sprint(show, ig) isa String

    # ρ = P/(Rs T)
    @test ig(; P = 1.0e8, T = 1000.0) ≈ 1.0e8 / (461.5 * 1000.0)
    @test compute_density(ig, (; P = 1.0e8, T = 1000.0)) ≈ 1.0e8 / (461.5 * 1000.0)
    @test ig((; P = 1.0e8, T = 1000.0)) ≈ 1.0e8 / (461.5 * 1000.0)

    # exact analytic derivative ∂ρ/∂P = 1/(Rs T)
    @test derivative(P -> ig(; P, T = 1000.0), 1.0e8) ≈ 1.0 / (461.5 * 1000.0)

    # Quantity branch
    @test ustrip(kg / m^3, ig(; P = 100.0MPa, T = 1000.0K)) ≈ ig(; P = 1.0e8, T = 1000.0) rtol = 1.0e-6

    # nondim round-trip (homogeneous -> exact)
    ig_nd = nondimensionalize(ig, CharDim)
    @test isdimensional(ig_nd) === false
    ρig_nd = ig_nd(;
        P = nondimensionalize(1.0e8Pa, CharDim),
        T = nondimensionalize(1000.0K, CharDim),
    )
    @test ustrip(dimensionalize(ρig_nd, kg / m^3, CharDim)) ≈ ig(; P = 1.0e8, T = 1000.0)

    # Halbach & Chatterjee (1982) H2O gas density --------------------------
    hc = HalbachChatterjee_Density()
    @test isbits(hc)
    @test isdimensional(hc) === true
    @test param_info(hc).Equation isa LaTeXString
    @test occursin("Halbach & Chatterjee", sprint(show, hc))

    # (T in K, P in Pa, ρ in kg/m³) from IAPWS-95 (Wagner & Pruß 2002) via the
    # `iapws` Python package; the largest deviation on 0.1–400 MPa, 600–1200 °C is 0.8 %
    for (T, P, ρ) in (
            (873.15, 0.1e6, 0.248269), (873.15, 10.0e6, 26.0566), (873.15, 30.0e6, 87.3767),
            (873.15, 100.0e6, 374.208), (873.15, 400.0e6, 758.529), (1123.15, 30.0e6, 60.3768),
            (1123.15, 100.0e6, 212.861), (1273.15, 10.0e6, 17.1261), (1273.15, 400.0e6, 532.797),
            (1473.15, 100.0e6, 145.496),
            (573.15, 1.0e6, 3.87615),   # subcritical vapor: three real roots
        )
        @test hc(; P, T) ≈ ρ rtol = 0.01
    end
    # Halbach & Chatterjee (1982, Appendix A): V = 488.633 cm³/mol at 673.15 K and 100 bar
    @test hc(; P = 1.0e7, T = 673.15) ≈ 36.869 rtol = 1.0e-4
    @test compute_density(hc, (; P = 1.0e8, T = 1123.15)) == hc(; P = 1.0e8, T = 1123.15)
    allocs(f::F, args::Vararg{Any, N}) where {F, N} = (f(args...); @allocated f(args...))
    @test allocs(compute_density, hc, (; P = 1.0e8, T = 1123.15)) == 0

    # ideal gas as P → 0, with the fit's R = 83.143 cm³ bar/(mol K) and M = 18.0153 g/mol
    @test hc(; P = 1.0, T = 1000.0) ≈ 1.0 / (8.3143 / 0.0180153 * 1000.0) rtol = 1.0e-7

    @test isnan(hc(; P = 0.0, T = 1000.0))
    @test isnan(hc(; P = -1.0e5, T = 1000.0))
    @test isnan(hc(; P = 1.0e8, T = 0.0))
    @test isnan(hc(; P = 0.0Pa, T = 1000.0K))
    @test ustrip(kg / m^3, hc(; P = 100.0MPa, T = 1123.15K)) ≈ hc(; P = 1.0e8, T = 1123.15)
    @test hc(; P = 1.0f8, T = 1123.15f0) isa Float32
    @test hc(; P = 1.0f8, T = 1123.15f0) ≈ hc(; P = 1.0e8, T = 1123.15) rtol = 1.0e-5
    @test hc(; P = 1.0f5, T = 873.15f0) ≈ hc(; P = 1.0e5, T = 873.15) rtol = 1.0e-5

    hc_nd = nondimensionalize(hc, CharDim)
    @test isdimensional(hc_nd) === false
    ρhc_nd = hc_nd(; P = nondimensionalize(1.0e8Pa, CharDim), T = nondimensionalize(1123.15K, CharDim))
    @test ustrip(dimensionalize(ρhc_nd, kg / m^3, CharDim)) ≈ hc(; P = 1.0e8, T = 1123.15)

    # as the gas of a three-phase mixture
    tp_hc = ThreePhase_Density(; ρgas = hc)
    @test tp_hc(; P = 1.0e8, T = 1123.15, ϕ_gas = 0.2, ϕ_x = 0.3) ≈
        0.5 * 2300 + 0.2 * hc(; P = 1.0e8, T = 1123.15) + 0.3 * 2600

    # Three-phase density --------------------------------------------------
    tp = ThreePhase_Density(;
        ρmelt = ConstantDensity(ρ = 2300kg / m^3),
        ρsolid = ConstantDensity(ρ = 2600kg / m^3),
        ρgas = ConstantDensity(ρ = 1kg / m^3),
    )
    @test isbits(tp)
    @test isdimensional(tp) === true
    @test param_info(tp).Equation isa LaTeXString
    @test occursin("Three-phase", sprint(show, tp))

    # volume-fraction mixture: 40% crystals, no gas
    @test tp(; ϕ_gas = 0.0, ϕ_x = 0.4) ≈ 0.6 * 2300 + 0.4 * 2600
    @test compute_density(tp, (; ϕ_gas = 0.0, ϕ_x = 0.4)) ≈ 0.6 * 2300 + 0.4 * 2600
    @test tp((; ϕ_gas = 0.0, ϕ_x = 0.4)) ≈ 0.6 * 2300 + 0.4 * 2600

    # adding gas lowers the density
    @test tp(; ϕ_gas = 0.1, ϕ_x = 0.4) < tp(; ϕ_gas = 0.0, ϕ_x = 0.4)

    # default gas is ideal-gas: mixture responds to P, T through the EOS
    tp_rk = ThreePhase_Density()
    ρmix = tp_rk(; ϕ_gas = 0.2, ϕ_x = 0.3, P = 2.0e8, T = 1200.0)
    @test 0 < ρmix < 2600

    # nondim round-trip on the three-phase mixture (constant sub-densities)
    tp_nd = nondimensionalize(tp, CharDim)
    @test isdimensional(tp_nd) === false
    ρtp_nd = tp_nd(; ϕ_gas = 0.0, ϕ_x = 0.4)
    @test ustrip(dimensionalize(ρtp_nd, kg / m^3, CharDim)) ≈ tp(; ϕ_gas = 0.0, ϕ_x = 0.4)

    # SetMaterialParams accepts the new densities in the Density slot
    ph = SetMaterialParams(; Phase = 1, Density = RedlichKwong_Density())
    @test compute_density(ph, (; P = 2.0e8, T = 1200.0)) ≈ rk(; P = 2.0e8, T = 1200.0)

    # Quantity input through the mixture: a unit-aware gas EOS and a
    # ConstantDensity melt/solid must not mix a Quantity with a bare number
    for gas in (IdealGas_Density(), ConstantDensity(ρ = 1kg / m^3))
        tpq = ThreePhase_Density(; ρgas = gas)
        ρq = compute_density(tpq, (; P = 2.0e8Pa, T = 1200.0K, ϕ_gas = 0.05, ϕ_x = 0.4))
        @test ρq isa Quantity
        # ustrip to kg/m^3 only succeeds if the mixture is dimensionally a density
        @test ustrip(kg / m^3, ρq) ≈ compute_density(tpq, (; P = 2.0e8, T = 1200.0, ϕ_gas = 0.05, ϕ_x = 0.4)) rtol = 1.0e-6
    end
    # the gas EOS returns kg/m^3, not an unreduced equivalent
    @test unit(ig(; P = 100.0MPa, T = 1000.0K)) === unit(1.0kg / m^3)

    # Float32 structs stay Float32 end-to-end (GPU kernels are eltype-strict)
    rk32 = RedlichKwong_Density(;
        coeffs = (-112.528f0, 127.811f0, 112.04f0),
        T0 = 273.15f0K, Tref = 1.0f0K, Pref = 1.0f5Pa, ρref = 1.0f3kg / m^3,
    )
    @test rk32(; P = 2.0f8, T = 1200.0f0) isa Float32
    @test IdealGas_Density(; Rs = 461.5f0J / kg / K)(; P = 1.0f8, T = 1000.0f0) isa Float32

    # derivatives at low pressure, where two roots of the cubic merge near Z = 0
    for F in (Float32, Float64), P in F[1.0e-2, 1, 1.0e2, 1.0e4, 1.0e5], T in F(300):F(7):F(2400)
        ρ = hc(; P, T)
        @test derivative(P -> hc(; P, T), P) ≈ ρ / P rtol = 0.05
        @test derivative(T -> hc(; P, T), T) ≈ -ρ / T rtol = 0.1
    end
    for (P, T) in ((1.0e6, 900.0), (2.0e7, 640.0), (2.0e7, 700.0), (3.0e8, 1200.0))
        h = 1.0e-5
        ∂P(P, T) = derivative(P -> hc(; P, T), P)
        ∂T(P, T) = derivative(T -> hc(; P, T), T)
        @test ∂P(P, T) ≈ (hc(; P = P * (1 + h), T) - hc(; P = P * (1 - h), T)) / (2h * P) rtol = 1.0e-6
        @test ∂T(P, T) ≈ (hc(; P, T = T * (1 + h)) - hc(; P, T = T * (1 - h))) / (2h * T) rtol = 1.0e-6
        # second derivatives go through nested dual numbers
        @test derivative(P -> ∂P(P, T), P) ≈ (∂P(P * (1 + h), T) - ∂P(P * (1 - h), T)) / (2h * P) rtol = 1.0e-5
        @test derivative(P -> ∂T(P, T), P) ≈ derivative(T -> ∂P(P, T), T) rtol = 1.0e-8
    end

    # the three roots coincide at Z = 1/3, at 694.08 K and 32.23 MPa
    @test GeoParams.MaterialParameters.Density.largest_cubic_root(1 / 3, 1 / 27) ≈ 1 / 3
    @test all(
        isfinite(hc(; P = 3.222878904835936e7 + i * 2.0^-28, T = 694.0791250197105 + j * 2.0^-43))
            for i in -300:300, j in -300:300
    )

    # reference scales divide or multiply the density and must be positive
    @test_throws "HalbachChatterjee_Density requires Tref > 0; got Tref = 0.0 K" HalbachChatterjee_Density(; Tref = 0.0K)
    @test_throws "requires Pref > 0" HalbachChatterjee_Density(; Pref = -1.0e5Pa)
    @test_throws "requires ρref > 0" HalbachChatterjee_Density(; ρref = NaN * kg / m^3)
    @test_throws "RedlichKwong_Density requires Tref > 0" RedlichKwong_Density(; Tref = -1.0K)
    @test_throws "requires Pref > 0" RedlichKwong_Density(; Pref = 0.0Pa)
    @test_throws "requires ρref > 0" RedlichKwong_Density(; ρref = Inf * kg / m^3)
    @test_throws "requires a finite T0" RedlichKwong_Density(; T0 = NaN * K)
    @test_throws "requires finite coeffs" RedlichKwong_Density(; coeffs = (NaN, 1.0, 1.0))
    @test_throws "IdealGas_Density requires Rs > 0" IdealGas_Density(; Rs = 0.0J / kg / K)
    @test_throws ArgumentError IdealGas_Density(-461.5J / kg / K)
end
