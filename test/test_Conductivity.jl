using Test, GeoParams, Unitful
import ForwardDiff as FD

@testset "Conductivity: call forms" begin
    laws = (
        ConstantConductivity(), T_Conductivity_Whittington(), T_Conductivity_Whittington_parameterised(),
        TP_Conductivity(), Set_TP_Conductivity("Mantle"), T_Conductivity_Moitra(), T_Conductivity_Moitra_smoothed(),
        IAPWS_H2O_Conductivity(), GasMixture_Conductivity(), Maxwell_Conductivity(),
    )
    args = (; T = 900.0, P = 1.0e8, X_co2 = 0.2, ϕ_gas = 0.3)
    for law in laws
        @test compute_conductivity(law; args...) === compute_conductivity(law, args)
    end

    # further arguments of an array call are ignored, as in a pointwise call
    T = [500.0, 1000.0]
    for law in (T_Conductivity_Whittington(), T_Conductivity_Whittington_parameterised())
        k = [compute_conductivity(law, (; T = t)) for t in T]
        @test compute_conductivity(law, T) ≈ k
        @test compute_conductivity(law, T, (; P = 1.0e8)) ≈ k
        @test law(T, (; P = 1.0e8)) ≈ k
        @test (@inferred compute_conductivity(law, Float32.(T))) isa Vector{Float32}
    end

    # the pressure may be left out of a call with units
    for (law, T) in ((TP_Conductivity(), 500.0), (Set_TP_Conductivity("Mantle"), 500.0), (IAPWS_H2O_Conductivity(; ρ = ConstantDensity(; ρ = 100.0kg / m^3)), 900.0))
        @test ustrip(Watt / m / K, compute_conductivity(law, (; T = T * K))) ≈ compute_conductivity(law, (; T))
    end
end

@testset "TP_Conductivity follows the precision of P and T" begin
    for law in (TP_Conductivity(), Set_TP_Conductivity("Mantle"))
        @test (@inferred compute_conductivity(law, (; T = 500.0f0))) isa Float32
        @test (@inferred compute_conductivity(law, (; P = 1.0f0, T = 500.0f0))) isa Float32
        @test compute_conductivity(law, (; P = 1.0f0, T = 500.123456789)) === compute_conductivity(law, (; P = 1.0, T = 500.123456789))
    end
    @test param_info(TP_Conductivity(; Name = "Custom")) isa MaterialParamsInfo
end

@testset "TP_Conductivity: array calls keep the shape of T" begin
    P, T = [0.0 100.0 200.0; 300.0 400.0 500.0], [300.0 500.0 700.0; 900.0 1100.0 1300.0]
    for law in (TP_Conductivity(), Set_TP_Conductivity("Mantle"))   # without and with pressure dependence
        k = @inferred compute_conductivity(law, P, T)
        @test size(k) == size(T)
        @test all(k[i] ≈ compute_conductivity(law, (; P = P[i], T = T[i])) for i in eachindex(P, T))
        @test ustrip.(Watt / m / K, compute_conductivity(law, P * MPa, T * K)) ≈ k
        # equal lengths, broadcastable shapes and different lengths
        for P_bad in (vec(P), P', P[1:1, :], P[1:1, 1:1], P[:, 1:2])
            @test_throws "Size of P and T arrays should be the same" compute_conductivity(law, P_bad, T)
        end
    end
end

@testset "IAPWS_H2O_Conductivity converts its coefficients" begin
    ρ = ConstantDensity(; ρ = 100.0kg / m^3)
    args = (; P = 1.0e8, T = 900.0)
    L0, L1 = (3, 1, 2, 1, 1), ntuple(i -> ntuple(j -> i - j, 6), 5)
    law = IAPWS_H2O_Conductivity(; ρ, L0 = Float64.(L0), L1 = map(L -> Float64.(L), L1))
    @test IAPWS_H2O_Conductivity(; ρ, L0, L1) === law
    @test IAPWS_H2O_Conductivity(; ρ, L0 = Float32.(L0), L1) === law
    @test IAPWS_H2O_Conductivity(; ρ, L0 = (3, 1.0, 2.0f0, 1, 1), L1) === law
    law32 = IAPWS_H2O_Conductivity(; ρ, Tref = 647.096f0K, ρref = 322.0f0kg / m^3, kref = 1.0f-3Watt / m / K, L0, L1)
    @test law32.L0 isa NTuple{5, Float32}
    @test compute_conductivity(law32, args) ≈ compute_conductivity(law, args) rtol = 1.0e-5
    @test_throws Exception IAPWS_H2O_Conductivity(; L0 = (1, 2, 3))
end

@testset "Conductivity constructors" begin
    law = T_Conductivity_Whittington_parameterised(1, 2.0f0, 3.0, 4, 5)
    @test compute_conductivity(law, (; T = 6.0)) == 10.0
    @test_throws ArgumentError T_Conductivity_Whittington_parameterised(1)

    for x in (0.0, -1.0, NaN, Inf)
        @test_throws "molmass > 0" T_Conductivity_Whittington(; molmass = x * kg / mol)
        @test_throws "ΔTg > 0" T_Conductivity_Moitra_smoothed(; ΔTg = x * K)
        @test_throws "Tref > 0" IAPWS_H2O_Conductivity(; Tref = x * K)
        @test_throws "ρref > 0" IAPWS_H2O_Conductivity(; ρref = x * kg / m^3)
        @test_throws "kref > 0" IAPWS_H2O_Conductivity(; kref = x * Watt / m / K)
    end
    CD = GEO_units()
    for law in (T_Conductivity_Whittington(), T_Conductivity_Moitra_smoothed(), IAPWS_H2O_Conductivity())
        fields = ntuple(i -> getfield(law, i), fieldcount(typeof(law)))
        @test typeof(law).name.wrapper(fields...) === law
        args = (; T = 900.0f0, P = 1.0f8)
        @test compute_conductivity(convert_precision(Float32, law), args) ≈ compute_conductivity(law, args)
        @test isbits(nondimensionalize(law, CD))
    end
end

@testset "smoothed Moitra conductivity: derivative far from Tg" begin
    # exp(-4(T - Tg)/ΔTg) exceeds the Float32 range below 556 K for the default width, and the
    # Float64 range at 300 K for a width of 3 K
    k(law, T) = compute_conductivity(law, (; T))
    Cp = ConstantHeatCapacity()
    for (law, T) in ((T_Conductivity_Moitra_smoothed(; Cp), 300.0f0), (T_Conductivity_Moitra_smoothed(; Cp, ΔTg = 3.0K), 300.0))
        @test FD.derivative(T -> k(law, T), T) ≈ FD.derivative(T -> k(T_Conductivity_Moitra(; Cp), T), T)
    end
    law = T_Conductivity_Moitra_smoothed(; Cp)
    for T in (990.0, 1000.0, 1010.0)
        @test FD.derivative(T -> k(law, T), T) ≈ (k(law, T + 1.0e-3) - k(law, T - 1.0e-3)) / 2.0e-3 rtol = 1.0e-6
    end
end

@testset "smoothed Moitra conductivity with its default heat capacity: derivative" begin
    k(law, T) = compute_conductivity(law, (; T))
    law = T_Conductivity_Moitra_smoothed()
    for T in (300.0f0, 500.0f0)
        dk = FD.derivative(T -> k(law, T), T)
        @test dk isa Float32
        @test dk ≈ FD.derivative(T -> k(T_Conductivity_Moitra(), T), Float64(T)) rtol = 1.0e-4
    end
end

@testset "derivatives at the ends of a range and at a branch" begin
    # A dual number with value 1 and a positive partial is not `<= 1`, so these laws compare plain values.
    args = (; T = 1200.0, P = 1.0e8)
    gas(X) = compute_conductivity(GasMixture_Conductivity(), (; args..., X_co2 = X))
    magma(ϕ) = compute_conductivity(Maxwell_Conductivity(), (; args..., ϕ_gas = ϕ))
    h = 1.0e-6
    for f in (gas, magma)
        @test FD.derivative(f, 1.0) ≈ (f(1.0) - f(1.0 - h)) / h rtol = 1.0e-4
        @test FD.derivative(f, 0.0) ≈ (f(h) - f(0.0)) / h rtol = 1.0e-4
        # the partial may have either sign
        @test FD.derivative(x -> f(1 - x), 0.0) ≈ -FD.derivative(f, 1.0)
        @test FD.derivative(x -> f(1 - x), 1.0) ≈ -FD.derivative(f, 0.0)
        @test isnan(f(-h)) && isnan(f(1 + h)) && isnan(f(NaN))
    end

    # at the branch point, a dual number takes the branch of its value
    for (law, T) in ((T_Conductivity_Whittington(), 846.0), (T_Conductivity_Moitra(), 1000.0)), slope in (1.0, -1.0)
        T_dual = FD.Dual(T, slope)
        @test FD.value(compute_conductivity(law, (; T = T_dual))) ≈ compute_conductivity(law, (; T))
        k = [zero(T_dual)]
        compute_conductivity!(k, law, (; T = [T_dual]))
        @test FD.value(only(k)) ≈ compute_conductivity(law, (; T))
    end
    law, T = T_Conductivity_Whittington(), 846.0
    @test all(s -> FD.value(only(compute_conductivity(law, [FD.Dual(T, s)]))) ≈ compute_conductivity(law, (; T)), (1.0, -1.0))
end

@testset "TP_Conductivity: array calls promote P and T" begin
    for law in (TP_Conductivity(), Set_TP_Conductivity("Mantle")), (P, T) in ((100.123456789, 500.0f0), (100.0f0, 500.123456789), (100.0f0, 500.0f0), (100, 500.0f0))
        k = compute_conductivity(law, (; P, T))
        @test only(@inferred compute_conductivity(law, [P], [T])) === k
        k_u = only(compute_conductivity(law, [P * MPa], [T * K]))
        @test ustrip(Watt / m / K, k_u) ≈ k && typeof(ustrip(k_u)) === typeof(k)
    end
end

@testset "the default H2O density needs a pressure" begin
    for law in (IAPWS_H2O_Conductivity(), GasMixture_Conductivity()), P in ((;), (; P = 0.0))
        @test isnan(compute_conductivity(law, (; T = 1200.0, P...)))
    end
end

@testset "a unitful dual temperature at a branch point" begin
    alloc(f, law, T) = @allocated f(law, (; T))
    for (f, law, T0) in (
            (compute_heatcapacity, T_HeatCapacity_Moitra(), 1000.0), (compute_conductivity, T_Conductivity_Moitra(), 1000.0),
            (compute_heatcapacity, T_HeatCapacity_Whittington(), 846.0), (compute_conductivity, T_Conductivity_Whittington(), 846.0),
        )
        plain = f(law, (; T = T0))
        for partial in (-1.0, 1.0), T in (FD.Dual(T0, partial) * K, FD.Dual(1000 * T0, partial) * u"mK", FD.Dual(T0 / 1000, partial) * u"kK")
            y = f(law, (; T))
            # the type of a unitful constant density depends on whether the law is dimensional
            law isa T_Conductivity_Moitra || @inferred f(law, (; T))
            @test FD.value(ustrip(upreferred(y))) ≈ plain
            alloc(f, law, T)
            @test alloc(f, law, T) == 0
        end
    end
    @test FD.value(ustrip(compute_heatcapacity(T_HeatCapacity_Moitra(), (; T = FD.Dual(1000.0, -1.0) * K)))) == 1650.0
end
