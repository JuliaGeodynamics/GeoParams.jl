using Test, GeoParams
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
