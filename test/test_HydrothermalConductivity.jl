using Test
using GeoParams
import ForwardDiff

@testset "Conductivity enhanced by hydrothermal circulation" begin
    CharDim = GEO_units()
    law = Hydrothermal_Conductivity()
    k(s, T, z) = compute_conductivity(s, (; T, z))
    @test isbits(law)

    @testset "limits" begin
        @test k(law, 300.0, 0.0) ≈ 8 * 3.0                      # surface: Nu0 krock
        @test k(law, 300.0, 8660.0) == 3.0                      # at and below the penetration depth
        @test k(law, 300.0, 2.0e4) == 3.0
        @test k(law, 873.15, 1.0e3) == 3.0                      # closed permeability
        @test k(law, 1200.0, 0.0) == 3.0
        @test k(law, 300.0, -500.0) == k(law, 300.0, 0.0)       # above the surface
        @test k(Hydrothermal_Conductivity(Nu0 = 1.0NoUnits), 300.0, 1.0e3) == 3.0
    end

    @testset "published parameterisations" begin
        # Cao et al. (2019), eq. 10: k0 Nu exp(ln(1/Nu) z/Z)
        cao = Hydrothermal_Conductivity(Nu0 = 5.0NoUnits, T_low = 623.15K, T_high = 623.15K)
        for z in (0.0, 1.0e3, 4.0e3, 8.0e3)
            @test k(cao, 500.0, z) ≈ 3.0 * 5 * exp(log(1 / 5) * z / 8660)
        end
        @test k(cao, 624.0, 1.0e3) == 3.0
        # constant Nusselt number above 6 km and below 600 °C (Phipps Morgan & Chen, 1993)
        step = Hydrothermal_Conductivity(T_low = 873.15K, T_high = 873.15K, Z_h = 6km, decay = false)
        @test k(step, 870.0, 5.9e3) == 24.0
        @test k(step, 874.0, 5.9e3) == 3.0
        @test k(step, 870.0, 6.1e3) == 3.0
    end

    @testset "transition" begin
        @test k(law, 773.15, 0.0) ≈ 3 * (1 + 7 / 2)             # half of the permeability at the mean temperature
        ks = [k(law, T, 2.0e3) for T in 650.0:0.1:900.0]
        @test all(diff(ks) .<= 0)
        @test maximum(abs, diff(ks)) < 0.02                     # no jump
        for T in (673.15, 873.15)                               # smooth at both ends
            @test k(law, T - 1.0e-3, 0.0) ≈ k(law, T + 1.0e-3, 0.0) rtol = 1.0e-6
        end
        dk(T) = ForwardDiff.derivative(x -> k(law, x, 2.0e3), T)
        @test dk(773.15) ≈ (k(law, 773.16, 2.0e3) - k(law, 773.14, 2.0e3)) / 0.02 rtol = 1.0e-4
        @test dk(600.0) == 0 && dk(900.0) == 0
    end

    @testset "conductivity law of the rock" begin
        rock = T_Conductivity_Whittington()
        s = Hydrothermal_Conductivity(krock = rock)
        @test k(s, 500.0, 0.0) ≈ 8 * compute_conductivity(rock, (; T = 500.0))
        @test k(s, 1000.0, 0.0) ≈ compute_conductivity(rock, (; T = 1000.0))
    end

    @testset "T and z are required" begin
        @test_throws UndefKeywordError compute_conductivity(law, (; T = 500.0))
        @test_throws UndefKeywordError compute_conductivity(law, (; z = 500.0))
    end

    @testset "units and precision" begin
        ref = k(law, 700.0, 3.0e3)
        # parameters in other units, or without
        for s in (Hydrothermal_Conductivity(T_low = 400C, T_high = 600C, Z_h = 8660m), Hydrothermal_Conductivity(T_low = 673.15, T_high = 873.15, Z_h = 8660))
            @test k(s, 700.0, 3.0e3) ≈ ref
        end
        @test ustrip(uconvert(Watt / m / K, k(law, 700.0K, 3.0e3m))) ≈ ref
        @test ustrip(uconvert(Watt / m / K, k(law, 700.0K, 3.0km))) ≈ ref
        for s in (law, Hydrothermal_Conductivity(krock = T_Conductivity_Whittington()))
            kn = k(nondimensionalize(s, CharDim), nondimensionalize(700.0K, CharDim), nondimensionalize(3.0km, CharDim))
            @test ustrip(dimensionalize(kn, Watt / m / K, CharDim)) ≈ k(s, 700.0, 3.0e3)
        end
        for T in (300.0f0, 700.0f0, 1000.0f0), z in (0.0f0, 3.0f3, 1.0f4), decay in (true, false)
            @test k(Hydrothermal_Conductivity(; decay), T, z) isa Float32
        end
    end

    @testset "phases" begin
        MatParam = (
            SetMaterialParams(Name = "Permeable", Phase = 1, Conductivity = law),
            SetMaterialParams(Name = "Rock", Phase = 2, Conductivity = ConstantConductivity()),
        )
        Phases, T, z = [1, 2, 1], [300.0, 300.0, 700.0], [0.0, 0.0, 3.0e3]
        K = zeros(3)
        compute_conductivity!(K, MatParam, Phases, (; T, z))
        @test K ≈ [24.0, 3.0, k(law, 700.0, 3.0e3)]
        args = (; T = 700.0, z = 3.0e3)
        allocated(MatParam, args) = @allocated compute_conductivity(MatParam, 1, args)      # in a function: Julia 1.10 boxes the result at top level
        allocated(MatParam, args)
        @test allocated(MatParam, args) == 0
    end

    @test param_info(law) isa MaterialParamsInfo
    @test !isempty(sprint(show, law))
end
