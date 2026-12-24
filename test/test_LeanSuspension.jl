using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: Suspension" begin
    slope_and_value = GeoParams.MaterialParameters.ConstitutiveRelationships.relative_viscosity_and_slope
    relative_fluidity = GeoParams.MaterialParameters.ConstitutiveRelationships.relative_fluidity
    laws = (
        nothing,
        Roscoe1952_Crystals(),
        Roscoe1952_Crystals(; ϕ_max = 0.58, n = 2.32),
        Mueller2010_Crystals(; aspect_ratio = 1),
        IshiiZuber1979_Bubbles(),
        Mader2013_Bubbles(),
        Mader2013_Bubbles(; r = 2.0e-3m, Γ = 0.05J / m^2),
        Mueller2010_Crystals(; aspect_ratio = 9.17),
        Vona2011_Crystals(),
        Vona2011_Crystals(Mueller2010_Crystals(; aspect_ratio = 1).ϕ_max, 0.3, 0.1 / s),
    )
    # equal values, both NaN, or both the same infinity
    agree(x, y) = isequal(x, y) || isapprox(x, y; rtol = RTOL)

    @testset "relative viscosities" begin
        for (; law, phi, x, eta, slope, fluidity) in read_golden("RelativeViscosity.csv")
            f = laws[Int(law)]
            ηr, sl = slope_and_value(f, phi, x)
            @test agree(ηr, eta)
            @test agree(relative_fluidity(f, phi), fluidity)
            # the slope is zero by construction where η_r is constant, also outside the range of ϕ
            f isa GeoParams.MaterialParameters.ConstitutiveRelationships.AbstractRateDependentViscosity ||
                (@test iszero(slope); @test agree(compute_relative_viscosity(f, phi), eta); continue)
            @test agree(sl, slope)
            @test agree(compute_relative_viscosity(f, phi, x), eta)
        end
    end

    @testset "bubble fraction" begin
        for (; phi_x, phi_gas, phi_b) in read_golden("BubbleFraction.csv")
            @test agree(GeoParams.MaterialParameters.ConstitutiveRelationships.bubble_fraction(phi_x, phi_gas), phi_b)
        end
    end

    @testset "suspensions" begin
        dislocation = DislocationCreep(;
            n = 3.5NoUnits, r = 0.0NoUnits, A = 1.0e-16Pa^(-7 // 2) / s, E = 3.0e5J / mol, V = 1.0e-5m^3 / mol,
            Apparatus = AxialCompression,
        )
        melts = (LinearViscous(; η = 1.0e5Pa * s), dislocation)
        CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
        τ_char = ustrip(Pa, dimensionalize(1.0, Pa, CD))
        ε_char = ustrip(s^-1, dimensionalize(1.0, s^-1, CD))
        for row in read_golden("Suspension.csv")
            (; eps, tau, dtau, rate, drate) = row
            ϕ = (; ϕ_x = row.phi_x, ϕ_gas = row.phi_gas)
            law = Suspension(melts[Int(row.melt)]; crystals = laws[Int(row.crystals)], bubbles = laws[Int(row.bubbles)])
            args = (; T = 1400.0, P = 1.0e8, f = 1.0, ϕ...)
            @test compute_τII(law, eps; args...) ≈ tau rtol = RTOL
            @test dτII_dεII(law, eps; args...) ≈ dtau rtol = RTOL
            if rate != -1
                @test compute_εII(law, tau; args...) ≈ rate rtol = RTOL
                @test dεII_dτII(law, tau; args...) ≈ drate rtol = RTOL
            else
                # the root of the iteration, where the stress increases with strain rate
                @test compute_εII(law, tau; args...) ≈ eps rtol = 1.0e-10
                @test dεII_dτII(law, tau; args...) ≈ drate rtol = 1.0e-10
            end

            law_nd = nondimensionalize(law, CD)
            args_nd = (; T = nondimensionalize(1400.0K, CD), P = nondimensionalize(1.0e8Pa, CD), f = 1.0, ϕ...)
            @test compute_τII(law_nd, eps / ε_char; args_nd...) * τ_char ≈ tau rtol = RTOL
            @test dτII_dεII(law_nd, eps / ε_char; args_nd...) * τ_char / ε_char ≈ dtau rtol = RTOL
        end
    end
end
