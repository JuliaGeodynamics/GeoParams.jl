using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: HerschelBulkley" begin
    sets = (
        HerschelBulkley(),
        HerschelBulkley(; n = 3.5, Q = 63772.0K),
        HerschelBulkley(; n = 2.0, η0 = 1.0e5Pa * s, τ0 = 100.0Pa, ηr = 50.0Pa * s, Q = 1000.0K, Tr = 300.0K),
        HerschelBulkley(; n = 1.0, η0 = 1.0e23Pa * s, τ0 = 5.0e7Pa, ηr = 1.0e21Pa * s, Q = 2.0e4K, Tr = 1400.0K),
        HerschelBulkley(; n = 0.5, η0 = 1.0e22Pa * s, τ0 = 1.0e7Pa, ηr = 1.0e19Pa * s, Q = -1.0e3K, Tr = 1000.0K),
    )
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    for (; set, eps, T, tau, eta) in read_golden("HerschelBulkley.csv")
        p = sets[Int(set)]
        @test compute_τII(p, eps; T) ≈ tau rtol = RTOL
        @test compute_viscosity_εII(p, eps, (; T)) ≈ eta rtol = RTOL
        @test ustrip(Pa, compute_τII(p, eps / s; T = T * K)) ≈ tau rtol = RTOL

        p_nd = nondimensionalize(p, CD)
        nd = (; T = nondimensionalize(T * K, CD))
        ε_nd = nondimensionalize(eps / s, CD)
        @test ustrip(Pa, dimensionalize(compute_τII(p_nd, ε_nd; nd...), Pa, CD)) ≈ tau rtol = RTOL

        # the inverse amplifies the rounding of the stress by d ln ε / d ln τ, which is large on the
        # plateau next to the yield stress
        iszero(eps) && (@test iszero(compute_εII(p, tau; T)); continue)
        amplification = tau / (eps * dτII_dεII(p, eps; T))
        amplification < 100 || continue
        @test compute_εII(p, tau; T) ≈ eps rtol = RTOL
        @test ustrip(s^-1, compute_εII(p, tau * Pa; T = T * K)) ≈ eps rtol = RTOL
        τ_nd = nondimensionalize(tau * Pa, CD)
        @test ustrip(s^-1, dimensionalize(compute_εII(p_nd, τ_nd; nd...), s^-1, CD)) ≈ eps rtol = RTOL
    end
end
