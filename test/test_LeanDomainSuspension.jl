using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: NaN range of Suspension" begin
    slope_and_value = GeoParams.MaterialParameters.ConstitutiveRelationships.relative_viscosity_and_slope
    crystals = (
        nothing, Roscoe1952_Crystals(ϕ_max = 0.6), Roscoe1952_Crystals(ϕ_max = 1),
        Vona2011_Crystals(0.4, 0.06, 1 / s), Vona2011_Crystals(1, 0.06, 1 / s),
    )
    bubbles = (nothing, Roscoe1952_Crystals(ϕ_max = 0.5, n = 2), IshiiZuber1979_Bubbles(), Mader2013_Bubbles())
    # equal values, both NaN, or both infinite
    agree(x, y) = isequal(x, y) || isapprox(x, y; rtol = RTOL)
    compared, nans = 0, 0
    for row in read_golden("DomainSuspension.csv")
        law = Suspension(LinearViscous(; η = 1.0e5Pa * s); crystals = crystals[Int(row.crystals)], bubbles = bubbles[Int(row.bubbles)])
        ϕ_x, ϕ_gas = row.phi_x, row.phi_gas
        for (golden, value) in (
                (row.eta, first(slope_and_value(law, 1.0, ϕ_x, ϕ_gas, false))),
                (row.rate, compute_εII(law, 1.0e5; ϕ_x, ϕ_gas)),
                (row.drate, dεII_dτII(law, 1.0e5; ϕ_x, ϕ_gas)),
            )
            golden == -1 && continue   # not modeled
            compared += 1
            nans += isnan(golden)
            @test agree(value, golden)
        end
    end
    @test 0 < nans < compared
end
