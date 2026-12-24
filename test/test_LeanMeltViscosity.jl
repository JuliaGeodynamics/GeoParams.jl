using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: MeltViscosity" begin
    d = GiordanoMeltViscosity()
    sets = (
        (
            LinearMeltViscosity(),
            LinearMeltViscosity(; A = -8.159, B = 2.405e4K, T0 = -430.9606K),
            LinearMeltViscosity(; A = -3.0, B = 5000.0K, T0 = 600.0K, η0 = 250.0Pas),
            LinearMeltViscosity(; A = 2.0, B = -500.0K, T0 = 100.0K, η0 = 1.0e3Pas),
        ),
        (
            d,
            GiordanoMeltViscosity(; oxd_wt = (62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0), η0 = 1.0e15Pas),
            GiordanoMeltViscosity(; oxd_wt = (76.38, 0.06, 11.59, 1.03, 0.36, 3.25, 2.44, 4.66, 3.0)),
            GiordanoMeltViscosity(;
                oxd_wt = (40.0, 2.0, 10.0, 12.0, 15.0, 9.0, 3.0, 1.0, 0.0),
                MW = ntuple(i -> 50.0 + 5.0 * (i - 1), 9),
                bb = 1.1 .* unpack_units(d.bb), cc = 0.9 .* unpack_units(d.cc), AT = -12.0, η0 = 20.0Pas,
            ),
        ),
    )
    τ, ε̇ = 1.0e6, 1.0e-5
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    laws = ((compute_εII, τ, Pa, s^-1), (compute_τII, ε̇, s^-1, Pa), (dεII_dτII, τ, Pa, Pa^-1 * s^-1), (dτII_dεII, ε̇, s^-1, Pa * s))
    for (; law, set, mH2O, T, B, pole, eta, eps, tau, deps, dtau) in read_golden("MeltViscosity.csv")
        p = sets[Int(law)][Int(set)]
        stored = mH2O == -1
        water = stored ? (;) : (; mH2O)
        if law == 2 && stored
            @test NumValue(p.BT) ≈ B rtol = RTOL
            @test NumValue(p.CT) ≈ pole rtol = RTOL
        elseif law == 2
            BT, CT = GeoParams.MaterialParameters.ConstitutiveRelationships.calculate_BT_CT(
                (p.oxd_wt[1:8]..., 100mH2O), p.MW, NumValue.(p.bb), NumValue.(p.cc)
            )
            @test BT ≈ B rtol = RTOL
            @test CT ≈ pole rtol = RTOL
        end
        same(x, y) = isnan(y) ? isnan(x) : isapprox(x, y; rtol = RTOL)
        @test isnan(eta) == (T <= pole)
        @test same(dτII_dεII(p, ε̇; T, water...) / 2, eta)
        p_nd = nondimensionalize(p, CD)
        T_nd = nondimensionalize(T * K, CD)
        for ((f, x, u, v), y) in zip(laws, (eps, tau, deps, dtau))
            @test same(f(p, x; T, water...), y)
            @test same(ustrip(v, f(p, x * u; T = T * K, water...)), y)
            T == pole && continue   # rounding decides on which side of the pole the scaled temperature lies
            y_nd = f(p_nd, nondimensionalize(x * u, CD); T = T_nd, water...)
            @test same(ustrip(v, dimensionalize(y_nd, v, CD)), y)
        end
    end
end
