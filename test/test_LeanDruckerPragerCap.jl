using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: DruckerPragerCap" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    CharDim = GEO_units(; viscosity = 1.0e19, length = 10km)
    σc = ustrip(Pa, dimensionalize(1.0, Pa, CharDim))
    lengths = (:c, :py, :Ry, :pd, :τd, :pq, :Rf, :pdf, :sdf)
    ratios = (:k, :kq, :a, :b, :normvRf)

    # Cap of the law `p` at the accumulated strain `EII`, with its softened strengths
    function softened_cap(p, EII, pert)
        C, pT = CR._soften_cap_cohesion(p, EII, pert, p.C.val, p.pT.val)
        return C, pT, CR.compute_tensile_cap(p.sinϕ.val, p.cosϕ.val, p.sinΨ.val, C, pT)
    end

    for row in read_golden("DruckerPragerCap.csv")
        (; C, pT, Csoft, pert) = row
        expected = (;
            row.k, row.kq, row.c, row.a, row.b, row.py, row.Ry, row.pd, τd = row.taud,
            row.pq, row.Rf, row.pdf, row.sdf, row.normvRf,
        )
        angles = (; ϕ = row.phi, Ψ = row.psi)
        # `LinearSoftening` returns its minimum `Csoft` from EII = 1 on
        laws = Any[DruckerPragerCap(; angles..., C = C * Pa, pT = pT * Pa, softening_C = LinearSoftening(Csoft * Pa, C * Pa, 0.0, 1.0))]
        Csoft == C && push!(laws, DruckerPragerCap(; angles..., C = C * Pa, pT = pT * Pa))
        scale = C + abs(pT)
        for p in laws
            @test p.sinϕ.val ≈ row.sinphi atol = 1.0e-15
            @test p.cosϕ.val ≈ row.cosphi rtol = 1.0e-14
            @test p.sinΨ.val ≈ row.sinpsi atol = 1.0e-15
            for (law, σ) in ((p, 1.0), (nondimensionalize(p, CharDim), σc))
                Ceff, pTeff, cap = softened_cap(law, 1.0, pert)
                @test close_to(Ceff * σ, row.Ceff, scale)
                @test close_to(pTeff * σ, row.pTeff, scale)
                @test keys(cap) == keys(expected)
                for name in lengths
                    @test close_to(cap[name] * σ, expected[name], scale)
                end
                for name in ratios
                    @test close_to(cap[name], expected[name], 1.0)
                end
                # the public yield function vanishes at the delimiter point of its two branches
                F = compute_yieldfunction(law; P = row.pd / σ, τII = row.taud / σ, EII = 1.0, perturbation_C = pert)
                @test close_to(F * σ, 0.0, scale)
            end
        end
    end
end
