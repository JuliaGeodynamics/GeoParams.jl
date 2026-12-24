using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: DruckerPragerCapYield" begin
    CharDim = GEO_units(; viscosity = 1.0e19, length = 10km)
    σc = ustrip(Pa, dimensionalize(1.0, Pa, CharDim))
    for row in read_golden("DruckerPragerCapYield.csv")
        (; C, pT, Csoft, P, Pf, tauII, lam, EII) = row
        # `LinearSoftening` returns its first argument from EII = 1 on, and the stored value at EII = 0
        p = DruckerPragerCap(;
            ϕ = row.phi, Ψ = row.psi, C = C * Pa, pT = pT * Pa,
            softening_ϕ = LinearSoftening(row.phis, row.phi, 0.0, 1.0),
            softening_Ψ = LinearSoftening(row.psis, row.psi, 0.0, 1.0),
            softening_C = LinearSoftening(Csoft * Pa, C * Pa, 0.0, 1.0),
        )
        laws = Any[p]
        EII == 0 && push!(laws, DruckerPragerCap(; ϕ = row.phi, Ψ = row.psi, C = C * Pa, pT = pT * Pa))
        τ3 = (row.t1, row.t2, row.t3, row.t4, row.t5, row.t6)
        scale = C + abs(pT) + abs(P) + abs(Pf) + tauII
        for law in laws, (q, σ) in ((law, 1.0), (nondimensionalize(law, CharDim), σc))
            state = (; Pf = Pf / σ, EII, perturbation_C = row.pert)
            kwP, kwτ = (; P = P / σ, state...), (; τII = tauII / σ, state...)
            @test close_to(compute_yieldfunction(q; P = P / σ, kwτ...) * σ, row.F, scale)
            @test close_to(compute_flowpotential(q; P = P / σ, kwτ...) * σ, row.Q, scale)
            @test close_to(∂F∂P(q, P / σ; kwτ...), row.dFdP, 1.0)
            @test close_to(∂Q∂P(q, P / σ; kwτ...), row.dQdP, 1.0)
            @test close_to(∂F∂τII(q, tauII / σ; kwP...), row.dFdtauII, 1.0)
            @test close_to(∂Q∂τII(q, tauII / σ; kwP...), row.dQdtauII, 1.0)
            @test all(close_to.(∂Q∂τ(q, τ3 ./ σ; kwP...), (row.Q1, row.Q2, row.Q3, row.Q4, row.Q5, row.Q6), 1.0))
            @test all(close_to.(∂Q∂τ(q, (row.t1, row.t2, row.t6) ./ σ; kwP...), (row.R1, row.R2, row.R3), 1.0))
            @test close_to(compute_εII(q, lam, tauII / σ, kwP), row.epsII, lam)
        end
    end
end
