using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: DruckerPragerRegularised" begin
    CharDim = GEO_units(; viscosity = 1.0e19, length = 10km)
    σc = ustrip(Pa, dimensionalize(1.0, Pa, CharDim))
    ηc = ustrip(Pa * s, dimensionalize(1.0, Pa * s, CharDim))
    for row in read_golden("DruckerPragerRegularised.csv")
        (; C, Csoft, P, Pf, tauII, lam, EII) = row
        kw = (; ϕ = row.phi, Ψ = row.psi, C = C * Pa, η_vp = row.eta * Pa * s)
        # `LinearSoftening` returns its first argument from EII = 1 on, and the stored value at EII = 0
        softening_ϕ = LinearSoftening(row.phis, row.phi, 0.0, 1.0)
        softening_C = LinearSoftening(Csoft * Pa, C * Pa, 0.0, 1.0)
        laws = Any[DruckerPrager_regularised(; kw..., softening_ϕ, softening_C)]
        (EII == 0 || row.phis == row.phi) && push!(laws, DruckerPrager_regularised(; kw..., softening_C))
        (EII == 0 || Csoft == C) && push!(laws, DruckerPrager_regularised(; kw..., softening_ϕ))
        EII == 0 && push!(laws, DruckerPrager_regularised(; kw...))
        scale = C + abs(P) + abs(Pf) + tauII + row.eta * lam
        for law in laws, (q, σ, η) in ((law, 1.0, 1.0), (nondimensionalize(law, CharDim), σc, ηc))
            λ = lam * η / σ
            state = (; P = P / σ, Pf = Pf / σ, EII, perturbation_C = row.pert)
            @test close_to(compute_yieldfunction(q; τII = tauII / σ, λ, state...) * σ, row.F, scale)
            @test close_to(∂F∂P(q, P / σ; EII), row.dFdP, 1.0)
            @test ∂F∂τII(q, tauII / σ) == 1
            @test close_to(∂F∂λ(q, tauII / σ) * η, row.dFdlam, 1.0)
            @test close_to(∂Q∂P(q, P / σ), row.dQdP, 1.0)
            @test ∂Q∂τII(q, tauII / σ) == row.dQdtauII
            @test close_to(compute_εII(q, λ, tauII / σ, state) * σ / η, row.epsII, lam)
        end
    end
end
