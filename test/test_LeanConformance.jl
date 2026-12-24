using Test
using GeoParams

include("lean_golden/common.jl")

@testset "Lean conformance: DislocationCreep" begin
    for row in read_golden("DislocationCreep.csv")
        (; n, r, A, E, V, R, T, P, f) = row
        a = DislocationCreep(; n, r, A, E, V, R, Apparatus = Int(row.apparatus))
        @test a.FT ≈ row.FT rtol = 1.0e-15
        @test a.FE ≈ row.FE rtol = 1.0e-15
        @test compute_εII(a, row.tau; T, P, f) ≈ row.eps_of_tau rtol = RTOL
        @test compute_τII(a, row.eps; T, P, f) ≈ row.tau_of_eps rtol = RTOL
        @test dεII_dτII(a, row.tau; T, P, f) ≈ row.deps_dtau rtol = RTOL
        @test dτII_dεII(a, row.eps; T, P, f) ≈ row.dtau_deps rtol = RTOL
    end
end

@testset "Lean conformance: DiffusionCreep" begin
    for row in read_golden("DiffusionCreep.csv")
        (; n, r, p, A, E, V, R, d, T, P, f) = row
        a = DiffusionCreep(; n, r, p, A, E, V, R, d, Apparatus = Int(row.apparatus))
        @test a.FT ≈ row.FT rtol = 1.0e-15
        @test a.FE ≈ row.FE rtol = 1.0e-15
        @test compute_εII(a, row.tau; T, P, f, d) ≈ row.eps_of_tau rtol = RTOL
        @test compute_τII(a, row.eps; T, P, f, d) ≈ row.tau_of_eps rtol = RTOL
        @test dεII_dτII(a, row.tau; T, P, f, d) ≈ row.deps_dtau rtol = RTOL
        @test dτII_dεII(a, row.eps; T, P, f, d) ≈ row.dtau_deps rtol = RTOL
    end
end

@testset "Lean conformance: TensorAlgebra 2D" begin
    for row in read_golden("TensorAlgebra2D.csv")
        (; xx, yy, xy) = row
        xyN = (row.xy1, row.xy2, row.xy3, row.xy4)
        xxN = (row.xx1, row.xx2, row.xx3, row.xx4)
        yyN = (row.yy1, row.yy2, row.yy3, row.yy4)
        scale = maximum(abs, (xx, yy, xy, xyN..., xxN..., yyN...))
        @test close_to(second_invariant(xx, yy, xy), row.inv, scale)
        @test close_to(second_invariant((xx, yy, xy)), row.inv_voigt, scale)
        @test close_to(second_invariant_staggered((xx, yy), xyN), row.inv_stag, scale)
        @test close_to(second_invariant_staggered(xxN, yyN, xy), row.inv_stag_diag, scale)
        rot = GeoParams.rotate_elastic_stress2D(row.omega, (xx, yy, xy), row.dt)
        @test all(close_to.(rot, (row.rot_xx, row.rot_yy, row.rot_xy), scale))
    end
end

@testset "Lean conformance: TensorAlgebra 3D" begin
    for row in read_golden("TensorAlgebra3D.csv")
        (; xx, yy, zz, yz, xz, xy) = row
        τ = (xx, yy, zz, yz, xz, xy)
        neighbors(x) = (x, 0.9 * x + 1.0, 1.1 * x - 2.0, -0.5 * x)
        scale = 2 * maximum(abs, τ) + 2
        @test close_to(second_invariant(τ...), row.inv, scale)
        @test close_to(second_invariant(τ), row.inv_voigt, scale)
        @test close_to(
            second_invariant_staggered((xx, yy, zz), neighbors(yz), neighbors(xz), neighbors(xy)),
            row.inv_stag, scale,
        )
        @test close_to(
            second_invariant_staggered(neighbors(xx), neighbors(yy), neighbors(zz), (yz, xz, xy)),
            row.inv_stag_diag, scale,
        )
        ω = (row.omega1, row.omega2, row.omega3)
        rot = GeoParams.rotate_elastic_stress3D(ω, τ, row.dt)
        expected = (row.rot_xx, row.rot_yy, row.rot_zz, row.rot_yz, row.rot_xz, row.rot_xy)
        @test all(close_to.(Tuple(rot), expected, scale))
    end
end

const CR = GeoParams.MaterialParameters.ConstitutiveRelationships

@testset "Lean conformance: DruckerPrager 2D" begin
    for row in read_golden("DruckerPrager2D.csv")
        (; P, Pf, tauII, xx, yy, xy) = row
        p = DruckerPrager(; ϕ = row.phi, Ψ = row.psi, C = row.C)
        @test p.sinϕ.val ≈ row.sinphi rtol = 1.0e-14
        @test p.cosϕ.val ≈ row.cosphi rtol = 1.0e-14
        @test p.sinΨ.val ≈ row.sinpsi atol = 1.0e-15
        @test second_invariant((xx, yy, xy)) ≈ tauII rtol = RTOL
        F = compute_yieldfunction(p; P, τII = tauII, Pf, perturbation_C = row.pert)
        @test close_to(F, row.F, abs(tauII) + abs(row.C) + abs(P) + abs(Pf))
        @test all(close_to.(∂Q∂τ(p, (xx, yy, xy)), (row.dq_xx, row.dq_yy, row.dq_xy), 1.0))
        @test CR.plastic_strain(p, (xx, yy, xy), 1.0) ≈ row.ps rtol = RTOL
        λ = CR.lambda(
            row.F, p, row.eta_ve, row.eta_vp;
            K = row.K, dt = row.dt, h = row.h, τij = (xx, yy, xy),
        )
        @test λ ≈ row.lambda rtol = RTOL
    end
end

@testset "Lean conformance: DruckerPrager 3D" begin
    p = DruckerPrager()
    for row in read_golden("DruckerPrager3D.csv")
        τ = (row.xx, row.yy, row.zz, row.yz, row.xz, row.xy)
        expected = (row.dq_xx, row.dq_yy, row.dq_zz, row.dq_yz, row.dq_xz, row.dq_xy)
        @test all(close_to.(∂Q∂τ(p, τ), expected, 1.0))
        @test CR.plastic_strain(p, τ, 1.0) ≈ row.ps rtol = RTOL
    end
end

@testset "Lean conformance: melt fraction" begin
    # Law `model` with its parameter set `set`; set 1 holds the defaults.
    models = (
        (
            MeltingParam_Caricchi(), MeltingParam_Caricchi(; a = 900.0K, b = 40.0K, c = 273.0K),
            MeltingParam_Caricchi(; b = -23.0K),
        ),
        (
            MeltingParam_Smooth3rdOrder(),
            MeltingParam_Smooth3rdOrder(; a = 3043.0, b = -10552.0, c = 12204.9, d = -4709.0),
            MeltingParam_Smooth3rdOrder(; T0 = 300.0K, Tchar = 1100.0K),
        ),
        (MeltingParam_Quadratic(), MeltingParam_Quadratic(; T_s = 1000.0K, T_l = 1500.0K)),
        (
            MeltingParam_4thOrder(),
            MeltingParam_4thOrder(;
                b = 1.0e-12 / K^4, c = -2.0e-9 / K^3, d = 1.0e-6 / K^2, e = 2.0e-3 / K, f = -2.0NoUnits,
                T_s = 900.0K, T_l = 1400.0K,
            ),
        ),
        (
            MeltingParam_5thOrder(),
            MeltingParam_5thOrder(;
                a = 1.0e-16 / K^5, b = 1.0e-12 / K^4, c = -2.0e-9 / K^3, d = 1.0e-6 / K^2, e = 2.0e-3 / K,
                f = -2.0NoUnits, T_s = 900.0K, T_l = 1400.0K,
            ),
        ),
        (
            MeltingParam_Assimilation(), MeltingParam_Assimilation(; T_s = 900.0K, T_l = 1300.0K, a = 0.1),
            MeltingParam_Assimilation(; a = 1.0e15), MeltingParam_Assimilation(; a = 1.0e-12),
        ),
    )
    unbounded(p) = typeof(p)((f == :apply_bounds ? false : getfield(p, f) for f in fieldnames(typeof(p)))...)
    # The polynomial fits sum terms far larger than ϕ ≤ 1; rounding scales with Σ|cₖ|Tᵏ.
    coeffs(p::MeltingParam_4thOrder) = (p.f, p.e, p.d, p.c, p.b)
    coeffs(p::MeltingParam_5thOrder) = (p.f, p.e, p.d, p.c, p.b, p.a)
    scale(p, T) = 1.0
    dscale(p, T) = 1.0e-2
    scale(p::Union{MeltingParam_4thOrder, MeltingParam_5thOrder}, T) =
        evalpoly(T, map(c -> abs(c.val), coeffs(p)))
    dscale(p::Union{MeltingParam_4thOrder, MeltingParam_5thOrder}, T) =
        evalpoly(T, map(((k, c),) -> k * abs(c.val), Tuple(enumerate(coeffs(p)))[2:end]))
    for row in read_golden("MeltFraction.csv")
        p = models[Int(row.model)][Int(row.set)]
        row.bounds == 1 || (p = unbounded(p))
        @test p.apply_bounds == (row.bounds == 1)
        args = (; T = row.T)
        @test close_to(compute_meltfraction(p, args), row.phi, scale(p, row.T))
        @test close_to(compute_dϕdT(p, args), row.dphidT, dscale(p, row.T))
    end
end

@testset "Lean conformance: ConstantElasticity" begin
    for row in read_golden("Elasticity.csv")
        x, y = row.in1, row.in2
        a = if row.branch == 1
            SetConstantElasticity(; G = x, ν = y)
        elseif row.branch == 2
            SetConstantElasticity(; Kb = x, ν = y)
        elseif row.branch == 3
            SetConstantElasticity(; E = x, ν = y)
        elseif row.branch == 4
            SetConstantElasticity(; Kb = x, G = y)
        elseif row.branch == 5
            SetConstantElasticity(; G = x, E = y)
        else
            SetConstantElasticity(; Kb = x, E = y)
        end
        @test a.G.val ≈ row.G rtol = RTOL
        @test a.ν.val ≈ row.nu rtol = RTOL
        @test a.Kb.val ≈ row.Kb rtol = RTOL
        @test a.E.val ≈ row.E rtol = RTOL
        (; tau_old, dt, P_old) = row
        @test compute_εII(a, row.tau; τII_old = tau_old, dt) ≈ row.eps_of_tau rtol = RTOL
        @test compute_τII(a, row.eps; τII_old = tau_old, dt) ≈ row.tau_of_eps rtol = RTOL
        @test dεII_dτII(a, row.tau; τII_old = tau_old, dt) ≈ row.deps_dtau rtol = RTOL
        @test dτII_dεII(a, row.eps; τII_old = tau_old, dt) ≈ row.dtau_deps rtol = RTOL
        @test compute_εvol(a, row.P; P_old, dt) ≈ row.epsvol rtol = RTOL
        @test compute_p(a, row.eps; P_old, dt) ≈ row.p_of_epsvol rtol = RTOL
        @test dεvol_dp(a, row.P; P_old, dt) ≈ row.depsvol_dp rtol = RTOL
        @test dp_dεvol(a, row.eps; P_old, dt) ≈ row.dp_depsvol rtol = RTOL
    end
end

@testset "Lean conformance: CompositeRheology (series)" begin
    for row in read_golden("CompositeRheology.csv")
        (; R, d, T, P) = row
        c = CompositeRheology(
            DislocationCreep(; n = row.n, A = row.A, E = row.E, V = row.V, R, Apparatus = 1),
            DiffusionCreep(; n = row.nd, p = row.pd, A = row.Ad, E = row.Ed, V = row.Vd, R, Apparatus = 1),
            LinearViscous(; η = row.eta),
        )
        args = (; T, P, d, f = 1.0)
        @test compute_εII(c, row.tau, args) ≈ row.eps_of_tau rtol = RTOL
        # `seriesεII_root_unique`: the stress is the only root, so the Newton solve must find it.
        @test compute_τII(c, row.eps_of_tau, args; tol = 1.0e-12) ≈ row.tau rtol = 1.0e-10
    end
end

# `A` carries Pa^-(n+r) (fugacity is a stress); `default_A` rows use the constructor default.
@testset "Lean conformance: nondimensionalization" begin
    CharDim = GEO_units()
    units(row) = (; E = row.E * J / mol, V = row.V * m^3 / mol, R = row.R * J / mol / K)
    function check(law, row, eps_nd; kwargs...)
        nd = nondimensionalize(law, CharDim)
        @test nd.A.val ≈ row.A_nd rtol = RTOL
        @test nd.E.val ≈ row.E_nd rtol = RTOL
        @test nd.V.val ≈ row.V_nd rtol = RTOL
        @test nd.R.val ≈ row.R_nd rtol = RTOL
        @test compute_εII(nd, row.tau_nd; T = row.T_nd, P = row.P_nd, f = row.f_nd, kwargs...) ≈
            eps_nd rtol = RTOL
        # `dislocation_scaling` / `diffusion_scaling`: ε_nd = ε t_c
        @test eps_nd ≈ row.eps * ustrip(upreferred(CharDim.s)) rtol = RTOL
    end
    for row in read_golden("DislocationScaling.csv")
        (; n, r) = row
        A = row.default_A == 1 ? (;) : (; A = row.A * Pa^(-n - r) / s)
        law = DislocationCreep(; n, r, A..., units(row)..., Apparatus = 1)
        @test law.A.val == row.A
        check(law, row, row.eps_nd)
    end
    for row in read_golden("DiffusionScaling.csv")
        (; n, r, p) = row
        A = row.default_A == 1 ? (;) : (; A = row.A * Pa^(-n - r) * m^(-p) / s)
        law = DiffusionCreep(; n, r, p, A..., units(row)..., d = row.d * m, Apparatus = 1)
        @test law.A.val == row.A
        check(law, row, row.eps_nd; d = row.d_nd)
    end
end

@testset "Lean conformance: GrainBoundarySliding" begin
    for row in read_golden("GrainBoundarySliding.csv")
        (; n, p, A, E, V, R, d, T, P) = row
        a = GrainBoundarySliding(; n, p, A, E, V, R, d, Apparatus = Int(row.apparatus))
        @test compute_εII(a, row.tau; T, P, d) ≈ row.eps_of_tau rtol = RTOL
        @test compute_τII(a, row.eps; T, P, d) ≈ row.tau_of_eps rtol = RTOL
        @test dεII_dτII(a, row.tau; T, P, d) ≈ row.deps_dtau rtol = RTOL
        @test dτII_dεII(a, row.eps; T, P, d) ≈ row.dtau_deps rtol = RTOL
    end
end

@testset "Lean conformance: Peierls" begin
    for row in read_golden("Peierls.csv")
        (; n, q, o, TauP, A, E, R, T) = row
        Apparatus = Int(row.apparatus)
        if row.law == 1
            a = PeierlsCreep(; n, q, o, TauP, A, E, R, Apparatus)
            @test compute_εII(a, row.tau; T) ≈ row.eps_of_tau rtol = RTOL
            @test close_to(compute_τII(a, row.eps; T), row.tau_of_eps, TauP)
        else
            a = NonLinearPeierlsCreep(; n, q, o, TauP, A, E, R, Apparatus)
            @test compute_εII(a, row.tau; T) ≈ row.eps_of_tau rtol = RTOL
        end
    end
end

@testset "Lean conformance: VolumeBoundaryDiffusionCreep" begin
    for row in read_golden("VolumeBoundaryDiffusion.csv")
        (; D0v, Qv, D0b, Qb, Vm, R, d, T) = row
        a = VolumeBoundaryDiffusionCreep(; D0v, Qv, D0b, Qb, δ = row.delta, Vm, R, d, Apparatus = Int(row.apparatus))
        @test compute_εII(a, row.tau; T, d) ≈ row.eps_of_tau rtol = RTOL
        @test compute_τII(a, row.eps; T, d) ≈ row.tau_of_eps rtol = RTOL
        @test dεII_dτII(a, row.tau; T, d) ≈ row.deps_dtau rtol = RTOL
        @test dτII_dεII(a, row.eps; T, d) ≈ row.dtau_deps rtol = RTOL
    end
end

@testset "Lean conformance: softening" begin
    for row in read_golden("Softening.csv")
        s = row.law == 1 ? LinearSoftening(row.p1, row.p2, row.p3, row.p4) : DecaySoftening(row.p1, row.p2)
        @test close_to(s(row.x, row.maxv), row.value, row.maxv)
    end
end
