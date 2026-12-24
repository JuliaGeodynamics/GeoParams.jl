using GeoParams, Test, ForwardDiff

@testset "Softening" begin

    # Test NoSoftening
    soft = NoSoftening()
    x = rand()
    @test x === soft(rand(), x)

    # Test LinearSoftening
    min_v, max_v = rand() * 15, (rand() + 1) * 15
    lo, hi = 0.0, 1.0

    @test LinearSoftening(min_v, max_v, lo, hi) === LinearSoftening((min_v, max_v), (lo, hi))

    soft_ϕ = LinearSoftening(min_v, max_v, lo, hi)

    @test soft_ϕ(1, max_v) == min_v
    @test soft_ϕ(0, max_v) == max_v
    @test soft_ϕ(0.5, max_v) ≈ 0.5 * (min_v + max_v)

    min_v, max_v = 20.0e0, 20.0e0
    soft_ϕ = LinearSoftening(min_v, max_v, lo, hi)

    @test soft_ϕ(1, max_v) == 20.0e0
    @test soft_ϕ(0, max_v) == 20.0e0
    @test soft_ϕ(0.5, max_v) == 20.0e0

    # test Drucker-Prager with softening
    min_v, max_v = 15.0e0, 30.0e0
    lo, hi = 0.0, 1.0
    soft_ϕ = LinearSoftening(min_v, max_v, lo, hi)
    softening_C = LinearSoftening((0.0e0, 10.0e6), (lo, hi))

    τII = 20.0e6
    P = 1.0e6
    args = (P = P, τII = τII)

    p = DruckerPrager()
    @test isbits(p)
    @test compute_yieldfunction(p, args) ≈ 1.0839745962155614e7
    args = (P = P, τII = τII, EII = 1.0e0)

    p1 = DruckerPrager(; softening_ϕ = soft_ϕ)
    p2 = DruckerPrager(; softening_C = LinearSoftening((0.0e0, 10.0e6), (lo, hi)))
    p3 = DruckerPrager(; softening_ϕ = soft_ϕ, softening_C = softening_C)
    p4 = DruckerPrager(; softening_ϕ = DecaySoftening())
    p5 = DruckerPrager(; softening_C = softening_C, softening_ϕ = DecaySoftening())

    @test compute_yieldfunction(p1, args) ≈ 1.0081922692006797e7
    @test compute_yieldfunction(p2, args) ≈ 1.95e7
    @test compute_yieldfunction(p3, args) ≈ 1.974118095489748e7
    @test compute_yieldfunction(p4, args) ≈ 9.977203951679487e6
    @test compute_yieldfunction(p5, args) ≈ 1.997376090963723e7

    # test regularized Drucker-Prager with softening
    p = DruckerPrager_regularised()
    @test isbits(p)
    @test compute_yieldfunction(p, args) ≈ 1.0839745962155614e7

    args = (P = P, τII = τII, EII = 1.0e0)

    p1 = DruckerPrager_regularised(; softening_ϕ = soft_ϕ)
    p2 = DruckerPrager_regularised(; softening_C = LinearSoftening((0.0e0, 10.0e6), (lo, hi)))
    p3 = DruckerPrager_regularised(; softening_ϕ = soft_ϕ, softening_C = LinearSoftening((0.0e0, 10.0e6), (lo, hi)))

    @test compute_yieldfunction(p1, args) ≈ 1.0081922692006797e7
    @test compute_yieldfunction(p2, args) ≈ 1.95e7
    @test compute_yieldfunction(p3, args) ≈ 1.974118095489748e7

    # non linear softening
    p4 = DruckerPrager_regularised(; softening_C = NonLinearSoftening())
    p5 = DruckerPrager_regularised(; softening_C = NonLinearSoftening(ξ₀ = 30, Δ = 10))

    @test compute_yieldfunction(p4, args) ≈ 1.95e7
    @test compute_yieldfunction(p5, (P = P, τII = τII, EII = 0.0e0)) ≈ 1.9499974039493073e7
    @test compute_yieldfunction(p5, (P = P, τII = τII, EII = 10.0e0)) ≈ 1.9499982679491926e7

    # test DPCap with dilation-angle softening
    softening_Ψ = LinearSoftening(0.0e0, 20.0e0, lo, hi)
    p_cap = DruckerPragerCap(; Ψ = 20.0, softening_Ψ = softening_Ψ)

    F_no_soft = compute_yieldfunction(p_cap, (P = P, τII = τII, EII = 0.0))
    F_soft = compute_yieldfunction(p_cap, (P = P, τII = τII, EII = 1.0))
    Q_no_soft = compute_flowpotential(p_cap, (P = P, τII = τII, EII = 0.0))
    Q_soft = compute_flowpotential(p_cap, (P = P, τII = τII, EII = 1.0))

    @test F_no_soft ≈ F_soft
    @test !isapprox(Q_no_soft, Q_soft)

    ### Test nondimensionalization
    CharDim = GEO_units(; length = 100km, viscosity = 1.0e21Pa * s)

    Coh = 1.0e6Pa
    ls = LinearSoftening(Coh / 2, Coh, 0.0NoUnits, 0.5NoUnits)

    ls_nd = nondimensionalize(ls, CharDim)
    @test ls_nd.min_value.val == 0.05
    @test ls_nd.max_value.val == 0.1
    @test ls_nd.hi.val == 0.5
    @test ls_nd.lo.val == 0

    nls = NonLinearSoftening(ξ₀ = 30MPa, Δ = 10MPa)
    nls_nd = nondimensionalize(nls, CharDim)

    @test nls_nd.ξ₀.val == 3
    @test nls_nd.Δ.val == 1

    ds = DecaySoftening(εref = 1.0e-15 / s)
    ds_nd = nondimensionalize(ds, CharDim)

    @test ds_nd.εref.val == 0.1

    # the stored slope must carry units and be rescaled along with min/max values
    @test isdimensional(ls.slope)
    @test ls_nd.slope.val ≈ 0.1

    # evaluation must be consistent across unit systems (regression for unscaled slope)
    char_stress = 1.0e7 # 10 MPa
    @test ls_nd(0.25, ls_nd.max_value.val) ≈ ls(0.25, ustrip(Coh)) / char_stress

    # evaluation for softening ranges other than (lo, hi) = (0, 1)
    @test ls(0.0, 1.0e6) ≈ 1.0e6
    @test ls(0.25, 1.0e6) ≈ 0.75e6
    @test ls(0.5, 1.0e6) ≈ 0.5e6

    # softening nested in a plastic element must survive nondimensionalization
    p_lin = DruckerPrager_regularised(; softening_C = LinearSoftening(5.0e6Pa, 1.0e7Pa, 0.0, 1.0), C = 1.0e7Pa, ϕ = 30.0, η_vp = 1.0e20Pa * s)
    p_lin_nd = nondimensionalize(p_lin, CharDim)
    for EII in (0.0, 0.5, 1.0)
        F_dim = compute_yieldfunction(p_lin; P = 2.0e8, τII = 1.2e8, EII = EII)
        F_nd = compute_yieldfunction(p_lin_nd; P = 2.0e8 / char_stress, τII = 1.2e8 / char_stress, EII = EII)
        @test F_dim / char_stress ≈ F_nd
    end

    p_cap = DruckerPragerCap(; softening_C = NonLinearSoftening(; ξ₀ = 1.5e7Pa, Δ = 7.5e6Pa), C = 1.5e7Pa, ϕ = 30.0, η_vp = 1.0e19Pa * s, pT = -1.5e6Pa, Ψ = 15.0)
    p_cap_nd = nondimensionalize(p_cap, CharDim)
    @test p_cap_nd.softening_C.ξ₀.val ≈ 1.5
    @test p_cap_nd.softening_C.Δ.val ≈ 0.75
    for EII in (0.0, 0.5, 2.0)
        F_dim = compute_yieldfunction(p_cap; P = 1.5e8, τII = 9.0e7, EII = EII)
        F_nd = compute_yieldfunction(p_cap_nd; P = 1.5e8 / char_stress, τII = 9.0e7 / char_stress, EII = EII)
        @test F_dim / char_stress ≈ F_nd
    end

    # MPa-declared parameters must nondimensionalize identically to Pa-declared ones
    p_MPa = DruckerPragerCap(; softening_C = NonLinearSoftening(; ξ₀ = 15.0MPa, Δ = 7.5MPa), C = 15.0MPa, ϕ = 30.0, η_vp = 1.0e19Pa * s, pT = -1.5MPa, Ψ = 15.0)
    p_MPa_nd = nondimensionalize(p_MPa, CharDim)
    @test p_MPa_nd.C.val ≈ p_cap_nd.C.val
    @test p_MPa_nd.pT.val ≈ p_cap_nd.pT.val
    @test p_MPa_nd.softening_C.ξ₀.val ≈ p_cap_nd.softening_C.ξ₀.val
    @test p_MPa_nd.softening_C.Δ.val ≈ p_cap_nd.softening_C.Δ.val
    for EII in (0.0, 0.5, 2.0)
        F_Pa = compute_yieldfunction(p_cap_nd; P = 15.0, τII = 9.0, EII = EII)
        F_MPa = compute_yieldfunction(p_MPa_nd; P = 15.0, τII = 9.0, EII = EII)
        @test F_Pa ≈ F_MPa
    end

    # partial positional construction must not stack-overflow
    nls2 = NonLinearSoftening(30.0, 10.0)
    @test nls2.ξ₀.val == 30.0
    @test nls2.Δ.val == 10.0

end

@testset "Softening parameter checks" begin
    @test_throws ArgumentError LinearSoftening(1.0, 2.0, 1.0, 0.0)
    @test_throws "requires lo ≤ hi = 0.0; got lo = 1.0" LinearSoftening(1.0, 2.0, 1.0, 0.0)
    @test_throws "requires a finite hi; got hi = Inf" LinearSoftening(1.0, 2.0, 0.0, Inf)
    @test_throws "requires a finite min_value; got min_value = NaN" LinearSoftening(NaN, 2.0, 0.0, 1.0)
    @test_throws "requires a finite max_value; got max_value = Inf" LinearSoftening(1.0, Inf, 0.0, 1.0)
    @test_throws ArgumentError DecaySoftening(; εref = 0.0)
    @test_throws "requires a finite εref > 0; got εref = -1.0" DecaySoftening(; εref = -1.0)
    @test_throws "requires a finite n; got n = NaN" DecaySoftening(; n = NaN)

    # lo == hi is a step
    step = LinearSoftening(1.0, 2.0, 0.5, 0.5)
    @test step(prevfloat(0.5), 2.0) == 2.0
    @test step(0.5, 2.0) == 1.0

    # number types and units may differ between the two end values, and between lo and hi
    @test LinearSoftening(0, 1.0e6, 0, 1.0) === LinearSoftening(0.0, 1.0e6, 0.0, 1.0)
    @test Value(LinearSoftening(5MPa, 1.0e7Pa, 0.0, 1.0).min_value) ≈ 5.0e6Pa
end

@testset "DecaySoftening argument types" begin
    s = DecaySoftening()
    @test @inferred(s(1.0f0, 2.0)) isa Float32
    @test s(1.0f0, 2.0) ≈ s(1.0, 2.0)
    @test @inferred(s(1.0, 2.0f0)) ≈ s(1.0, 2.0)
    # d/dx of v / (x/εref + 1)^n
    εref, n = 1.0e-13, 0.1
    for x in (0.0, 1.0e-12)
        @test ForwardDiff.derivative(x -> s(x, 2.0), x) ≈ -2.0 * n / εref * (x / εref + 1)^(-n - 1)
    end
    @test ForwardDiff.derivative(v -> s(1.0, v), 2.0) ≈ s(1.0, 1.0)
end

@testset "NonLinearSoftening parameters" begin
    for σ in (0.0, -0.5, NaN, Inf)
        @test_throws "a finite σ > 0" NonLinearSoftening(; ξ₀ = 30.0, Δ = 10.0, σ)
    end
    for name in (:ξ₀, :Δ, :μ), value in (NaN, Inf)
        @test_throws "a finite $name" NonLinearSoftening(; name => value)
    end
    @test_throws "a finite σ > 0" NonLinearSoftening(30.0, 10.0, 1.0, 0.0)
    s = NonLinearSoftening(; ξ₀ = 30MPa, Δ = 10MPa)
    @test nondimensionalize(s, GEO_units()) isa NonLinearSoftening
    @test convert_precision(Float32, s) isa NonLinearSoftening{Float32}
    @test isbits(s)
end

@testset "softened cohesion" begin
    for law in (DruckerPrager, DruckerPrager_regularised, DruckerPragerCap)
        for softening_C in (NonLinearSoftening(; ξ₀ = 1.0e7Pa, Δ = 2.0e7Pa), LinearSoftening(-1.0e6Pa, 1.0e7Pa, 0.0, 1.0))
            @test_throws "a cohesion C ≥ 0 at every accumulated strain" law(; softening_C)
        end
        for softening_C in (NonLinearSoftening(; ξ₀ = 1.0e7Pa, Δ = 1.0e7Pa), LinearSoftening(0.0Pa, 1.0e7Pa, 0.0, 1.0), DecaySoftening())
            p = law(; softening_C)
            @test nondimensionalize(p, GEO_units()) isa law
            @test convert_precision(Float32, p) isa law
        end
    end
    # a negative cohesion is accepted where no law softens it
    for law in (DruckerPrager, DruckerPrager_regularised)
        softening_C = LinearSoftening(-5.0Pa, -1.0Pa, 0.0, 1.0)
        @test_throws "a cohesion C ≥ 0 at every accumulated strain" law(; C = -10.0Pa, softening_C)
        @test_throws "a cohesion C ≥ 0 at every accumulated strain" law(; C = -10.0Pa, softening_C = DecaySoftening())
        @test law(; C = -10.0Pa) isa law
    end
    # an infinite cohesion is a law that does not yield
    @test DruckerPrager(; C = Inf * Pa, softening_C = DecaySoftening()) isa DruckerPrager
end
