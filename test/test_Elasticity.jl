using Test
using GeoParams
using LaTeXStrings
using ForwardDiff
import GeoParams: effective_ε
import GeoParams.Diffusion
import GeoParams.Dislocation

@testset "Elasticity.jl" begin
    # every array argument is checked against the destination, the input included
    let el = ConstantElasticity(), ε = zeros(4), τ_old = zeros(4)
        @test_throws DimensionMismatch compute_εII!(ε, el, ones(5); τII_old = τ_old, dt = 1.0)
        @test_throws DimensionMismatch compute_τII!(ε, el, ones(5); τII_old = τ_old, dt = 1.0)
        @test_throws DimensionMismatch compute_εvol!(ε, el, ones(5); P_old = τ_old, dt = 1.0)
        @test_throws DimensionMismatch compute_p!(ε, el, ones(5); P_old = τ_old, dt = 1.0)
    end


    # This tests the MaterialParameters structure
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 10km)

    # ConstantElasticity ---------
    a = ConstantElasticity()
    info = param_info(a)
    @test info.Equation === L"$Constant elasticity$"
    @test sprint(show, a) == "Linear elasticity with shear modulus: G = 5.0e10 Pa, Poisson's ratio: ν = 0.5, bulk modulus: Kb = Inf Pa and Young's module: E=1.5e11 Pa"
    @test isbits(a)
    @test NumValue(a.G) == 5.0e10
    @test repr("text/plain", a) isa String

    a_nd = a
    a_nd = nondimensionalize(a_nd, CharUnits_GEO)
    @test a_nd.G.val ≈ 5000.0

    a = SetConstantElasticity(; Kb = 5.0e10, ν = 0.43)
    @test Value(a.E) ≈ 2.1e10Pa

    a = SetConstantElasticity(; G = 5.0e10, ν = 0.43)
    @test Value(a.E) ≈ 1.43e11Pa

    a = SetConstantElasticity(; G = 5.0e10, Kb = 1.0e11)
    @test Value(a.E) ≈ 1.2857142857142856e11Pa

    @test isvolumetric(a) == true

    b = ConstantElasticity()
    v = SetMaterialParams(; CompositeRheology = CompositeRheology((ConstantElasticity(),)))
    vv = (
        SetMaterialParams(; Phase = 1, CompositeRheology = CompositeRheology((ConstantElasticity(),))),
        SetMaterialParams(; Phase = 2, CompositeRheology = CompositeRheology((ConstantElasticity(),))),
    )

    @test get_G(b) == b.G.val
    @test get_G(v) == b.G.val
    @test get_G(vv, 1) == get_G(vv, 2) == b.G.val # for multiple phases

    @test get_Kb(b) == b.Kb.val
    @test get_Kb(v) == b.Kb.val
    @test get_Kb(vv, 1) == get_Kb(vv, 2) == b.Kb.val # for multiple phases

    # Test get_G and get_Kb with a composite rheology
    v1 = SetDiffusionCreep(Diffusion.dry_anorthite_Rybacki_2006) # SetPeierlsCreep("Dry Olivine | Goetze and Evans (1979)")
    @test isbits(v1)
    v2 = SetDislocationCreep(Dislocation.dry_anorthite_Rybacki_2006)
    e1 = ConstantElasticity()           # elasticity
    # CompositeRheologies
    c = CompositeRheology(v1, v2, e1)   # with elasticity

    r = SetMaterialParams(;
        CompositeRheology = c
    )

    @test get_G(c) == get_G(r) == r.CompositeRheology[1].elements[3].G.val
    @test get_Kb(c) == get_Kb(r) == r.CompositeRheology[1].elements[3].Kb.val

    # Compute with Floats
    τII = 20.0e6
    τII_old = 15.0e6
    p = 10.0e6
    P_old = 5.0e6
    dt = 1.0e6
    argsτ = (τII_old = τII_old, dt = dt)
    argsp = (P_old = P_old, dt = dt)
    @test compute_εII(a, τII, argsτ) ≈ 5.0e-11  # compute
    @test compute_τII(a, 1.0e-15, argsτ) ≈ 1.50001e7
    @test compute_εvol(a, p, argsp) ≈ -5.0e-11  # compute
    @test compute_p(a, 1.0e-15, argsp) ≈ 4.9999e6
    @test dεII_dτII(a, τII, argsτ) ≈ 1.0e-17
    @test dτII_dεII(a, 1.0e-15, argsτ) ≈ 1.0e17
    @test dεvol_dp(a, p, argsp) ≈ -1.0e-17
    @test dp_dεvol(a, 1.0e-15, argsp) ≈ -1.0e17
    @test SetConstantElasticity(; G = 3.0e10, ν = 0.5).E.val ≈ 9.0e10

    # elasticity inside a parallel element (Kelvin-Voigt) solves
    kv = CompositeRheology(LinearViscous(; η = 1.0e21Pa * s), Parallel(ConstantElasticity(), LinearViscous(; η = 1.0e20Pa * s)))
    τ_kv = first(compute_τII(kv, 1.0e-15, argsτ))
    @test compute_εII(kv, τ_kv, argsτ) ≈ 1.0e-15

    # Test with arrays
    τII_old_array = ones(10) * 15.0e6
    τII_array = ones(10) * 20.0e6
    ε_el_array = similar(τII_array)
    p_old_array = ones(10) * 20.0e6
    p_array = ones(10) * 26.0e6
    εvol_el_array = similar(p_array)
    argsτ = (τII_old = τII_old_array, dt = dt)
    argsp = (P_old = p_old_array, dt = dt)
    compute_εII!(ε_el_array, a, τII_array, argsτ)
    @test ε_el_array[1] ≈ 5.0e-11
    compute_εvol!(εvol_el_array, a, p_array, argsp)
    @test εvol_el_array[1] ≈ -6.0e-11
    compute_τII!(τII_array, a, ε_el_array, argsτ)
    @test τII_array[1] ≈ 2.0e7
    compute_p!(p_array, a, εvol_el_array, argsp)
    @test p_array[1] ≈ 2.6e7

    # iselastic
    @test iselastic(a) == true
    @test iselastic(LinearViscous()) == false

    # effective_ε — 2D (scalar components, single phase via CompositeRheology)
    cel = ConstantElasticity()
    e = CompositeRheology((cel,))
    εxx, εyy, εxy = 1.0e-15, -0.5e-15, 0.2e-15
    τxx_old, τyy_old, τxy_old = 1.0e6, -0.5e6, 0.2e6
    dt_eff = 1.0e6
    εxx_e, εyy_e, εxy_e = effective_ε(εxx, εyy, εxy, e, τxx_old, τyy_old, τxy_old, dt_eff)
    @test εxx_e ≈ εxx + τxx_old / (2 * NumValue(cel.G) * dt_eff)
    @test εyy_e ≈ εyy + τyy_old / (2 * NumValue(cel.G) * dt_eff)

    # effective_εII — 2D
    εII_2d = effective_εII(εxx, εyy, εxy, e, τxx_old, τyy_old, τxy_old, dt_eff)
    @test εII_2d isa Float64

    # effective_ε — 3D (scalar components, single phase via CompositeRheology)
    εzz, εyz, εxz = 0.0, 0.1e-15, 0.1e-15
    τzz_old, τyz_old, τxz_old = 0.0, 0.1e6, 0.1e6
    res3d = effective_ε(εxx, εyy, εzz, εyz, εxz, εxy, e, τxx_old, τyy_old, τzz_old, τyz_old, τxz_old, τxy_old, dt_eff)
    @test length(res3d) == 6

    # effective_εII — 3D
    εII_3d = effective_εII(εxx, εyy, εzz, εyz, εxz, εxy, e, τxx_old, τyy_old, τzz_old, τyz_old, τxz_old, τxy_old, dt_eff)
    @test εII_3d isa Float64

    # effective_ε with phase — 2D
    vv2 = (
        SetMaterialParams(; Phase = 1, CompositeRheology = CompositeRheology((ConstantElasticity(),))),
        SetMaterialParams(; Phase = 2, CompositeRheology = CompositeRheology((ConstantElasticity(),))),
    )
    εxx_ep, εyy_ep, εxy_ep = effective_ε(εxx, εyy, εxy, vv2, τxx_old, τyy_old, τxy_old, dt_eff, 1)
    @test εxx_ep ≈ εxx_e

    # effective_εII with phase — 2D
    εII_2dp = effective_εII(εxx, εyy, εxy, vv2, τxx_old, τyy_old, τxy_old, dt_eff, 1)
    @test εII_2dp ≈ εII_2d

    # effective_ε with phase — 3D
    res3dp = effective_ε(εxx, εyy, εzz, εyz, εxz, εxy, vv2, τxx_old, τyy_old, τzz_old, τyz_old, τxz_old, τxy_old, dt_eff, 1)
    @test length(res3dp) == 6

    # effective_εII with phase — 3D
    εII_3dp = effective_εII(εxx, εyy, εzz, εyz, εxz, εxy, vv2, τxx_old, τyy_old, τzz_old, τyz_old, τxz_old, τxy_old, dt_eff, 1)
    @test εII_3dp isa Float64

    # each elastic-parameter pair hits a different branch of SetConstantElasticity
    @test SetConstantElasticity(; G = 3.0e10, ν = 0.3) isa ConstantElasticity
    @test SetConstantElasticity(; Kb = 1.0e11, ν = 0.3) isa ConstantElasticity
    @test SetConstantElasticity(; E = 1.0e11, ν = 0.3) isa ConstantElasticity
    @test SetConstantElasticity(; Kb = 1.0e11, G = 3.0e10) isa ConstantElasticity
    @test_throws "exactly 2 of G, ν, E, Kb; got 3" SetConstantElasticity(; G = 3.0e10, ν = 0.25, E = 1.0)
    @test_throws "exactly 2 of G, ν, E, Kb; got 1" SetConstantElasticity(; G = 3.0e10)

    # compute_εII / compute_εvol on a phase without elasticity (isempty branch)
    no_el = SetMaterialParams(; Phase = 2, Density = ConstantDensity())
    @test compute_εII(no_el, (;)) == 0.0
    @test compute_εvol(no_el, (;)) == 0.0
    #=
    # Check that it works if we give a phase array
    MatParam = (
        SetMaterialParams(; Name="Mantle", Phase=1, Elasticity=ConstantElasticity()),
        SetMaterialParams(;
            Name="Crust", Phase=2, Elasticity=ConstantElasticity(; G=1e10Pa)
        ),
        SetMaterialParams(;
            Name="Crust", Phase=2, HeatCapacity=ConstantHeatCapacity(; Cp=1100J / kg / K)
        ),
    )

    # test computing material properties
    n = 100
    Phases = ones(Int64, n, n, n)
    Phases[:, :, 20:end] .= 2
    Phases[:, :, 60:end] .= 2

    τII      =  ones(size(Phases))*20e6;
    τII_old  =  ones(size(Phases))*15e6;
    ε_el = zero(τII);
    args = (τII_old=τII_old, dt=1e6);
    compute_εII!(ε_el, MatParam, Phases, τII, args)    # computation routine w/out P (not used in most heat capacity formulations)
    @test maximum(ε_el[1,1,:]) ≈ 2.5e-10

    # test if we provide phase ratios
    PhaseRatio = zeros(n, n, n, 3)
    for i in CartesianIndices(Phases)
        j = Phases[i]
        I = CartesianIndex(i, j)
        PhaseRatio[I] = 1.0
    end

    # Note; using PhaseRatio currently requires an array of timesteps - can probably be fixed to also allow scalars
    dt_arr   =  ones(size(Phases))*1e6;     # needs to be an array of timesteps currently
    args = (τII=τII, τII_old=τII_old, dt=dt_arr);
    compute_εII!(ε_el, MatParam, PhaseRatio, args)
    @test maximum(ε_el[1,1,:]) ≈ 2.5e-10

    args1 = (τII=τII, τII_old=τII_old, dt=1e6);
    compute_εII!(ε_el, MatParam, PhaseRatio, args1)
    @test maximum(ε_el[1,1,:]) ≈ 2.5e-10

    num_alloc = @allocated compute_εII!(ε_el, MatParam, PhaseRatio, args)
    @test maximum(ε_el[1,1,:]) ≈ 2.5e-10
    @test num_alloc <= 32

    # -----------------------
    =#

    @testset "elastic parameter & dispatch branches" begin
        # default branch (no parameters given -> G = 26 GPa, ν = 0.4)
        ed = SetConstantElasticity()
        @test NumValue(ed.G) ≈ 26.0e9
        # ν = 0.5 (incompressible) -> isvolumetric == false
        @test isvolumetric(SetConstantElasticity(; G = 3.0e10, ν = 0.5)) == false
        @test isvolumetric(SetConstantElasticity(; G = 3.0e10, ν = 0.25)) == true
    end

end

@testset "Elastic parameter checks" begin
    for (kw, msg) in (
            ((; Kb = 1.0e10, ν = 0.5), "requires a finite G > 0; got G = 0.0 Pa"),
            ((; G = 0.0, ν = 0.2), "requires G > 0"),
            ((; G = NaN, ν = 0.2), "requires G > 0"),
            ((; G = Inf, ν = 0.3), "requires a finite G > 0; got G = Inf"),
            ((; G = 1.0e10, E = 4.0e10), "requires -1 < ν ≤ 1/2; got ν = 1.0"),
            ((; Kb = 0.0, G = 1.0e10), "requires"),
            ((; G = 1.0e10, ν = -1.0), "requires -1 < ν ≤ 1/2; got ν = -1.0"),
            ((; Kb = 1.0e10, ν = -1.0), "requires -1 < ν ≤ 1/2"),
            ((; E = 1.0e10, ν = 0.7), "requires -1 < ν ≤ 1/2; got ν = 0.7"),
        )
        @test_throws ArgumentError SetConstantElasticity(; kw...)
        @test_throws msg SetConstantElasticity(; kw...)
    end
    @test_throws "requires Kb > 0" ConstantElasticity(; G = 1.0e10Pa, Kb = -1.0Pa)

    # incompressible limit, reached from each pair that allows it
    for el in (
            SetConstantElasticity(; G = 1.0e10, ν = 0.5), SetConstantElasticity(; E = 3.0e10, ν = 0.5),
            SetConstantElasticity(; G = 1.0e10, Kb = Inf),
        )
        @test NumValue(el.G) ≈ 1.0e10
        @test NumValue(el.E) ≈ 3.0e10
        @test NumValue(el.ν) == 0.5
        @test NumValue(el.Kb) == Inf
        @test !isvolumetric(el)
    end

    # any two moduli give the other two, from both constructors
    G, ν, Kb, E = 3.0e10, 0.25, 5.0e10, 7.5e10
    for kw in ((; G, ν), (; Kb, ν), (; E, ν), (; G, Kb), (; G, E), (; Kb, E))
        in_pascal = map((k, x) -> k === :ν ? x : x * Pa, keys(kw), values(kw))
        for el in (SetConstantElasticity(; kw...), ConstantElasticity(; NamedTuple{keys(kw)}(in_pascal)...))
            @test collect(NumValue.((el.G, el.ν, el.Kb, el.E))) ≈ [G, ν, Kb, E]
            @test isvolumetric(el)
        end
    end
    # a single modulus is completed by the defaults
    @test NumValue(ConstantElasticity(; E = 3.0e10Pa).G) ≈ 1.0e10
    @test NumValue(ConstantElasticity(; Kb = 1.0e11Pa).G) == 5.0e10
    @test isvolumetric(ConstantElasticity(; Kb = 1.0e11Pa))

    # more than two moduli must agree
    @test ConstantElasticity(; G = G * Pa, ν, Kb = Kb * Pa) isa ConstantElasticity
    @test ConstantElasticity(G * Pa, ν, Kb * Pa, E * Pa) isa ConstantElasticity
    @test_throws ArgumentError ConstantElasticity(; G = 1.0e10Pa, Kb = 2.0e10Pa, ν = 0.5)
    @test_throws "requires ν = 0.2857142857142857, which G = 1.0e10 Pa and Kb = 2.0e10 Pa determine; got ν = 0.5" ConstantElasticity(; G = 1.0e10Pa, Kb = 2.0e10Pa, ν = 0.5)
    @test_throws "requires E = 2.5e10, which" ConstantElasticity(; G = 1.0e10Pa, ν = 0.25, E = 1.0e10Pa)
    @test_throws "requires ν = 0.5, which" ConstantElasticity(; G = 1.0e10Pa, ν = 0.3, Kb = Inf * Pa)
    @test_throws "requires ν = 0.125, which" ConstantElasticity(5.0e10Pa, 0.25, 5.0e10Pa, 1.25e11Pa)

    # rounding in Float32 and rescaling keep the moduli consistent
    for ν in (-0.99, 0.0, 0.4999, 0.5)
        el = SetConstantElasticity(; G = 5.0e10, ν)
        @test NumValue(convert_precision(Float32, el).ν) == Float32(ν)
        @test NumValue(nondimensionalize(el, GEO_units()).ν) == ν
    end

    # moduli in different units
    el = SetConstantElasticity(; Kb = 100GPa, G = 3.0e10Pa)
    @test Value(el.Kb) ≈ 1.0e11Pa
    @test Value(el.E) ≈ Value(SetConstantElasticity(; Kb = 1.0e11, G = 3.0e10).E)
end

@testset "Elastic strain rates of a material phase" begin
    el = SetConstantElasticity(; G = 3.0e10, ν = 0.25)
    phase = SetMaterialParams(; Elasticity = el)
    args = (; τII = 2.0e7, τII_old = 1.5e7, P = 1.0e7, P_old = 5.0e6, dt = 1.0e6)
    @test compute_εII(phase, args) == compute_εII(el, 2.0e7; τII_old = 1.5e7, dt = 1.0e6)
    @test compute_εvol(phase, args) == compute_εvol(el, 1.0e7; P_old = 5.0e6, dt = 1.0e6)
end

@testset "Dual Poisson ratio at the incompressible limit" begin
    # ν = 1/2 is accepted by its plain value, whatever the partials
    for ∂ν in (-1.0, 1.0)
        ν = ForwardDiff.Dual(0.5, ∂ν)
        for el in (ConstantElasticity(; G = 1.0e10Pa, ν), ConstantElasticity(; E = 3.0e10Pa, ν), SetConstantElasticity(; G = 1.0e10Pa, ν))
            @test ForwardDiff.value(el.Kb.val) == Inf
            @test !isvolumetric(el)
        end
        el = ConstantElasticity(; G = 1.0e10Pa, ν)
        # E = 2G(1 + ν)
        @test ForwardDiff.value(el.E.val) ≈ 3.0e10
        @test only(ForwardDiff.partials(el.E.val)) ≈ 2.0e10 * ∂ν
        @test_throws "-1 < ν ≤ 1/2" ConstantElasticity(; G = 1.0e10Pa, ν = ForwardDiff.Dual(0.6, ∂ν))
        @test_throws "-1 < ν ≤ 1/2" ConstantElasticity(; G = 1.0e10Pa, ν = ForwardDiff.Dual(-1.0, ∂ν))
    end
end
