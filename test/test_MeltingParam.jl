using Test
using LinearAlgebra
using GeoParams
using StaticArrays
using LaTeXStrings

@testset "MeltingParam.jl" begin

    #Make sure structure is isbits
    x = MeltingParam_Caricchi()
    @test isbits(x)
    @test param_info(x).Equation === L"$\phi = {1 \over {1 + \exp( {800-T[^oC] \over 23})}}$"
    @test sprint(show, x) == "Caricchi et al. melting parameterization"

    # This tests the various melting parameterizations
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 10km)

    T = collect(250:100:1250) * K .+ 273.15K
    T_nd = Float64.(T / CharUnits_GEO.Temperature)

    # Caricchi parameterization [in ND numbers, which is anyways the typical use case]
    p = MeltingParam_Caricchi()
    @test isbits(p)
    phi_dim = zeros(size(T))
    args = (; T = ustrip.(T))
    compute_meltfraction!(phi_dim, p, args)

    phi_dim1 = zeros(size(phi_dim))
    compute_meltfraction!(phi_dim1, p, args) # in-place routine

    p_nd = p
    p_nd = nondimensionalize(p_nd, CharUnits_GEO)
    @test isbits(p_nd)
    phi_nd = zeros(size(T))
    args = (; T = T_nd)
    compute_meltfraction!(phi_nd, p_nd, args)

    # Do this computation manually, using the actual expression of Caricchi
    T_C = collect(250:100:1250)    # in celsius
    Phi_solid = 1.0 .- 1.0 ./ (1.0 .+ exp.((800.0 .- T_C) ./ 23.0))
    Phi_anal = 1.0 .- Phi_solid

    @test sum(phi_dim - Phi_anal) < 1.0e-12
    @test sum(phi_dim1 - Phi_anal) < 1.0e-12
    @test sum(phi_nd - Phi_anal) < 1.0e-12

    # test derivative vs T
    dϕdT_dim = zeros(size(T))
    args = (; T = ustrip.(T))
    compute_dϕdT!(dϕdT_dim, p, args)
    @test sum(dϕdT_dim) ≈ 0.008102237679214096

    #------------------------------
    # 5th order polynomial
    p = MeltingParam_5thOrder()
    @test isbits(p)
    @test param_info(p).Equation === L"$\phi = aT^5 + bT^4 + cT^3 + dT^2 + eT + f$"
    @test sprint(show, p) == "5th order polynomial melting curve: phi = 2.083291971482524e-12 T^5 + -1.239502833666574e-8T^4 + 2.938887604687626e-5T^3 + -0.034711533077108T^2 + 20.425403874539178T + -4790.664658179178  963.15 K ≤ T ≤ 1388.2 K"
    compute_meltfraction!(phi_dim, p, args)
    @test sum(phi_dim) ≈ 4.708427909521561

    # experimental data to create the fit
    data = [
        1115 100
        1050 90
        969 85
        932 80
        907 70
        880 60
        850 54
        825 51.7
        800 52.9
        775 46.3
        750 44.9
        725 29.9
        700 14.9
        690 0
    ]

    data[:, 2] = data[:, 2] / 100
    Tdata = data[:, 1] .+ 273.15
    phi = zeros(size(Tdata))
    args = (; T = ustrip.(Tdata))
    compute_meltfraction!(phi, p, args)

    @test norm(data[:, 2] - phi) ≈ 0.07151515017819135

    # test derivative vs T
    dϕdT_dim = zeros(size(T))
    args = (; T = ustrip.(T))
    compute_dϕdT!(dϕdT_dim, p, args)
    @test sum(dϕdT_dim) ≈ 0.006484458453421382
    #------------------------------

    #------------------------------
    # 4th order polynomial
    p = MeltingParam_4thOrder()
    @test isbits(p)
    @test param_info(p).Equation === L"$\phi = bT^4 + cT^3 + dT^2 + eT + f$"
    @test sprint(show, p) == "4th order polynomial melting curve: phi = -7.594512597174117e-10T^4 + 3.469192091489447e-6T^3 + -0.00592352980926T^2 + 4.482855645604745T + -1268.730161921053  963.15 K ≤ T ≤ 1270.15 K"
    compute_meltfraction!(phi_dim, p, args)
    @test sum(phi_dim) ≈ 4.853749635538406

    # experimental data to create the fit
    data = [
        1000 100
        990 100
        975 93
        950 89.2
        925 76.3
        900 69.6
        875 59
        850 54
        825 51.7
        800 52.9
        775 46.3
        750 44.9
        725 29.9
        700 14.9
        690 0
    ]

    data[:, 2] = data[:, 2] / 100
    Tdata = data[:, 1] .+ 273.15
    phi = zeros(size(Tdata))
    args = (; T = ustrip.(Tdata))
    compute_meltfraction!(phi, p, args)

    @test norm(data[:, 2] - phi) ≈ 0.0678052542705406

    # test derivative vs T
    dϕdT_dim = zeros(size(T))
    args = (; T = ustrip.(T))
    compute_dϕdT!(dϕdT_dim, p, args)
    @test sum(dϕdT_dim) ≈ 0.00830985782591842
    #------------------------------

    #------------------------------
    # Quadratic parameterisation
    p = MeltingParam_Quadratic()
    @test isbits(p)
    @test param_info(p).Equation === L"$\phi = 1.0 - ((T_l - T)/(T_l - T_s))^2$"
    @test sprint(show, p) == "Quadratic melting curve:  ϕ = 1.0 - ((Tₗ-T)/(Tₗ-Tₛ))² with Tₛ=963.15 K, Tₗ=1273.15 K "
    compute_meltfraction!(phi_dim, p, args)
    @test sum(phi_dim) ≈ 5.0894901144641

    dϕdT_dim = zeros(size(T))
    compute_dϕdT!(dϕdT_dim, p, args)
    @test sum(dϕdT_dim) ≈ 0.009365244536940681
    #------------------------------

    #------------------------------
    # Assimilation parameterisation
    p = MeltingParam_Assimilation()
    @test isbits(p)
    @test param_info(p).Equation === L"$\phi = f(T_S,T_l,a) taking crustal assimilation into account.$"
    @test sprint(show, p) == "Quadratic melting assimilation parameterisation after Spera & Bohrson (2001)"
    compute_meltfraction!(phi_dim, p, args)
    @test sum(phi_dim) ≈ 5.0
    dϕdT_dim = zeros(size(T))
    compute_dϕdT!(dϕdT_dim, p, args)
    @test sum(abs.(dϕdT_dim)) ≈ 0.004638138717073775
    # ϕ and dϕ/dT are continuous at X = 1/2 and ϕ reaches 0 and 1 at T_s and T_l, for any a
    for q in (p, MeltingParam_Assimilation(; a = 0.05))
        T_s, T_l = NumValue(q.T_s), NumValue(q.T_l)
        T_m, δ = (T_s + T_l) / 2, 1.0e-9
        @test compute_meltfraction(q, (; T = T_s)) == 0
        @test compute_meltfraction(q, (; T = T_l)) ≈ 1
        @test compute_meltfraction(q, (; T = T_m - δ)) ≈ 0.5 atol = 1.0e-8
        @test compute_meltfraction(q, (; T = T_m + δ)) ≈ 0.5 atol = 1.0e-8
        @test compute_dϕdT(q, (; T = T_m - δ)) ≈ compute_dϕdT(q, (; T = T_m + δ)) rtol = 1.0e-8
    end
    #------------------------------

    #------------------------------
    # Melnik parameterisation
    p_basalt = MeltingParam_Smooth3rdOrder()
    p_rhyolite = MeltingParam_Smooth3rdOrder(a = 3043.0, b = -10552.0, c = 12204.9, d = -4709.0)
    @test isbits(p_basalt)
    @test isbits(p_rhyolite)
    @test param_info(p_basalt).Equation === L"$\phi = f(T)$"
    @test sprint(show, p_basalt) == "Smooth 3rd order melting parameterization"
    compute_meltfraction!(phi_dim, p_basalt, args)
    @test sum(phi_dim) ≈ 2.963636933098781

    compute_meltfraction!(phi_dim, p_rhyolite, args)
    @test sum(phi_dim) ≈ 4.498360881531148

    dϕdT_dim = zeros(size(T))
    compute_dϕdT!(dϕdT_dim, p_basalt, args)
    @test sum(abs.(dϕdT_dim)) ≈ 0.010340923744790025

    compute_dϕdT!(dϕdT_dim, p_rhyolite, args)
    @test sum(abs.(dϕdT_dim)) ≈ 0.0049712527005299255

    #=
    p_basalt   = MeltingParam_Smooth3rdOrder()
    p_rhyolite = MeltingParam_Smooth3rdOrder(a=3043.0,b=−10552.0,c=12204.9,d=−4709.0)
    T_C=600:1200
    T=T_C .+ 273.15
    ϕ_basalt = zeros(size(T))
    ϕ_rhyolite = zeros(size(T))
    dϕdT_basalt = zeros(size(T))
    dϕdT_rhyolite = zeros(size(T))

    compute_meltfraction!(ϕ_basalt, p_basalt, (;T=T))
    compute_meltfraction!(ϕ_rhyolite, p_rhyolite, (;T=T))
    compute_dϕdT!(dϕdT_basalt, p_basalt, (;T=T))
    compute_dϕdT!(dϕdT_rhyolite, p_rhyolite, (;T=T))

    using Plots
    plt1 = plot(T_C, ϕ_basalt, label="basalt", xlabel="T (C)", ylabel="ϕ")
    plot!(plt1,T_C, ϕ_rhyolite, label="rhyolite")

    plt2 = plot(T_C, dϕdT_basalt, label="basalt",xlabel="T (C)", ylabel="dϕ/dT")
    plot!(plt2,T_C, dϕdT_rhyolite, label="rhyolite")

    plot(plt1, plt2, layout=(2,1))
    =#


    Rhyolite = joinpath(@__DIR__, "test_data", "MAGEMin_Rhyolite.in")
    PD_MAGEMin = MAGEMin_Diagram(Rhyolite)
    @test sprint(show, PD_MAGEMin) isa String
    args = (; T = ustrip.(Tdata), P = fill(1.0e7, length(Tdata)))
    compute_meltfraction!(phi_dim, PD_MAGEMin, args)
    @test sum(phi_dim) ≈ 5.674678228571429
    #------------------------------

    # Test computation of melt parameterization for the whole computational domain, using arrays
    MatParam = Vector{MaterialParams}(undef, 5)
    MatParam[1] = SetMaterialParams(;
        Name = "Mantle", Phase = 1, Melting = PerpleX_LaMEM_Diagram(joinpath(@__DIR__, "test_data", "Peridotite_dry.in"))
    )

    MatParam[2] = SetMaterialParams(;
        Name = "Crust", Phase = 2, Melting = MeltingParam_Caricchi()
    )

    # No melting parameterization for this phase
    MatParam[3] = SetMaterialParams(;
        Name = "UpperCrust", Phase = 3, Melting = MeltingParam_5thOrder(), Density = PT_Density()
    )

    # No melting parameterization for this phase
    MatParam[4] = SetMaterialParams(; Name = "LowerCrust", Phase = 4, Density = PT_Density())

    # No melting parameterization for this phase
    ϕ_vec = fill(0.55, 100)
    MatParam[5] = SetMaterialParams(; Name = "Asthenosphere", Phase = 5, Melting = Vector_MeltingParam(ϕ = ϕ_vec), Density = PT_Density())

    Mat_tup = Tuple(MatParam)

    # test computing material properties
    n = 100
    Phases = ones(Int64, n, n, n)
    Phases[:, :, 20:end] .= 2
    Phases[:, :, 50:end] .= 3
    Phases[:, :, 70:end] .= 4
    Phases[:, :, 90:end] .= 5

    ϕ = zeros(size(Phases))
    dϕdT = zeros(size(Phases))
    T = ones(size(Phases)) * 1500
    P = ones(size(Phases)) * 10
    index = fill(20, size(Phases))

    args = (P = P, T = T, index = index)
    compute_meltfraction!(ϕ, Mat_tup, Phases, args) #allocations coming from computing meltfraction using PhaseDiagram_LookupTable
    @test sum(ϕ) / n^3 ≈ 0.6089802363373018

    compute_dϕdT!(dϕdT, Mat_tup, Phases, args)
    @test sum(dϕdT) / n^3 ≈ 4.6959345678313734e-5

    # test computing material properties when we have PhaseRatios, instead of Phase numbers
    PhaseRatio = zeros(n, n, n, 5)
    for i in CartesianIndices(Phases)
        j = Phases[i]
        I = CartesianIndex(i, j)
        PhaseRatio[I] = 1.0
    end

    compute_meltfraction!(ϕ, Mat_tup, PhaseRatio, args)
    @test sum(ϕ) / n^3 ≈ 0.6089802363373018

    compute_dϕdT!(dϕdT, Mat_tup, PhaseRatio, args)
    @test sum(dϕdT) / n^3 ≈ 4.6959345678313734e-5

    # Test smoothening of the melting curves:
    p = SmoothMelting(; p = MeltingParam_5thOrder())
    @test_throws "SmoothMelting requires a melting parameterization with solidus" SmoothMelting(MeltingParam_Caricchi())
    @test_throws "SmoothMelting requires a melting parameterization with solidus" SmoothMelting(MeltingParam_Volatile())
    @test isbits(p)
    T = collect(250:100:1250) * K .+ 273.15K
    phi_dim = zeros(size(T))
    args = (; T = ustrip.(T))
    compute_meltfraction!(phi_dim, p, args)
    @test sum(phi_dim) ≈ 4.7084279086574226

    dϕdT = zeros(size(T))
    compute_dϕdT!(dϕdT, p, args)
    @test sum(dϕdT) ≈ 0.006484458820973323

    # try non-dimensionalisation
    p_nd = nondimensionalize(p, CharUnits_GEO)
    @test isbits(p_nd)
    @test isdimensional(p_nd.p.a) == false
    @test p_nd.p.a ≈ 6968.639721576996

    p1 = dimensionalize(p_nd, CharUnits_GEO)
    @test isdimensional(p1.p.a) == true
    @test Value(p1.p.a) ≈ Value(p.p.a)

    #Mat_tup = ( SetMaterialParams( Name="Mantle", Phase=1, Melting=SmoothMelting(MeltingParam_4thOrder())),
    #            SetMaterialParams( Name="Crust", Phase=2, Melting=MeltingParam_5thOrder()),
    #            SetMaterialParams( Name="UpperCrust", Phase=3, Melting=SmoothMelting(MeltingParam_5thOrder()), Density=PT_Density()),
    #            SetMaterialParams( Name="LowerCrust", Phase=4, Density=PT_Density())
    #                )
    Mat_tup = (
        SetMaterialParams(;
            Name = "Mantle", Phase = 1, Melting = SmoothMelting(MeltingParam_4thOrder())
        ),
        SetMaterialParams(; Name = "Crust", Phase = 2, Melting = MeltingParam_5thOrder()),
        SetMaterialParams(;
            Name = "UpperCrust",
            Phase = 3,
            Melting = SmoothMelting(MeltingParam_5thOrder()),
            Density = PT_Density(),
        ),
        SetMaterialParams(; Name = "LowerCrust", Phase = 4, Density = PT_Density()),
        SetMaterialParams(; Name = "Air", Phase = 5),
    )

    ϕ = zeros(size(Phases))
    dϕdT = zeros(size(Phases))
    T = ones(size(Phases)) * (800 + 273.15)
    P = ones(size(Phases)) * 10
    args = (P = P, T = T)
    compute_meltfraction!(ϕ, Mat_tup, Phases, args) #allocation free
    @test sum(ϕ) / n^3 ≈ 0.3422377699021051

    compute_dϕdT!(dϕdT, Mat_tup, Phases, args) #allocation free
    @test sum(dϕdT) / n^3 ≈ 0.0005249809490115178

    # test PhaseRatio and StaticArrays PhaseRatios as input
    args = (P = 0.0, T = 1000.0 + 273.15)
    PhaseRatio = (0.25, 0.25, 0.25, 0.25, 0.0)
    @test 0.6990975127596035 ≈ compute_meltfraction_ratio(PhaseRatio, Mat_tup, args)

    SvPhaseRatio = SA[0.25, 0.25, 0.25, 0.25, 0.0]
    @test 0.6990975127596035 ≈ compute_meltfraction_ratio(SvPhaseRatio, Mat_tup, args)


    @testset "melting parameterizations show & compute" begin
        params = (
            MeltingParam_Caricchi(),
            MeltingParam_Smooth3rdOrder(),
            MeltingParam_5thOrder(),
            MeltingParam_4thOrder(),
            MeltingParam_Quadratic(),
            MeltingParam_Assimilation(),
            MeltingParam_Volatile(),
            SmoothMelting(),
        )
        args = (; T = 1000.0)
        # regression values at T = 1000 K for each parameterization (ϕ, dϕ/dT)
        expected = Dict(
            "MeltingParam_Caricchi" => (0.03990867150277612, 0.0016659117148547591),
            "MeltingParam_Quadratic" => (0.2236116285119667, 0.005684703433922994),
            "MeltingParam_4thOrder" => (0.33650619572740403, 0.005567262683439406),
        )
        for p in params
            @test sprint(show, p) isa String
            ϕ = compute_meltfraction(p, args)
            dϕ = compute_dϕdT(p, args)
            @test 0 <= ϕ <= 1
            @test dϕ isa Number
            key = string(nameof(typeof(p)))
            if haskey(expected, key)
                @test ϕ ≈ expected[key][1] rtol = 1.0e-6
                @test dϕ ≈ expected[key][2] rtol = 1.0e-6
            end
        end
        # in-place 4th-order variant
        ϕ = zeros(3)
        compute_dϕdT!(ϕ, MeltingParam_4thOrder(); T = fill(1000.0, 3))
        @test ϕ isa AbstractArray
    end

    @testset "solidus must lie below liquidus" begin
        laws = (MeltingParam_Quadratic, MeltingParam_Assimilation, MeltingParam_4thOrder, MeltingParam_5thOrder)
        for law in laws, T_s in (1300.0K, 1000.0K)
            @test_throws ArgumentError law(; T_s, T_l = 1000.0K)
            @test_throws "$(nameof(law)) requires a solidus below the liquidus, T_s < T_l; got T_s = $T_s, T_l = 1000.0 K" law(; T_s, T_l = 1000.0K)
        end
        # positional, promoting, mixed-unit, copying and nondimensional construction
        msg = "requires a solidus below the liquidus"
        @test_throws msg MeltingParam_Quadratic(1300.0K, 1000.0K, true)
        @test_throws msg MeltingParam_Quadratic(1300K, 1000.0f0K, true)
        @test_throws msg MeltingParam_Quadratic(; T_s = 1000.0C, T_l = 1200.0K)
        @test_throws msg MeltingParam_Quadratic(MeltingParam_Quadratic(); T_s = GeoUnit(1300.0K))
        nd(T) = nondimensionalize(GeoUnit(T), CharUnits_GEO)
        @test_throws msg MeltingParam_Quadratic(; T_s = nd(1300.0K), T_l = nd(1000.0K))
        # a dimensional and a nondimensional temperature cannot be compared
        msg_mixed = "requires T_s and T_l to be both dimensional or both nondimensional; got T_s = 1300.0 K"
        @test_throws msg_mixed MeltingParam_Quadratic(GeoUnit(1300.0K), nd(1000.0K), true)
        for law in laws
            @test_throws msg_mixed law(; T_s = GeoUnit(1300.0K), T_l = nd(1400.0K))
            @test_throws "both nondimensional" law(law(); T_s = nd(900.0K))
        end
        # distinct in Float64, equal in Float32
        p = MeltingParam_Quadratic(; T_s = 1000.0K, T_l = 1000.000001K)
        @test_throws msg convert_precision(Float32, p)

        # laws below and above the characteristic temperature keep their bounds through a round trip
        for law in laws, (T_s, T_l) in ((1000.0K, 1300.0K), (0.5K, 0.9K))
            p = law(; T_s, T_l)
            p_nd = nondimensionalize(p, CharUnits_GEO)
            p_dim = dimensionalize(p_nd, CharUnits_GEO)
            @test NumValue(p_nd.T_s) < NumValue(p_nd.T_l)
            @test typeof(p_dim) === typeof(p)
            @test Value(p_dim.T_s) ≈ T_s
            @test Value(p_dim.T_l) ≈ T_l
        end
    end

    @testset "positional constructors" begin
        for law in (MeltingParam_Quadratic, MeltingParam_Assimilation, MeltingParam_4thOrder, MeltingParam_5thOrder)
            p = law()
            geounits = ntuple(i -> getfield(p, i), fieldcount(typeof(p)) - 1)
            quantities = Value.(geounits)
            @test law(geounits...) === law(quantities...) === p
            @test law(quantities..., false) === law(; apply_bounds = false)
            @test law(Float32.(quantities)...) === convert_precision(Float32, p)
            # mixed precision promotes
            @test law(Float32(quantities[1]), quantities[2:end]...) isa typeof(p)
            @test_throws ArgumentError law(quantities[1:(end - 1)]...)
        end
        @test_throws "requires a solidus below the liquidus" MeltingParam_Quadratic(1300.0K, 1000.0K)
        @test_throws "requires a > 0" MeltingParam_Assimilation(1000.0K, 1300.0K, -0.1)

        @test MeltingParam_Smooth3rdOrder(; a = 517.9f0).a.val === Float64(517.9f0)
        @test_throws ArgumentError MeltingParam_Smooth3rdOrder(517.9, -1619.0, 1699.0, -597.4, 273.15K, 1000.0K)
    end

    @testset "parameters that divide" begin
        for (law, kw, msg) in (
                (MeltingParam_Assimilation, (; a = 0.0), "MeltingParam_Assimilation requires a > 0; got a = 0.0"),
                (MeltingParam_Assimilation, (; a = -0.005), "MeltingParam_Assimilation requires a > 0; got a = -0.005"),
                (MeltingParam_Caricchi, (; b = 0.0K), "MeltingParam_Caricchi divides by b and requires b ≠ 0; got b = 0.0 K"),
                (MeltingParam_Smooth3rdOrder, (; Tchar = 0.0K), "MeltingParam_Smooth3rdOrder divides by Tchar and requires Tchar ≠ 0; got Tchar = 0.0 K"),
                (SmoothMelting, (; k_sol = 0.0 / K), "SmoothMelting requires k_sol > 0; got k_sol = 0.0"),
                (SmoothMelting, (; k_liq = -0.2 / K), "SmoothMelting requires k_liq > 0; got k_liq = -0.2"),
                (MeltingParam_Volatile, (; Tref = 0.0K), "MeltingParam_Volatile divides by Tref and requires Tref ≠ 0; got Tref = 0.0 K"),
                (MeltingParam_Volatile, (; Pref = 0.0Pa), "MeltingParam_Volatile divides by Pref and requires Pref ≠ 0; got Pref = 0.0 Pa"),
                (MeltingParam_MaficVolatile, (; Tref = 0.0K), "MeltingParam_MaficVolatile divides by Tref and requires Tref ≠ 0; got Tref = 0.0 K"),
                (MeltingParam_MaficVolatile, (; Pref = 0.0Pa), "MeltingParam_MaficVolatile divides by Pref and requires Pref ≠ 0; got Pref = 0.0 Pa"),
            )
            @test_throws ArgumentError law(; kw...)
            @test_throws msg law(; kw...)
            # the defaults survive nondimensionalization, dimensionalization and conversion
            p = law()
            p_nd = nondimensionalize(p, CharUnits_GEO)
            @test typeof(dimensionalize(p_nd, CharUnits_GEO)) === typeof(p)
            @test convert_precision(Float32, p) isa law
        end
        @test compute_meltfraction(MeltingParam_Assimilation(; a = 1.0e-6), (; T = 973.15)) == 0
        # a negative width reverses the curve but divides by nothing
        @test compute_meltfraction(MeltingParam_Caricchi(; b = -23.0K), (; T = 1073.15)) ≈ 0.5
    end

    @testset "apply_bounds of the sigmoid laws" begin
        rhyolite = (; a = 3043.0, b = -10552.0, c = 12204.9, d = -4709.0)
        for (law, kw) in (
                (MeltingParam_Caricchi, (;)), (MeltingParam_Caricchi, (; b = -23.0K)),
                (MeltingParam_Smooth3rdOrder, (;)), (MeltingParam_Smooth3rdOrder, rhyolite),
            )
            bounded, raw = law(; kw...), law(; kw..., apply_bounds = false)
            @test bounded.apply_bounds
            @test !raw.apply_bounds
            for T in 0.0:50.0:5000.0
                args = (; T)
                ϕ = @inferred compute_meltfraction(bounded, args)
                @test 0 <= ϕ <= 1
                @test ϕ === @inferred compute_meltfraction(raw, args)
                @test (@inferred compute_dϕdT(bounded, args)) === @inferred compute_dϕdT(raw, args)
            end
            # the clamp keeps the derivative that automatic differentiation carries
            dϕ = GeoParams.ForwardDiff.derivative(T -> compute_meltfraction(bounded, (; T)), 1100.0)
            @test dϕ ≈ compute_dϕdT(bounded, (; T = 1100.0))
        end
    end

    # exp(θ) exceeds floatmax(Float32) for θ > 88, which the cold end of every curve reaches.
    @testset "sigmoid laws are finite where exp(θ) overflows" begin
        derivative = GeoParams.ForwardDiff.derivative
        rhyolite = (; a = 3043.0, b = -10552.0, c = 12204.9, d = -4709.0)
        for p in (MeltingParam_Smooth3rdOrder(), MeltingParam_Smooth3rdOrder(; rhyolite...))
            k = map(NumValue, (p.a, p.b, p.c, p.d))
            T0, Tchar = NumValue(p.T0), NumValue(p.Tchar)
            for T in 200.0:1.0:2500.0
                d64 = compute_dϕdT(p, (; T))
                d32 = @inferred compute_dϕdT(p, (; T = Float32(T)))
                @test d32 isa Float32
                @test isfinite(d64) && isfinite(d32)
                @test d64 >= 0 && d32 >= 0
                # dϕ/dT = s |θ'|. Rounding perturbs θ by about eps times the sum of its terms, which
                # changes s by the same relative amount, and θ' by eps times the sum of its terms.
                x = abs(T - T0) / Tchar
                ϕ = compute_meltfraction(p, (; T))
                s = min(ϕ, 1 - ϕ)
                terms = evalpoly(x, abs.(k))
                dterms = evalpoly(x, (abs(k[2]), 2abs(k[3]), 3abs(k[4]))) / Tchar
                @test d32 ≈ d64 rtol = 0 atol = eps(Float32) * (terms * d64 + dterms * s) + floatmin(Float32)
            end
            # strictly increasing through the melting range
            @test all(T -> compute_dϕdT(p, (; T)) > 0, 1000.0:1500.0)
        end
        # A narrow or negative width reaches the overflow within 0-5000 K, in Float64 for |b| = 1 K.
        laws = (
            MeltingParam_Smooth3rdOrder(), MeltingParam_Smooth3rdOrder(; rhyolite...), MeltingParam_Caricchi(),
            MeltingParam_Caricchi(; b = 1.0K), MeltingParam_Caricchi(; b = -1.0K),
        )
        for p in laws, F in (Float32, Float64)
            f(T) = compute_meltfraction(p, (; T))
            df(T) = compute_dϕdT(p, (; T))
            for T in F(0):F(20):F(5000)
                @test isfinite(df(T))
                @test derivative(f, T) ≈ df(T) rtol = 1.0e4 * eps(F) atol = floatmin(F)
                @test isfinite(derivative(df, T))
            end
            @test isfinite(df(floatmax(F)))
            @test 0 <= f(floatmax(F)) <= 1
        end
    end

    # The exponents of the smoothed steps reach 2k |T - T_s|, about 300 at 200 K for k = 0.2/K: exp
    # overflows there in Float32, and in Float64 for the sharper steps.
    @testset "SmoothMelting is finite far from the solidus and liquidus" begin
        derivative = GeoParams.ForwardDiff.derivative
        coefficients(p::MeltingParam_4thOrder) = map(NumValue, (p.f, p.e, p.d, p.c, p.b))
        coefficients(p::MeltingParam_5thOrder) = map(NumValue, (p.f, p.e, p.d, p.c, p.b, p.a))
        for curve in (MeltingParam_4thOrder(), MeltingParam_5thOrder()), k in (0.2, 1.0, 10.0)
            p = SmoothMelting(; p = curve, k_sol = k / K, k_liq = k / K)
            f(T) = compute_meltfraction(p, (; T))
            df(T) = compute_dϕdT(p, (; T))
            # The polynomial loses digits where its large terms cancel: its error is about eps times
            # the sum of their magnitudes. The steps, of slope at most k / 2, pass it on to dϕ/dT.
            c = abs.(coefficients(curve))
            dc = ntuple(i -> i * c[i + 1], length(c) - 1)
            atol(T, F) = eps(F) * evalpoly(T, c)
            datol(T, F) = eps(F) * (evalpoly(T, dc) + 2k * evalpoly(T, c))
            # Each test lists the temperatures that fail; a NaN fails every comparison.
            Ts = 200.0:1.0:2500.0
            @test (@inferred compute_meltfraction(p, (; T = 300.0f0))) isa Float32
            @test (@inferred compute_dϕdT(p, (; T = 300.0f0))) isa Float32
            @test filter(T -> !(abs(f(Float32(T)) - f(T)) <= atol(T, Float32)), Ts) == []
            @test filter(T -> !(abs(df(Float32(T)) - df(T)) <= datol(T, Float32)), Ts) == []
            for F in (Float32, Float64)
                @test filter(T -> !(abs(derivative(f, T) - df(T)) <= datol(T, F)), F.(Ts)) == []
                @test filter(T -> !isfinite(derivative(df, T)), F.(Ts)) == []
            end
        end
    end

    @testset "SmoothMelting stays in [0, 1] without a jump in dϕ/dT" begin
        derivative = GeoParams.ForwardDiff.derivative
        curves = (
            MeltingParam_4thOrder(), MeltingParam_5thOrder(), MeltingParam_Quadratic(), MeltingParam_Assimilation(),
            MeltingParam_Quadratic(; T_s = 1000.0K, T_l = 1010.0K), # narrower than the ramps for k = 0.02/K
        )
        for curve in curves, k in (0.02, 0.2, 1.0, 10.0)
            p = SmoothMelting(; p = curve, k_sol = k / K, k_liq = k / K)
            f(T) = compute_meltfraction(p, (; T))
            df(T) = compute_dϕdT(p, (; T))
            for F in (Float32, Float64)
                @test filter(T -> !(0 <= f(T) <= 1), F(0):F(0.25):F(5000)) == []
                @test f(floatmax(F)) == 1
                @test df(floatmax(F)) == 0
            end
            Ts = 200.0:0.25:2500.0
            @test filter(T -> !(abs(derivative(f, T) - df(T)) <= 1.0e-10), Ts) == []
            # Across the ends of the ramps, where the branches meet, dϕ/dT changes by at most a slope
            # times the step; a jump would not shrink with the step.
            T_s, T_l = NumValue(curve.T_s), NumValue(curve.T_l)
            w = min(1 / 2k, (T_l - T_s) / 2)
            for T in (T_s - w, T_s, T_s + w, T_l - w, T_l, T_l + w)
                @test abs(df(T + 1.0e-7) - df(T - 1.0e-7)) < 1.0e-5
            end
        end
        # an inner fit that leaves [0, 1] between its solidus and liquidus is confined as well
        p = SmoothMelting(MeltingParam_4thOrder(; f = -1268.63))
        ϕ(T) = compute_meltfraction(p, (; T))
        @test filter(T -> !(0 <= ϕ(T) <= 1), 0.0:0.25:5000.0) == []
        @test filter(T -> !(abs(derivative(ϕ, T) - compute_dϕdT(p, (; T))) <= 1.0e-10), 0.0:0.25:5000.0) == []
    end

    # The docstring of MeltingParam_5thOrder documents the decrease.
    @testset "the default 5th order fit decreases between 1298 K and 1337 K" begin
        p = MeltingParam_5thOrder()
        @test compute_meltfraction(p, (; T = 1330.0)) < compute_meltfraction(p, (; T = 1300.0))
        @test compute_dϕdT(p, (; T = 1315.0)) < 0
    end

    @testset "melt laws reject non-finite parameters" begin
        poly4 = (; b = 1.0 / K^4, c = 1.0 / K^3, d = 1.0 / K^2, e = 1.0 / K, f = 1.0NoUnits, T_s = 1.0K, T_l = 2.0K)
        poly5 = (; a = 1.0 / K^5, poly4...)
        cubic = (; a = 1.0NoUnits, b = 1.0NoUnits, c = 1.0NoUnits, d = 1.0NoUnits, T0 = 1.0K, Tchar = 1.0K)
        for (law, params) in (
                (MeltingParam_Caricchi, (; a = 1.0K, b = 1.0K, c = 1.0K)), (MeltingParam_Smooth3rdOrder, cubic),
                (MeltingParam_Quadratic, (; T_s = 1.0K, T_l = 2.0K)), (MeltingParam_4thOrder, poly4), (MeltingParam_5thOrder, poly5),
                (MeltingParam_Assimilation, (; T_s = 1.0K, T_l = 2.0K, a = 1.0NoUnits)),
            )
            @test law(; params...) isa law
            for (name, value) in pairs(params), bad in (NaN, Inf, -Inf)
                kw = merge(params, NamedTuple{(name,)}((bad * value,)))
                @test_throws "$(nameof(law)) requires a finite $name; got $name = $bad" law(; kw...)
            end
        end
        for (law, name, bad) in (
                (MeltingParam_Volatile, :Tref, NaN * K), (MeltingParam_MaficVolatile, :Pref, Inf * Pa),
                (SmoothMelting, :k_sol, Inf / K),
            )
            @test_throws "$(nameof(law)) requires a finite $name" law(; NamedTuple{(name,)}((bad,))...)
        end
    end

    @testset "assimilation law for every normal a" begin
        derivative = GeoParams.ForwardDiff.derivative
        for F in (Float64, Float32)
            exponents = (exponent(floatmin(F)):(F === Float64 ? 73 : 9):(exponent(floatmax(F)) - 1))
            for a in (floatmin(F), exp2.(F.(exponents))..., F(0.005), floatmax(F))
                # 1128 K is the midpoint, and T -> 2256 K - T is exact on this grid
                p = MeltingParam_Assimilation(; T_s = F(1000)K, T_l = F(1256)K, a = a * NoUnits)
                @test NumValue(p.a) === a
                f(T) = compute_meltfraction(p, (; T))
                df(T) = compute_dϕdT(p, (; T))
                # rounding of the exponent k X ≤ k / 2 sets the relative error
                tol = 2 * eps(F) * (1 + 2 * log1p(inv(a) / 2))
                T = F(1000):F(0.5):F(1256)
                ϕ = f.(T)
                @test f(F(1128)) ≈ 0.5 rtol = 0 atol = tol
                @test ϕ[1] == 0 && ϕ[end] == 1
                @test all(x -> 0 <= x <= 1, ϕ)
                @test maximum(abs.(ϕ .+ reverse(ϕ) .- 1)) <= tol
                @test all(>=(-tol), diff(ϕ))
                @test all(T -> isfinite(df(T)) && df(T) > 0 || a < 1.0e-30, T)
                @test all(T -> isapprox(derivative(f, T), df(T); rtol = max(4tol, 1.0e-3 * (F === Float32)), atol = floatmin(F)), T[2:(end - 1)])
            end
            # the limit of a large a is the straight line ϕ = X
            p = MeltingParam_Assimilation(; T_s = F(1000)K, T_l = F(1256)K, a = F(1.0e15)NoUnits)
            @test compute_meltfraction(p, (; T = F(1064))) ≈ 0.25 rtol = 2 * eps(F)
            @test compute_dϕdT(p, (; T = F(1064))) ≈ 1 / 256 rtol = 2 * eps(F)
        end
        @test_throws "MeltingParam_Assimilation requires a ≥ 2.2250738585072014e-308, below which 1 / a overflows; got a = 1.0e-310" MeltingParam_Assimilation(; a = 1.0e-310)
        @test_throws "MeltingParam_Assimilation requires a ≥ 1.1754944e-38" MeltingParam_Assimilation(; T_s = 1000.0f0K, T_l = 1256.0f0K, a = 1.0f-40NoUnits)
    end

    @testset "compute_dϕdT of the capped smooth law" begin
        for F in (Float64, Float32), p in (
                    MeltingParam_Smooth3rdOrder(),
                    MeltingParam_Smooth3rdOrder(; a = 3043.0, b = -10552.0, c = 12204.9, d = -4709.0),
                )
            f(T) = compute_meltfraction(p, (; T))
            # θ exceeds 200 up to about 536 K for basalt and 790 K for rhyolite
            for T in F(200):F(10):F(530)
                @test f(T) === f(F(200))
                @test compute_dϕdT(p, (; T)) === zero(F)
                @test GeoParams.ForwardDiff.derivative(f, T) === zero(F)
            end
        end
        @test compute_dϕdT(MeltingParam_Smooth3rdOrder(), (; T = 600.0)) > 0
    end

    @testset "apply_bounds = false extrapolates the formula" begin
        q = MeltingParam_Quadratic(; apply_bounds = false)
        @test compute_meltfraction(q, (; T = 900.0)) < 0
        @test compute_meltfraction(q, (; T = 1300.0)) > compute_meltfraction(q, (; T = 1400.0))
        @test compute_meltfraction(q, (; T = 2000.0)) ≈ 1 - ((1273.15 - 2000) / 310)^2
        m = MeltingParam_Assimilation(; apply_bounds = false)
        @test compute_meltfraction(m, (; T = 300.0)) ≈ -0.005
        @test compute_meltfraction(m, (; T = 2000.0)) ≈ 1.005
    end

    # Parameters that are valid in Float64 but degenerate in Float32, at a Float32 temperature.
    @testset "Float64 laws at Float32 temperatures" begin
        derivative = GeoParams.ForwardDiff.derivative
        interval = (; T_s = 1000.0K, T_l = 1000.00001K)
        # law, temperature, ϕ
        cases = (
            (MeltingParam_Quadratic(; interval...), (999.0f0 => 0, 1000.0f0 => 0, 1001.0f0 => 1)),
            (MeltingParam_Assimilation(; interval...), (999.0f0 => 0, 1000.0f0 => 0, 1001.0f0 => 1)),
            (MeltingParam_Quadratic(; interval..., apply_bounds = false), (1000.0f0 => 0,)),
            (MeltingParam_Assimilation(; interval..., apply_bounds = false), (999.0f0 => -0.005, 1000.0f0 => 0, 1001.0f0 => 1.005)),
            (MeltingParam_Caricchi(; b = 1.0e-50K), (200.0f0 => 0, 1073.0f0 => 0, 1074.0f0 => 1, 2500.0f0 => 1)),
            (MeltingParam_Caricchi(; b = -1.0e-50K), (200.0f0 => 1, 1073.0f0 => 1, 1074.0f0 => 0, 2500.0f0 => 0)),
            (MeltingParam_Assimilation(; T_s = 1000.0K, T_l = 1256.0K, a = 1.0e-46), (900.0f0 => 0, 1000.0f0 => 0, 1128.0f0 => 0.5, 1256.0f0 => 1, 1300.0f0 => 1)),
            (MeltingParam_Assimilation(; T_s = 1000.0K, T_l = 1256.0K, a = 1.0e-40), (900.0f0 => 0, 1000.0f0 => 0, 1128.0f0 => 0.5, 1256.0f0 => 1, 1300.0f0 => 1)),
            (MeltingParam_Assimilation(; T_s = 1000.0K, T_l = 1256.0K, a = 1.0e39), (1000.0f0 => 0, 1064.0f0 => 0.25, 1128.0f0 => 0.5, 1256.0f0 => 1)),
            (MeltingParam_Smooth3rdOrder(; Tchar = 1.0e-50K), (200.0f0 => 0, 1000.0f0 => 1)),
        )
        allocs(f::F, p, T) where {F} = (f(p, (; T)); @allocated f(p, (; T)))
        for (p, values) in cases, (T, ϕ) in values
            f(T) = compute_meltfraction(p, (; T))
            df(T) = compute_dϕdT(p, (; T))
            @test (@inferred f(T)) isa Float32
            @test f(T) ≈ ϕ atol = 1.0e-6
            @test (@inferred df(T)) isa Float32
            @test isfinite(df(T))
            @test df(T) ≈ df(Float64(T)) rtol = 1.0e-6 atol = floatmin(Float32)
            @test isfinite(@inferred derivative(f, T))
            @test allocs(compute_meltfraction, p, T) == 0
            @test allocs(compute_dϕdT, p, T) == 0
        end
        # At θ = 0 the slope is 1/(4b), which exceeds floatmax(Float32) here.
        p = MeltingParam_Caricchi(; a = 800.0K, b = 1.0e-50K, c = 200.0K)
        @test compute_meltfraction(p, (; T = 1000.0f0)) === 0.5f0
        @test compute_dϕdT(p, (; T = 1000.0f0)) === Inf32

        laws = (
            MeltingParam_Caricchi, MeltingParam_Smooth3rdOrder, MeltingParam_Quadratic,
            MeltingParam_4thOrder, MeltingParam_5thOrder, MeltingParam_Assimilation,
        )
        for law in laws
            p = law()
            p32 = convert_precision(Float32, p)
            for T in 200.0f0:0.5f0:2500.0f0
                args = (; T)
                ϕ, dϕ = compute_meltfraction(p, args), compute_dϕdT(p, args)
                @test isfinite(ϕ) && isfinite(dϕ)
                @test ϕ === compute_meltfraction(p32, args) && dϕ === compute_dϕdT(p32, args)
            end
        end
    end

    # The docstrings of both laws state the size of this error.
    @testset "Float32 rounding error of the polynomial fits" begin
        max_error(p, Ts) = maximum(abs(compute_meltfraction(p, (; T)) - compute_meltfraction(p, (; T = Float64(T)))) for T in Ts)
        for (p, bound) in ((MeltingParam_4thOrder(), 0.0015), (MeltingParam_5thOrder(), 0.01))
            Ts = range(nextfloat(Float32(NumValue(p.T_s))), prevfloat(Float32(NumValue(p.T_l))); length = 100_001)
            @test bound / 10 < max_error(p, Ts) < bound
        end
    end

    @testset "quadratic slope of a narrow interval" begin
        for (F, w) in ((Float64, 1.0e-162), (Float32, 1.0f-23))
            p = MeltingParam_Quadratic(; T_s = zero(F) * K, T_l = w * K)
            @test compute_dϕdT(p, (; T = zero(F))) ≈ 2 / w
            @test compute_dϕdT(p, (; T = w / 2)) ≈ 1 / w
            @test compute_dϕdT(p, (; T = w)) === zero(F)
        end
    end

    @testset "Vector_MeltingParam" begin
        vm = Vector_MeltingParam(ϕ = fill(0.3, 10))
        @test param_info(vm) isa MaterialParamsInfo
        @test sprint(show, vm) isa String
        @test vm(; index = 3) == 0.3            # precomputed melt fraction at an index
        @test compute_dϕdT(vm; index = 3) == 0.0
    end

    @testset "volatile-dependent laws stay in [0, 1]" begin
        for p in (MeltingParam_Volatile(), MeltingParam_MaficVolatile()), F in (Float32, Float64)
            grid = Iterators.product(500:50:1700, 0:100:1000, 0:0.5:8, 0:0.25:1) # K, MPa, wt%, wt%
            outside = filter(collect(grid)) do (T, P, H2O, CO2)
                ϕ = p(; T = F(T), P = F(1.0e6 * P), mH2O = F(H2O / 100), mCO2 = F(CO2 / 100))
                !(0 <= ϕ <= 1)
            end
            @test isempty(outside)
        end
    end

    @testset "MeltingParam_Volatile" begin
        p = MeltingParam_Volatile()
        @test isbits(p)
        @test param_info(p).Equation isa LaTeXString
        @test occursin("Volatile-dependent", sprint(show, p))

        # melt fraction stays a fraction
        ϕ_dry = p(; T = 1100.0, P = 2.0e8, mH2O = 0.0, mCO2 = 0.0)
        @test 0.0 <= ϕ_dry <= 1.0

        # dissolved water depresses the liquidus -> more melt at fixed T
        ϕ_wet = p(; T = 1100.0, P = 2.0e8, mH2O = 0.04, mCO2 = 0.0)
        @test ϕ_wet > ϕ_dry

        # hotter -> more melt (erfc monotone)
        @test p(; T = 1200.0, P = 2.0e8, mH2O = 0.04) > ϕ_wet

        # compute_meltfraction / callable-with-args forms agree
        args = (; T = 1100.0, P = 2.0e8, mH2O = 0.04, mCO2 = 0.0)
        @test compute_meltfraction(p, args) == ϕ_wet
        @test p(args) == ϕ_wet

        # the fitted crystal fraction leaves [0, 1] here: 1.038 on the cold tail, and an amplitude
        # a < 0 that would give -0.0084 for CO2-rich, water-rich compositions at low pressure
        for F in (Float32, Float64)
            solid = (; T = F(700), P = F(4.0e8), mH2O = F(0.015))
            @test compute_meltfraction(p, solid) === F(0)
            @test compute_dϕdT(p, solid) == 0
            liquid = (; T = F(600), P = F(0), mH2O = F(0.08), mCO2 = F(0.01))
            @test compute_meltfraction(p, liquid) === F(1)
            @test compute_dϕdT(p, liquid) == 0
        end
        @test p(; T = 1323.0, P = 0.0, mH2O = 0.08, mCO2 = 0.01) == 1

        # a cold-end crystal fraction 2a < 1 leaves the melt fraction at 1 - 2a
        @test p(; T = 600.0, P = 2.0e8, mH2O = 0.04) ≈ 0.17168 rtol = 1.0e-12

        # dϕ/dT by ForwardDiff vs central finite difference
        d = compute_dϕdT(p; T = 1100.0, P = 2.0e8, mH2O = 0.04, mCO2 = 0.0)
        h = 1.0e-2
        fd = (p(; T = 1100.0 + h, P = 2.0e8, mH2O = 0.04) - p(; T = 1100.0 - h, P = 2.0e8, mH2O = 0.04)) / (2h)
        @test d ≈ fd rtol = 1.0e-4
        # more melt as it heats up -> dϕ/dT > 0
        @test d > 0

        # in-place dϕ/dT
        Tarr = [1050.0, 1100.0, 1150.0]
        darr = zeros(3)
        compute_dϕdT!(darr, p; T = Tarr)
        @test darr[2] ≈ compute_dϕdT(p; T = 1100.0)

        # in-place dϕ/dT must honor the volatile args, not silently drop them
        darr_wet = zeros(3)
        compute_dϕdT!(darr_wet, p; T = Tarr, P = 2.0e8, mH2O = 0.04, mCO2 = 0.0)
        @test darr_wet[2] ≈ compute_dϕdT(p; T = 1100.0, P = 2.0e8, mH2O = 0.04, mCO2 = 0.0)
        @test darr_wet[2] != darr[2]   # water changes the derivative

        # per-cell P / mH2O / mCO2 arrays, mixed with domain-wide scalars
        darr_arr = zeros(3)
        compute_dϕdT!(
            darr_arr, p;
            T = Tarr, P = fill(2.0e8, 3), mH2O = [0.0, 0.04, 0.02], mCO2 = 0.0,
        )
        @test darr_arr[2] ≈ darr_wet[2]
        @test darr_arr[1] ≈ compute_dϕdT(p; T = 1050.0, P = 2.0e8, mH2O = 0.0, mCO2 = 0.0)

        # Float32 struct stays Float32
        p32 = MeltingParam_Volatile(; T0 = 273.0f0K, Tref = 1.0f0K, Pref = 1.0f6Pa)
        @test p32(; T = 1100.0f0, P = 2.0f8, mH2O = 0.04f0, mCO2 = 0.0f0) isa Float32

        # dimensional Quantity input (the @unpack_units branch)
        @test p(; T = 1100.0K, P = 200.0MPa, mH2O = 0.04) ≈ ϕ_wet rtol = 1.0e-6

        # nondimensionalization: ϕ is a fraction -> invariant
        CharDim = GEO_units(; viscosity = 1.0e19, length = 1000km)
        p_nd = nondimensionalize(p, CharDim)
        @test p_nd(;
            T = nondimensionalize(1100.0K, CharDim),
            P = nondimensionalize(2.0e8Pa, CharDim),
            mH2O = 0.04, mCO2 = 0.0,
        ) ≈ ϕ_wet

        # through SetMaterialParams
        ph = SetMaterialParams(; Phase = 1, Melting = MeltingParam_Volatile())
        @test compute_meltfraction(ph, args) ≈ ϕ_wet
    end

    @testset "MeltingParam_MaficVolatile" begin
        p = MeltingParam_MaficVolatile()
        @test isbits(p)
        @test param_info(p).Equation isa LaTeXString
        @test occursin("mafic", sprint(show, p))

        # melt fraction stays a fraction, in the fit's interior and clamped outside it
        ϕ = p(; T = 1200.0, P = 2.0e8, mH2O = 0.03, mCO2 = 0.0)
        @test 0.0 <= ϕ <= 1.0
        @test ϕ ≈ 0.4118665258837746 rtol = 1.0e-10   # cross-checked against a literal translation of parameters_melting_curve_mafic.m

        # hotter -> more melt (in-domain, non-clamped)
        @test p(; T = 1250.0, P = 2.0e8, mH2O = 0.03) > ϕ

        @test p(; T = 900.0, P = 5.0e7, mH2O = 0.005, mCO2 = 0.002) == 0.0
        @test p(; T = 1600.0, P = 2.0e8, mH2O = 0.01, mCO2 = 0.0) == 1.0
        @test compute_meltfraction(p, (; T = 900.0, P = 5.0e7, mH2O = 0.005)) == 0.0

        # compute_meltfraction / callable-with-args forms agree
        args = (; T = 1200.0, P = 2.0e8, mH2O = 0.03, mCO2 = 0.0)
        @test compute_meltfraction(p, args) == ϕ
        @test p(args) == ϕ

        # dϕ/dT by ForwardDiff vs central finite difference (interior point, away from the clamp)
        d = compute_dϕdT(p; T = 1200.0, P = 2.0e8, mH2O = 0.03, mCO2 = 0.0)
        h = 1.0e-2
        fd = (p(; T = 1200.0 + h, P = 2.0e8, mH2O = 0.03) - p(; T = 1200.0 - h, P = 2.0e8, mH2O = 0.03)) / (2h)
        @test d ≈ fd rtol = 1.0e-4
        @test d > 0   # hotter -> more melt

        # in-place dϕ/dT must honor the volatile args, not silently drop them
        Tarr = [1150.0, 1200.0, 1250.0]
        darr_wet = zeros(3)
        compute_dϕdT!(darr_wet, p; T = Tarr, P = 2.0e8, mH2O = 0.03, mCO2 = 0.0)
        @test darr_wet[2] ≈ compute_dϕdT(p; T = 1200.0, P = 2.0e8, mH2O = 0.03, mCO2 = 0.0)

        darr_dry = zeros(3)
        compute_dϕdT!(darr_dry, p; T = Tarr)
        @test all(iszero, darr_dry)

        # per-cell P / mH2O arrays, mixed with domain-wide scalars
        darr_arr = zeros(3)
        compute_dϕdT!(darr_arr, p; T = Tarr, P = fill(2.0e8, 3), mH2O = fill(0.03, 3), mCO2 = 0.0)
        @test darr_arr ≈ darr_wet

        # dimensional Quantity input (the @unpack_units branch)
        @test p(; T = 1200.0K, P = 200.0MPa, mH2O = 0.03) ≈ ϕ rtol = 1.0e-6

        # nondimensionalization: ϕ is a fraction -> invariant
        CharDim = GEO_units(; viscosity = 1.0e19, length = 1000km)
        p_nd = nondimensionalize(p, CharDim)
        @test p_nd(;
            T = nondimensionalize(1200.0K, CharDim),
            P = nondimensionalize(2.0e8Pa, CharDim),
            mH2O = 0.03, mCO2 = 0.0,
        ) ≈ ϕ

        # through SetMaterialParams
        ph = SetMaterialParams(; Phase = 1, Melting = MeltingParam_MaficVolatile())
        @test compute_meltfraction(ph, args) ≈ ϕ
    end

end
