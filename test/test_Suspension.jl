using Test
using GeoParams, ForwardDiff

@testset "Suspension" begin
    melt = GiordanoMeltViscosity()
    ER = Roscoe1952_Crystals(ϕ_max = 0.6)
    IZ = IshiiZuber1979_Bubbles()
    law = Suspension(melt; crystals = ER, bubbles = IZ)
    T, ϕ_x, ϕ_gas = 1100.0, 0.3, 0.4
    args = (; T, ϕ_x, ϕ_gas)
    ε, τ = 1.0e-3, 1.0e6
    # bubbles fill the fraction ϕ_gas / (1 - ϕ_x) of the bubbly melt (Truby et al., 2015, eq. 3.2)
    ηr = (1 - ϕ_x / 0.6)^-2.5 / (1 - ϕ_gas / (1 - ϕ_x))

    @test isbits(law)
    @test law.law === melt
    @test Roscoe1952_Crystals().ϕ_max == 1 / 1.35
    @test Roscoe1952_Crystals().n == 2.5
    @test Roscoe1952_Crystals(0.6f0, 2) isa Roscoe1952_Crystals{Float32}
    @test startswith(sprint(show, law), "Suspension: crystals = Roscoe1952_Crystals")
    @test param_info(law).Comment == param_info(melt).Comment

    @testset "relative viscosities" begin
        rv = compute_relative_viscosity
        # Einstein (1906) limit: η_r ≈ 1 + 2.5ϕ for dilute spheres
        @test rv(Roscoe1952_Crystals(ϕ_max = 1), 1.0e-6) ≈ 1 + 2.5e-6 rtol = 1.0e-10
        @test rv(IZ, 1.0e-6) ≈ 1 + 1.0e-6 rtol = 1.0e-10
        @test rv(Roscoe1952_Crystals(ϕ_max = 1), 0.2) ≈ 0.8^-2.5 rtol = 1.0e-14
        @test rv(IZ, 0.5) == 2
        # Keller & Suckale (2019): Krieger–Dougherty form with ϕ_max = 0.58, B = 4
        @test rv(Roscoe1952_Crystals(ϕ_max = 0.58, n = 0.58 * 4), 0.29) ≈ 0.5^-2.32 rtol = 1.0e-14
        @test rv(ER, 0.6) == Inf
        @test rv(IZ, 1.0) == Inf
        for ϕ in (-0.1, 0.61)
            @test isnan(rv(ER, ϕ))
        end
        for ϕ in (-0.1, 1.1)
            @test isnan(rv(IZ, ϕ))
        end
        @test rv(IZ, 0) === 1.0
        @test rv(law; ϕ_x, ϕ_gas) ≈ ηr rtol = 1.0e-14
        @test rv(law, (; T, ϕ_x, ϕ_gas)) == rv(law; ϕ_x, ϕ_gas)
        @test rv(Suspension(melt); ϕ_x, ϕ_gas) === 1.0
        @test_throws UndefKeywordError rv(law; ϕ_gas)
        @test_throws UndefKeywordError compute_τII(law, ε; T, ϕ_gas)
    end

    @testset "Newtonian melt: η = η_melt η_r" begin
        η_melt = compute_τII(melt, ε; T) / (2ε)
        @test compute_τII(law, ε; args...) ≈ 2 * η_melt * ηr * ε rtol = 1.0e-12
        @test compute_εII(law, τ; args...) ≈ τ / (2 * η_melt * ηr) rtol = 1.0e-12
        @test compute_τII(law, ε, args) == compute_τII(law, ε; args...)
        @test compute_viscosity_εII(law, ε, args) ≈ η_melt * ηr rtol = 1.0e-12
    end

    @testset "no suspended phases leaves the law unchanged" begin
        @test compute_εII(law, τ; T, ϕ_x = 0, ϕ_gas = 0) == compute_εII(melt, τ; T)
        @test compute_τII(Suspension(melt), ε; args...) == compute_τII(melt, ε; T)
        @test compute_τII(Suspension(melt; bubbles = IZ), ε; args...) ≈ compute_τII(melt, ε; T) / (1 - ϕ_gas / (1 - ϕ_x)) rtol = 1.0e-12
    end

    @testset "nonlinear law: inverse and derivatives" begin
        dis = Suspension(SetDislocationCreep(GeoParams.Dislocation.wet_olivine_Mei_2000b); crystals = ER, bubbles = IZ)
        a = (; T = 1473.0, P = 300.0e6, f = 300.0e6, ϕ_x, ϕ_gas)
        @test compute_τII(dis, compute_εII(dis, τ; a...); a...) ≈ τ rtol = 1.0e-10
        @test dεII_dτII(dis, τ; a...) ≈ dεII_dτII(dis.law, τ; a...) / ηr rtol = 1.0e-12
        ε_dis = 1.0e-14
        τ_dis = compute_τII(dis, ε_dis; a...)
        @test dτII_dεII(dis, ε_dis; a...) * dεII_dτII(dis, τ_dis; a...) ≈ 1 rtol = 1.0e-8
    end

    @testset "composite rheology" begin
        c = CompositeRheology(law, ConstantElasticity())
        η_melt = compute_τII(melt, ε; T) / (2ε)
        @test compute_viscosity_εII(CompositeRheology(law), ε, args) ≈ η_melt * ηr rtol = 1.0e-10
        @test isfinite(compute_τII(c, ε, (; args..., τII_old = 0.0, dt = 1.0)))
    end

    @testset "arrays" begin
        ϕx = [0.0, 0.3, 0.5]
        E = zeros(3)
        compute_εII!(E, law, fill(τ, 3); T, ϕ_x = ϕx, ϕ_gas)
        η_melt = compute_τII(melt, ε; T) / (2ε)
        @test E ≈ τ ./ (2η_melt .* (1 .- ϕx ./ 0.6) .^ -2.5 ./ (1 .- ϕ_gas ./ (1 .- ϕx))) rtol = 1.0e-12
        S = zeros(3)
        compute_τII!(S, law, E; T, ϕ_x = ϕx, ϕ_gas)
        @test S ≈ fill(τ, 3) rtol = 1.0e-10
    end

    @testset "nondimensional and Float32" begin
        CD = GEO_units()
        lin = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = ER, bubbles = IZ)
        nd = nondimensionalize(lin, CD)
        @test nd isa Suspension
        @test nd.crystals === ER
        ε_nd = nondimensionalize(ε / s, CD)
        τ_nd = compute_τII(nd, ε_nd; ϕ_x, ϕ_gas)
        @test ustrip(dimensionalize(τ_nd, Pa, CD)) ≈ compute_τII(lin, ε; ϕ_x, ϕ_gas) rtol = 1.0e-10
        nd32 = convert_precision(Float32, nd)
        @test nd32.crystals isa Roscoe1952_Crystals{Float32}
        τ32 = compute_τII(nd32, Float32(ε_nd); ϕ_x = Float32(ϕ_x), ϕ_gas = Float32(ϕ_gas))
        @test τ32 isa Float32
        @test τ32 ≈ τ_nd rtol = 1.0e-5
    end

    @testset "capillary-number dependent bubbles" begin
        rv = compute_relative_viscosity
        LM = Mader2013_Bubbles()
        slope(f, ϕ, Ca) = GeoParams.MaterialParameters.ConstitutiveRelationships.relative_viscosity_and_slope(f, ϕ, Ca)[2]
        # dilute limit: Llewellin et al. (2002, eq. 11) with b = 1
        dilute(ϕ, Ca) = 1 + ϕ * (1 - 12 / 5 * Ca^2) / (1 + 36 / 25 * Ca^2)

        @test LM.r.val == 1.0e-4
        @test LM.Γ.val == 0.3
        for Ca in (0.0, 0.3, 1.0, 10.0)
            @test rv(LM, 1.0e-6, Ca) ≈ dilute(1.0e-6, Ca) rtol = 1.0e-10
        end
        let f = LM
            @test rv(f, 0.5, 0) ≈ 2 rtol = 1.0e-14
            @test rv(f, 0.5, 1.0e8) ≈ 0.5^(5 / 3) rtol = 1.0e-10
            @test rv(f, 0, 3.0) ≈ 1 rtol = 1.0e-14
            @test isnan(rv(f, -0.1, 1.0))
            @test isnan(rv(f, 1.1, 1.0))
            @test_throws "depends on the strain rate" rv(f, 0.5)
            # d ln η_r / d ln Ca against central differences
            for Ca in (0.05, 0.4, 0.9, 5.0), ϕ in (0.2, 0.6)
                h = 1.0e-6
                fd = (log(rv(f, ϕ, Ca * exp(h))) - log(rv(f, ϕ, Ca * exp(-h)))) / 2h
                @test slope(f, ϕ, Ca) ≈ fd rtol = 1.0e-6
            end
        end
        η_m, ϕ_xs, ϕ_g = 1.0e5, 0.2, 0.4
        melt = LinearViscous(η = η_m * Pa * s)
        r, Γ = 1.0e-4, 0.3
        let f = LM
            law = Suspension(melt; crystals = ER, bubbles = f)
            a = (; ϕ_x = ϕ_xs, ϕ_gas = ϕ_g)
            ηrx = rv(ER, ϕ_xs)
            ϕ_b = ϕ_g / (1 - ϕ_xs)
            @test isbits(law)
            for ε in (1.0e-5, 1.0e-2, 1.0, 1.0e2)
                # bubbly melt sheared at √(η_r,x/(1 − ϕ_x)) ε̇ (Chateau et al. 2008): Ca = r τ / Γ
                Ca = r * 2 * η_m * sqrt(ηrx / (1 - ϕ_xs)) * ε / Γ
                τ_ε = compute_τII(law, ε; a...)
                @test τ_ε ≈ 2 * η_m * ηrx * rv(f, ϕ_b, Ca) * ε rtol = 1.0e-12
                @test compute_εII(law, τ_ε; a...) ≈ ε rtol = 1.0e-10
                h = 1.0e-6 * ε
                fd = (compute_τII(law, ε + h; a...) - compute_τII(law, ε - h; a...)) / 2h
                @test dτII_dεII(law, ε; a...) ≈ fd rtol = 1.0e-6
                @test dεII_dτII(law, τ_ε; a...) * dτII_dεII(law, ε; a...) ≈ 1 rtol = 1.0e-10
            end
            @test compute_τII(law, 0.0; a...) == 0
            @test compute_εII(law, 0.0; a...) == 0
            @test dτII_dεII(law, 0.0; a...) ≈ 2 * η_m * ηrx / (1 - ϕ_b) rtol = 1.0e-12
            @test isnan(compute_εII(law, τ; ϕ_x = ϕ_xs, ϕ_gas = 1.2))
            @test_throws "depends on the strain rate" rv(law; a...)

            # nonlinear melt
            dis = Suspension(SetDislocationCreep(GeoParams.Dislocation.wet_olivine_Mei_2000b); crystals = ER, bubbles = f)
            ad = (; T = 1473.0, P = 300.0e6, f = 300.0e6, a...)
            @test compute_τII(dis, compute_εII(dis, τ; ad...); ad...) ≈ τ rtol = 1.0e-10

            # arrays and composite rheology
            εs = [1.0e-3, 1.0e-1, 10.0]
            S = zeros(3)
            compute_τII!(S, law, εs; ϕ_x = [0.0, 0.2, 0.4], ϕ_gas = ϕ_g)
            @test S[2] ≈ compute_τII(law, εs[2]; a...) rtol = 1.0e-14
            E = zeros(3)
            compute_εII!(E, law, S; ϕ_x = [0.0, 0.2, 0.4], ϕ_gas = ϕ_g)
            @test E ≈ εs rtol = 1.0e-10
            c = CompositeRheology(law)
            @test compute_τII(c, 1.0, a) ≈ compute_τII(law, 1.0; a...) rtol = 1.0e-8
            @test compute_εII(c, τ, a) ≈ compute_εII(law, τ; a...) rtol = 1.0e-8

            # nondimensional and Float32
            CD = GEO_units()
            nd = nondimensionalize(law, CD)
            ε_nd = nondimensionalize(1.0 / s, CD)
            τ_nd = compute_τII(nd, ε_nd; a...)
            @test ustrip(dimensionalize(τ_nd, Pa, CD)) ≈ compute_τII(law, 1.0; a...) rtol = 1.0e-10
            nd32 = convert_precision(Float32, nd)
            a32 = (; ϕ_x = Float32(ϕ_xs), ϕ_gas = Float32(ϕ_g))
            τ32 = compute_τII(nd32, Float32(ε_nd); a32...)
            @test τ32 isa Float32
            @test τ32 ≈ τ_nd rtol = 1.0e-5
            ε32 = compute_εII(nd32, τ32; a32...)
            @test ε32 isa Float32
            @test ε32 ≈ ε_nd rtol = 1.0e-4
        end
    end

    @testset "Truby et al. (2015) three-phase suspension" begin
        # sample 3P-14 (Table 1): ϕ_p = 0.272, whole-magma gas fraction ϕ*_b = 0.098, η_* = 235 Pa s, μ = 61.7 Pa s,
        # with the Maron–Pierce fit ϕ_m = 0.593 to their bubble-free suspensions
        MP = Suspension(LinearViscous(η = 61.7Pa * s); crystals = Roscoe1952_Crystals(ϕ_max = 0.593, n = 2), bubbles = IZ)
        @test compute_relative_viscosity(MP; ϕ_x = 0.272, ϕ_gas = 0.098) ≈ 235 / 61.7 rtol = 0.05
    end

    @testset "Mueller et al. (2010) maximum packing" begin
        f = Mueller2010_Crystals(aspect_ratio = 7.25)
        @test f isa Roscoe1952_Crystals
        @test f.n == 2
        # ϕ_m that Vona et al. (2011, Table 1) compute with eq. 5.1
        @test f.ϕ_max ≈ 0.3741 rtol = 1.0e-3
        @test Mueller2010_Crystals(aspect_ratio = 5.57).ϕ_max ≈ 0.416 rtol = 1.0e-3
        # Maron–Pierce fits of Mueller et al. (2010, Table 3), to which eq. 5.1 is a regression
        for (rp, ϕm) in ((1, 0.633), (1.75, 0.539), (4.69, 0.433), (9.17, 0.339))
            @test Mueller2010_Crystals(aspect_ratio = rp).ϕ_max ≈ ϕm rtol = 0.06
        end
    end

    @testset "Vona et al. (2011) shear-thinning crystals" begin
        rv = compute_relative_viscosity
        V = Vona2011_Crystals(aspect_ratio = 7.25)
        slope(f, ϕ, x) = GeoParams.MaterialParameters.ConstitutiveRelationships.relative_viscosity_and_slope(f, ϕ, x)[2]
        @test V.ϕ_max == Mueller2010_Crystals(aspect_ratio = 7.25).ϕ_max
        @test V.a == 0.06
        # sample SGP6 (Table 1): ϕ = 1 - 0.728, apparent viscosity at shear rates 0.02 and 0.14 1/s, melt 10^2.54 Pa s
        @test rv(V, 0.272, 0.02) ≈ 6058 / 10^2.54 rtol = 0.01
        @test rv(V, 0.272, 0.14) ≈ 5180 / 10^2.54 rtol = 0.03
        # consistency at 1/s is Maron–Pierce, flow index n = 1 + 2a log10(1 - ϕ/ϕ_m) (eq. 20)
        @test rv(V, 0.2, 1.0) ≈ rv(Mueller2010_Crystals(aspect_ratio = 7.25), 0.2) rtol = 1.0e-14
        @test slope(V, 0.2, 3.0) ≈ 0.12 * log10(1 - 0.2 / V.ϕ_max) rtol = 1.0e-14
        h = 1.0e-6
        @test slope(V, 0.2, 3.0) ≈ (log(rv(V, 0.2, 3exp(h))) - log(rv(V, 0.2, 3exp(-h)))) / 2h rtol = 1.0e-8
        @test rv(V, 0, 0.1) == 1
        @test rv(V, V.ϕ_max, 0.1) == Inf
        @test isnan(rv(V, -0.1, 1.0))
        @test isnan(rv(V, 0.4, 1.0))
        @test_throws "depends on the strain rate" rv(V, 0.2)

        melt = GiordanoMeltViscosity()
        law = Suspension(melt; crystals = V)
        both = Suspension(melt; crystals = V, bubbles = Mader2013_Bubbles())
        a = (; T = 1400.0, ϕ_x = 0.2, ϕ_gas = 0.1)
        @test isbits(law)
        @test_throws "depends on the strain rate" rv(law; a...)
        @test_throws "rate-dependent bubbles must depend on the capillary number" Suspension(melt; bubbles = V)
        for ε in (1.0e-6, 1.0e-2, 1.0)
            # η_r,x is evaluated at the shear rate 2ε̇ of the suspension
            τ_ε = compute_τII(law, ε; a...)
            @test τ_ε ≈ compute_τII(melt, rv(V, 0.2, 2ε) * ε; a...) rtol = 1.0e-12
            for l in (law, both)
                τ_l = compute_τII(l, ε; a...)
                @test compute_εII(l, τ_l; a...) ≈ ε rtol = 1.0e-10
                h = 1.0e-6 * ε
                fd = (compute_τII(l, ε + h; a...) - compute_τII(l, ε - h; a...)) / 2h
                @test dτII_dεII(l, ε; a...) ≈ fd rtol = 1.0e-6
                @test dεII_dτII(l, τ_l; a...) * dτII_dεII(l, ε; a...) ≈ 1 rtol = 1.0e-10
            end
        end
        @test compute_τII(law, 0.0; a...) == 0
        @test compute_εII(law, 0.0; a...) == 0

        # nondimensional and Float32
        lin = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = V, bubbles = Mader2013_Bubbles())
        al = (; ϕ_x = 0.2, ϕ_gas = 0.1)
        CD = GEO_units()
        nd = nondimensionalize(lin, CD)
        ε_nd = nondimensionalize(0.1 / s, CD)
        τ_nd = compute_τII(nd, ε_nd; al...)
        @test ustrip(dimensionalize(τ_nd, Pa, CD)) ≈ compute_τII(lin, 0.1; al...) rtol = 1.0e-10
        nd32 = convert_precision(Float32, nd)
        @test nd32.crystals isa Vona2011_Crystals{Float32}
        a32 = (; ϕ_x = 0.2f0, ϕ_gas = 0.1f0)
        τ32 = compute_τII(nd32, Float32(ε_nd); a32...)
        @test τ32 isa Float32
        @test τ32 ≈ τ_nd rtol = 1.0e-5
        ε32 = compute_εII(nd32, τ32; a32...)
        @test ε32 isa Float32
        @test ε32 ≈ ε_nd rtol = 1.0e-4
    end

    @testset "negative stress, rate-dependent inverse" begin
        sus = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = Vona2011_Crystals(), bubbles = Mader2013_Bubbles())
        a = (; ϕ_x = 0.2, ϕ_gas = 0.3)
        @test compute_εII(sus, -1.0e4; a...) ≈ -compute_εII(sus, 1.0e4; a...) rtol = 1.0e-12
        # τ(ε̇) is odd, so compute_τII and compute_εII stay inverses for negative strain rates
        for ε in (1.0e-3, 1.0)
            @test compute_τII(sus, -ε; a...) ≈ -compute_τII(sus, ε; a...) rtol = 1.0e-12
            @test compute_εII(sus, compute_τII(sus, -ε; a...); a...) ≈ -ε rtol = 1.0e-10
        end
    end

    @testset "Vona et al. (2011) at zero shear rate" begin
        V = Vona2011_Crystals()
        rv = compute_relative_viscosity
        # η_r is held below |γ̇| = 1e-30 γ̇0, with the same value in Float32 and Float64
        @test rv(V, 0.2, 0.0) == rv(V, 0.2, 1.0e-40) == rv(V, 0.2, 1.0e-30)
        @test rv(V, 0.2f0, 0.0f0) ≈ rv(V, 0.2, 0.0) rtol = 1.0e-5
        sus = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = V)
        a = (; ϕ_x = 0.2, ϕ_gas = 0.0)
        @test dτII_dεII(sus, 0.0; a...) ≈ 2 * 1.0e5 * rv(V, 0.2, 0.0) rtol = 1.0e-12
    end

    @testset "dual numbers at the ends of the range" begin
        rv = compute_relative_viscosity
        # the range check uses the value of ϕ, not its derivative
        for (f, args) in ((Roscoe1952_Crystals(), ()), (IZ, ()), (Vona2011_Crystals(), (1.0,)), (Mader2013_Bubbles(), (0.5,)))
            @test rv(f, ForwardDiff.Dual(0.0, -1.0), args...).value == 1
            left = ForwardDiff.derivative(x -> rv(f, -x, args...), 0.0)
            @test left ≈ -ForwardDiff.derivative(x -> rv(f, x, args...), 0.0) rtol = 1.0e-14
            @test isfinite(left)
        end
        @test rv(nothing, ForwardDiff.Dual(1.0, 1.0)) == 1
        # strain rate at zero stress, where the rate-dependent inverse is explicit
        a = (; ϕ_x = 0.2, ϕ_gas = 0.1)
        for (crystals, bubbles) in ((nothing, Mader2013_Bubbles()), (Vona2011_Crystals(), nothing), (Vona2011_Crystals(), Mader2013_Bubbles()))
            sus = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals, bubbles)
            @test ForwardDiff.derivative(t -> compute_εII(sus, t; a...), 0.0) ≈ dεII_dτII(sus, 0.0; a...) rtol = 1.0e-12
        end
    end

    @testset "no flow at maximum packing" begin
        # as for relative viscosities that do not depend on the strain rate
        V = Vona2011_Crystals()
        for bubbles in (nothing, IZ, Mader2013_Bubbles()), t in (-1.0e5, 0.0, 1.0e5)
            sus = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = V, bubbles)
            @test iszero(compute_εII(sus, t; ϕ_x = V.ϕ_max, ϕ_gas = 0.1))
        end
        sus = Suspension(LinearViscous(η = 1.0e5Pa * s); bubbles = Mader2013_Bubbles())
        @test iszero(compute_εII(sus, 1.0e5; ϕ_x = 0.0, ϕ_gas = 1.0))
    end

    @testset "derivatives at maximum packing" begin
        ER, V, LM = Roscoe1952_Crystals(), Vona2011_Crystals(), Mader2013_Bubbles()
        D = ForwardDiff.derivative
        lin = LinearViscous(η = 1.0e5Pa * s)
        for (crystals, bubbles, ϕ_x, ϕ_gas) in (
                    (ER, nothing, ER.ϕ_max, 0.0), (ER, IZ, ER.ϕ_max, 0.1), (nothing, IZ, 0.0, 1.0),
                    (V, nothing, V.ϕ_max, 0.0), (V, IZ, V.ϕ_max, 0.1), (nothing, LM, 0.0, 1.0),
                    (ER, LM, ER.ϕ_max, 0.1), (V, LM, V.ϕ_max, 0.1),
                ), t in (-1.0e5, 0.0, 1.0e5)
            sus = Suspension(lin; crystals, bubbles)
            @test iszero(compute_εII(sus, t; ϕ_x, ϕ_gas))
            @test iszero(dεII_dτII(sus, t; ϕ_x, ϕ_gas))
            @test iszero(D(τ -> compute_εII(sus, τ; ϕ_x, ϕ_gas), t))
            # the fluidity 1 / η_r leaves zero with slope -1 for bubbles and slope 0 for crystals
            ε_law = compute_εII(lin, t)
            @test D(ϕ -> compute_εII(sus, t; ϕ_x, ϕ_gas = ϕ), ϕ_gas) == (isnothing(crystals) ? -ε_law : 0)
            isnothing(crystals) || @test iszero(D(ϕ -> compute_εII(sus, t; ϕ_x = ϕ, ϕ_gas), ϕ_x))
        end
    end

    @testset "inference and allocations of the rate-dependent inverse" begin
        sus = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = Vona2011_Crystals(), bubbles = Mader2013_Bubbles())
        call(f::F, sus, t, ϕ_x) where {F} = f(sus, t; ϕ_x, ϕ_gas = 0.1)
        allocated(f::F, sus, t, ϕ_x) where {F} = @allocated f(sus, t; ϕ_x, ϕ_gas = 0.1)
        dual = ForwardDiff.Dual
        for f in (compute_εII, dεII_dτII), (t, ϕ_x) in ((1.0e5, 0.2), (dual(1.0e5, 1.0), 0.2), (1.0e5, dual(0.2, 1.0)), (0.1MPa, 0.2))
            @test call(f, sus, t, ϕ_x) == @inferred call(f, sus, t, ϕ_x)
            allocated(f, sus, t, ϕ_x)
            @test allocated(f, sus, t, ϕ_x) == 0
        end
    end

    @testset "rate-dependent inverse where the stress is nearly stationary" begin
        lin = LinearViscous(η = 1.0e5Pa * s)
        # Largest error of the stress at the returned strain rate, in units of eps
        function largest_error(law, ::Type{Tc}, ϕ_x, ϕ_gas) where {Tc}
            a = (; ϕ_x = Tc(ϕ_x), ϕ_gas = Tc(ϕ_gas))
            return maximum(range(-3, 3, length = 20001)) do lnε
                t = compute_τII(law, exp10(Tc(lnε)); a...)
                abs(compute_τII(law, compute_εII(law, t; a...); a...) / t - 1) / eps(Tc)
            end
        end
        # just below the gas fraction 1 - 9^(-3/8) = 0.5613, above which the stress decreases at some strain rates
        M = Suspension(lin; bubbles = Mader2013_Bubbles())
        for Tc in (Float32, Float64), ϕ_gas in (0.5, 0.56, 0.561, 0.5612)
            @test largest_error(M, Tc, 0.0, ϕ_gas) < 100
        end
        # flow index 1 + 2a log10(1 - ϕ_x / ϕ_max) down to 0.01
        crystals = Vona2011_Crystals(a = 0.3)
        for Tc in (Float32, Float64), n in (0.5, 0.1, 0.011)
            @test largest_error(Suspension(lin; crystals), Tc, crystals.ϕ_max * (1 - exp10((n - 1) / 0.6)), 0.0) < 100
        end
    end

    @testset "rate-dependent inverse with units" begin
        sus = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = Vona2011_Crystals(), bubbles = Mader2013_Bubbles())
        a = (; ϕ_x = 0.2, ϕ_gas = 0.1)
        for t in (-1.0e5, 0.0, 1.0e5)
            @test compute_εII(sus, t * Pa; a...) ≈ compute_εII(sus, t; a...) / s rtol = 1.0e-12
            @test dεII_dτII(sus, t * Pa; a...) ≈ dεII_dτII(sus, t; a...) / (Pa * s) rtol = 1.0e-12
        end
        # strain rates are in 1/s for a stress in any unit, and a melt law without that dimension keeps its own
        for sus in (sus, Suspension(sus.law; bubbles = IZ))
            @test unit(compute_εII(sus, 0.1MPa; a...)) == s^-1
            @test unit(compute_εII(sus, 0.0MPa; a...)) == s^-1
            @test unit(dεII_dτII(sus, 0.1MPa; a...)) == Pa^-1 * s^-1
            @test compute_εII(sus, 0.1MPa; a...) ≈ compute_εII(sus, 1.0e5; a...) / s rtol = 1.0e-12
        end
        @test unit(compute_εII(Suspension(PowerlawViscous()), 100MPa; a...)) == unit(compute_εII(PowerlawViscous(), 100MPa))
    end

    @testset "invalid parameters" begin
        @test_throws "aspect_ratio must be at least 1" Mueller2010_Crystals(aspect_ratio = 0.5)
        @test_throws "aspect_ratio must be at least 1" Vona2011_Crystals(aspect_ratio = 0.5)
        @test_throws "a must be non-negative" Vona2011_Crystals(a = -0.1)
        @test_throws "ϕ_max must lie in (0, 1]" Roscoe1952_Crystals(ϕ_max = 0)
        @test_throws "ϕ_max must lie in (0, 1]" Roscoe1952_Crystals(ϕ_max = 1.2)
        @test_throws "n must be positive" Roscoe1952_Crystals(n = 0)
        @test_throws "n must be positive and finite" Roscoe1952_Crystals(n = Inf)
        @test_throws "a must be non-negative and finite" Vona2011_Crystals(a = Inf)
        @test_throws "shear rate γ̇0 must be positive" Vona2011_Crystals(0.5, 0.06, 0.0 / s)
        @test_throws "r must be positive and finite" Mader2013_Bubbles(r = Inf * m)
        @test_throws "must be relative viscosities or nothing" Suspension(melt; crystals = 0.6)
        @test_throws "crystals cannot depend on the capillary number" Suspension(melt; crystals = Mader2013_Bubbles())
        # fractions are checked even without crystals or bubbles
        @test isnan(compute_relative_viscosity(Suspension(melt; crystals = Roscoe1952_Crystals()); ϕ_x = 0.5, ϕ_gas = 0.9))
        @test isnan(compute_relative_viscosity(Suspension(melt; bubbles = IshiiZuber1979_Bubbles()); ϕ_x = -0.1, ϕ_gas = 0.1))
        @test_throws "bubble radius r must be positive" Mader2013_Bubbles(r = 0m)
        @test_throws "surface tension Γ must be positive" Mader2013_Bubbles(Γ = -1J / m^2)
    end

    @testset "boundaries of the accepted parameters" begin
        below, above = prevfloat, nextfloat
        packing, exponent = "ϕ_max must lie in (0, 1]", "n must be positive and finite"
        @test Roscoe1952_Crystals().ϕ_max < 1
        for F in (Float16, Float32, Float64)
            Roscoe = Roscoe1952_Crystals{F}
            for ϕ_max in (above(zero(F)), below(one(F)), one(F))
                @test Roscoe(ϕ_max, 2).ϕ_max === Roscoe1952_Crystals(ϕ_max, F(2)).ϕ_max === ϕ_max
            end
            for ϕ_max in (below(zero(F)), zero(F), above(one(F)), F(NaN))
                @test_throws packing Roscoe(ϕ_max, 2)
                @test_throws packing Roscoe1952_Crystals(ϕ_max, F(2))
            end
            for n in (above(zero(F)), floatmax(F))
                @test Roscoe(0.5, n).n === Roscoe1952_Crystals(F(0.5), n).n === n
            end
            for n in (below(zero(F)), zero(F), F(Inf), F(NaN))
                @test_throws exponent Roscoe(0.5, n)
                @test_throws exponent Roscoe1952_Crystals(F(0.5), n)
            end
        end

        for f in (Mueller2010_Crystals, Vona2011_Crystals)
            @test f(aspect_ratio = 1.0).ϕ_max == 2 / (0.321 + 3.02)
            for aspect_ratio in (above(1.0), 1.0e6, floatmax(Float32), floatmax())
                @test 0 < f(; aspect_ratio).ϕ_max < 0.6
            end
            for aspect_ratio in (below(1.0), Inf, NaN)
                @test_throws "aspect_ratio must be at least 1 and finite" f(; aspect_ratio)
            end
        end

        for x in (above(0.0), floatmax())
            @test Mader2013_Bubbles(r = x * m).r.val == x
            @test Mader2013_Bubbles(Γ = x * J / m^2).Γ.val == x
            @test Vona2011_Crystals(0.5, 0.06, x / s).γ̇0.val == x
        end
        for x in (below(0.0), 0.0, Inf, NaN)
            @test_throws "bubble radius r must be positive and finite" Mader2013_Bubbles(r = x * m)
            @test_throws "surface tension Γ must be positive and finite" Mader2013_Bubbles(Γ = x * J / m^2)
            @test_throws "shear rate γ̇0 must be positive and finite" Vona2011_Crystals(0.5, 0.06, x / s)
        end

        for ϕ_max in (above(0.0), below(1.0), 1.0)
            @test Vona2011_Crystals(ϕ_max, 0.06, 1 / s).ϕ_max == ϕ_max
        end
        for ϕ_max in (below(0.0), 0.0, above(1.0), NaN)
            @test_throws packing Vona2011_Crystals(ϕ_max, 0.06, 1 / s)
        end
        for a in (0.0, above(0.0), floatmax())
            @test Vona2011_Crystals(; a).a == a
        end
        for a in (below(0.0), Inf, NaN)
            @test_throws "a must be non-negative and finite" Vona2011_Crystals(; a)
        end

        # every relative viscosity but bubble laws for crystals, and shear-rate laws for bubbles
        lin = LinearViscous(η = 1.0e5Pa * s)
        laws = (nothing, Roscoe1952_Crystals(), IZ, Mader2013_Bubbles(), Vona2011_Crystals())
        for crystals in laws, bubbles in laws
            if crystals isa Mader2013_Bubbles
                @test_throws "crystals cannot depend on the capillary number" Suspension(lin; crystals, bubbles)
            elseif bubbles isa Vona2011_Crystals
                @test_throws "rate-dependent bubbles must depend on the capillary number" Suspension(lin; crystals, bubbles)
            else
                @test Suspension(lin; crystals, bubbles) isa Suspension
            end
        end
        for f in (0.6, lin, Roscoe1952_Crystals)
            @test_throws "must be relative viscosities or nothing" Suspension(lin; crystals = f)
            @test_throws "must be relative viscosities or nothing" Suspension(lin; bubbles = f)
        end
    end

    @testset "NaN outside the range of the volume fraction" begin
        CR = GeoParams.MaterialParameters.ConstitutiveRelationships
        RC, V = Roscoe1952_Crystals(ϕ_max = 0.6), Vona2011_Crystals()
        for (f, ϕ_max) in ((nothing, 1.0), (RC, 0.6), (IZ, 1.0), (Mader2013_Bubbles(), 1.0), (V, V.ϕ_max)), Tc in (Float32, Float64)
            top = Tc(ϕ_max)
            for ϕ in (zero(Tc), nextfloat(zero(Tc)), prevfloat(top), top)
                ηr, _ = CR.relative_viscosity_and_slope(f, ϕ, one(Tc))
                @test ηr isa Tc
                @test ηr >= 1
                @test isinf(ηr) == (ϕ == top && !isnothing(f))
                @test 0 <= CR.relative_fluidity(f, ϕ) <= 1
            end
            for ϕ in (prevfloat(zero(Tc)), nextfloat(top), Tc(NaN))
                @test isnan(first(CR.relative_viscosity_and_slope(f, ϕ, one(Tc))))
                @test isnan(CR.relative_fluidity(f, ϕ))
            end
        end

        # bubbles fill the fraction ϕ_gas / (1 - ϕ_x), so ϕ_gas may reach ϕ_max (1 - ϕ_x), and 4 eps() more for ϕ_max = 1
        lin = LinearViscous(η = 1.0e5Pa * s)
        LM = Mader2013_Bubbles()
        for crystals in (nothing, RC, V), (bubbles, gas_max) in ((nothing, 0.75 + 4 * eps()), (IZ, 0.75 + 4 * eps()), (LM, 0.75 + 4 * eps()), (Roscoe1952_Crystals(ϕ_max = 0.5), 0.375))
            law = Suspension(lin; crystals, bubbles)
            constant = !(crystals === V || bubbles === LM)
            packing = isnothing(crystals) ? 1.0 : crystals.ϕ_max
            for (ϕ_x, ϕ_gas) in ((0.25, 0.0), (0.25, prevfloat(gas_max)), (0.25, gas_max), (0.0, 0.0), (prevfloat(packing), 0.0))
                constant || ϕ_gas == 0 || ϕ_gas == gas_max || continue
                @test 0 <= compute_εII(law, 1.0e5; ϕ_x, ϕ_gas) <= compute_εII(lin, 1.0e5)
                @test !isnan(dεII_dτII(law, 1.0e5; ϕ_x, ϕ_gas))
            end
            for (ϕ_x, ϕ_gas) in (
                    (0.25, prevfloat(0.0)), (0.25, nextfloat(gas_max)), (prevfloat(0.0), 0.0), (nextfloat(packing), 0.0),
                    (1.0, 0.1), (1.0, nextfloat(4 * eps())), (1.0, -0.1),
                )
                constant && @test isnan(compute_relative_viscosity(law; ϕ_x, ϕ_gas))
                @test isnan(compute_τII(law, 1.0; ϕ_x, ϕ_gas))
                for t in (0.0, 1.0e5)
                    @test isnan(compute_εII(law, t; ϕ_x, ϕ_gas))
                    @test isnan(dεII_dτII(law, t; ϕ_x, ϕ_gas))
                end
            end
        end

        # crystals with maximum packing 1 and no melt: ϕ_b is 0 without gas, 1 up to 4 eps() and NaN or infinite beyond
        rv(law, ϕ_gas) = CR.relative_viscosity_and_slope(law, 1.0, 1.0, ϕ_gas, false)[1]
        for crystals in (Roscoe1952_Crystals(ϕ_max = 1), Vona2011_Crystals(1, 0.06, 1 / s)), (bubbles, gas_max) in ((nothing, 4 * eps()), (IZ, 4 * eps()), (LM, 4 * eps()), (Roscoe1952_Crystals(ϕ_max = 0.5), 0.0))
            law = Suspension(lin; crystals, bubbles)
            for ϕ_gas in (0.0, gas_max), t in (-1.0e5, 0.0, 1.0e5)
                @test rv(law, ϕ_gas) == Inf
                @test iszero(compute_εII(law, t; ϕ_x = 1.0, ϕ_gas))
                @test iszero(dεII_dτII(law, t; ϕ_x = 1.0, ϕ_gas))
            end
            for ϕ_gas in (prevfloat(0.0), nextfloat(gas_max)), t in (-1.0e5, 0.0, 1.0e5)
                @test isnan(rv(law, ϕ_gas))
                @test isnan(compute_εII(law, t; ϕ_x = 1.0, ϕ_gas))
                @test isnan(dεII_dτII(law, t; ϕ_x = 1.0, ϕ_gas))
            end
        end
    end
end

@testset "Suspension: strain rate where Newton steps leave the floating-point range" begin
    law = Suspension(LinearViscous(η = 1.0e5Pa * s); crystals = Vona2011_Crystals(0.4, 0.06, 1.0 / s), bubbles = Mader2013_Bubbles())
    # the stress decreases with strain rate over part of this range
    args = (; ϕ_x = 0.1, ϕ_gas = 0.63)
    for ε in (0.1521552, exp10.(-6:0.25:3)...)
        τ = compute_τII(law, ε; args...)
        @test compute_τII(law, @inferred(compute_εII(law, τ; args...)); args...) ≈ τ rtol = 1.0e-8
        τ32 = Float32(τ)
        ε32 = @inferred compute_εII(law, τ32; args...)
        @test ε32 isa Float32
        @test compute_τII(law, ε32; args...) ≈ τ32 rtol = 1.0e-4
    end
    τ = compute_τII(law, 0.1521552; args...)
    ε = compute_εII(law, τ; args...)
    @test ForwardDiff.derivative(τ -> compute_εII(law, τ; args...), τ) ≈ dεII_dτII(law, τ; args...)
    @test 1 / dεII_dτII(law, τ; args...) ≈ dτII_dεII(law, ε; args...)
    # no strain rate exists for a stress that is not a number
    @test isnan(compute_εII(law, NaN; args...))
    @test isnan(compute_εII(law, Inf; args...))
end

@testset "Suspension: exception to zero strain rate at maximum packing" begin
    packed = Suspension(PowerlawViscous(; n = 2.0); crystals = Roscoe1952_Crystals(ϕ_max = 0.6))
    @test compute_εII(packed, 0.0; ϕ_x = 0.6, ϕ_gas = 0.0) == 0
    @test isnan(dεII_dτII(packed, 0.0; ϕ_x = 0.6, ϕ_gas = 0.0))
end

@testset "Suspension: fractions that sum to 1" begin
    laws = (nothing, IshiiZuber1979_Bubbles(), Mader2013_Bubbles())
    sus = map(bubbles -> Suspension(LinearViscous(η = 1.0e5Pa * s); bubbles), laws)
    f = GeoParams.MaterialParameters.ConstitutiveRelationships.bubble_fraction
    for F in (Float32, Float64), i in 0:1000
        ϕ_x, ϕ_gas = F(i) / 1000, F(1000 - i) / 1000
        ϕ = (; ϕ_x, ϕ_gas)
        @test compute_relative_viscosity(sus[1]; ϕ...) === one(F)
        @test compute_τII(sus[1], F(0.5); ϕ...) ≈ 1.0e5
        ε = map(a -> (@inferred compute_εII(a, F(1.0e5); ϕ...)), sus[2:3])
        i == 1000 && (@test all(ε .≈ 0.5); continue)
        # rounding below the limit leaves a small amount of melt, where the deformable bubbles have several strain rates
        ϕ_b, tol = f(ϕ_x, ϕ_gas), 4 * eps(F) / F(1 - i / 1000)
        @test 1 - tol <= ϕ_b <= 1
        @test 0 <= ε[1] <= tol && ε[2] >= 0
        ϕ_b == 1 && @test compute_relative_viscosity(sus[2]; ϕ...) == Inf && iszero(ε[1]) && iszero(ε[2])
    end
    @test compute_relative_viscosity(sus[2]; ϕ_x = 0.9, ϕ_gas = 0.1) == Inf
    @test compute_εII(sus[2], 1.0e5; ϕ_x = 0.9, ϕ_gas = 0.1) == 0
    for F in (Float32, Float64)
        @test f(F(0.5), F(0.5) + 4 * eps(F) / 2) == 1
        # beyond the allowance
        @test isnan(compute_relative_viscosity(sus[1]; ϕ_x = F(0.5), ϕ_gas = F(0.5) + 5 * eps(F)))
        @test isnan(compute_εII(sus[2], F(1); ϕ_x = one(F), ϕ_gas = 5 * eps(F)))
        @test f(one(F), 2 * eps(F)) == 1
        @test isnan(compute_εII(sus[2], F(1); ϕ_x = 1 + eps(F), ϕ_gas = zero(F)))
        @test isnan(compute_εII(sus[2], F(1); ϕ_x = zero(F), ϕ_gas = -eps(F)))
    end
    # the slope 1 / (1 - ϕ_x) at the limit
    @test f(0.9, 0.1) == 1 && 0.1 / (1 - 0.9) > 1
    @test ForwardDiff.derivative(ϕ -> f(0.9, ϕ), 0.1) ≈ 10
    @test ForwardDiff.derivative(ϕ -> f(ϕ, 0.1), 0.9) ≈ 10
end

@testset "Suspension: crystals without melt" begin
    for bubbles in (nothing, IshiiZuber1979_Bubbles(), Mader2013_Bubbles()), F in (Float32, Float64)
        sus = Suspension(LinearViscous(); crystals = Roscoe1952_Crystals(ϕ_max = 1), bubbles)
        for t in F.((-1.0e5, 0.0, 1.0e5))
            @test iszero(@inferred compute_εII(sus, t; ϕ_x = one(F), ϕ_gas = zero(F)))
            @test iszero(dεII_dτII(sus, t; ϕ_x = one(F), ϕ_gas = zero(F)))
            @test iszero(ForwardDiff.derivative(ϕ_x -> compute_εII(sus, t; ϕ_x, ϕ_gas = zero(F)), one(F)))
        end
    end
    @test iszero(compute_εII(Suspension(LinearViscous(); crystals = Roscoe1952_Crystals(ϕ_max = 1)), 1.0e5; ϕ_x = 1, ϕ_gas = 0))
    # `nothing` has no maximum packing: the strain rate is that of the melt law
    for bubbles in (nothing, IshiiZuber1979_Bubbles(), Mader2013_Bubbles())
        ε = compute_εII(Suspension(LinearViscous(); bubbles), 1.0e5; ϕ_x = 1.0, ϕ_gas = 0.0)
        @test ε ≈ compute_εII(LinearViscous(), 1.0e5)
    end
    for melt in (LinearViscous(), PowerlawViscous(; n = 3)), bubbles in (nothing, IshiiZuber1979_Bubbles(), Mader2013_Bubbles()), F in (Float32, Float64)
        sus = Suspension(melt; bubbles)
        ϕ = (; ϕ_x = one(F), ϕ_gas = zero(F))
        for ε in F.((-1.0e-3, 0.0, 1.0e-3)), f in (compute_τII, dτII_dεII)
            @test isequal(@inferred(f(sus, ε; ϕ...)), f(melt, ε))
        end
        for τ in F.((0.0, 1.0e5)), f in (compute_εII, dεII_dτII)
            @test isequal(f(melt, τ), f(sus, τ; ϕ...)) || f(sus, τ; ϕ...) ≈ f(melt, τ)
        end
        @test iszero(ForwardDiff.derivative(ϕ_x -> compute_τII(sus, F(1.0e-3); ϕ_x, ϕ_gas = zero(F)), one(F)))
    end
end

@testset "Suspension: parameters out of range after conversion" begin
    @test_throws "ϕ_max must lie in (0, 1], got 0.0" Roscoe1952_Crystals{Float32}(1.0e-50, 2)
    @test_throws "n must be positive and finite, got Inf" Roscoe1952_Crystals{Float32}(0.5, 1.0e50)
    @test_throws "ϕ_max must lie in (0, 1], got 0.0" Roscoe1952_Crystals{Float32}(1.0e-50, 2.5)
    # the smallest positive number, and the ends of the range after rounding
    @test Roscoe1952_Crystals{Float32}(nextfloat(0.0f0), 2.5).ϕ_max === nextfloat(0.0f0)
    @test Roscoe1952_Crystals{Float32}(1 + 1.0e-9, 2.5).ϕ_max === 1.0f0
    @test_throws "ϕ_max must lie in (0, 1]" Roscoe1952_Crystals{Float32}(nextfloat(1.0f0), 2.5)
    for crystals in (Mueller2010_Crystals, Vona2011_Crystals), aspect_ratio in (Inf, NaN, 0.5)
        @test_throws "aspect_ratio must be at least 1 and finite" crystals(; aspect_ratio)
    end
    @test Roscoe1952_Crystals{Float32}(0.5, 2) === Roscoe1952_Crystals(0.5f0, 2.0f0)
    # integers join the precision of the other parameters
    @test_throws "n must be positive and finite" Roscoe1952_Crystals(Float16(0.5), 10^6)
    @test_throws "a must be non-negative and finite" Vona2011_Crystals(Float16(0.5), 10^6, Float16(1) / s)
end
