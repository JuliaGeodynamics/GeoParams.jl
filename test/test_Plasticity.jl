using Test
using GeoParams
using StaticArrays
using LaTeXStrings
import ForwardDiff

@testset "Plasticity.jl" begin

    # This tests the MaterialParameters structure
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 10km)
    @testset "DruckerPrager" begin
        # DruckerPrager ---------
        p = DruckerPrager()
        info = param_info(p)
        @test info.Equation === L"$F = \tau_{II} - \cos(ϕ)C - \sin(ϕ)(P-P_f); Q=\tau_{II} - \sin(Ψ)(P-P_f)$"
        @test sprint(show, p) == "Drucker-Prager plasticity with: C = 1.0e7 Pa, ϕ = 30.0ᵒ, Ψ = 0.0ᵒ"
        @test isbits(p)
        @test NumValue(p.ϕ) == 30
        @test isvolumetric(p) == false
        @test repr("text/plain", p) isa String

        p_nd = p
        p_nd = nondimensionalize(p_nd, CharUnits_GEO)
        @test p_nd.C.val ≈ 1


        # Compute with dimensional units
        τII = 20.0e6
        P = 1.0e6
        args = (P = P, τII = τII)
        args1 = (τII = τII, P = P)
        @test compute_yieldfunction(p, args) ≈ 1.0839745962155614e7            # no Pfluid
        @test compute_yieldfunction(p, args) ≈ compute_yieldfunction(p, args1) # different order


        # test cohesion perturbation
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 1.0)) ≈ 1.0839745962155614e7  # no perturbation
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 0.0)) == 1.95e7                # cohesion = 0.0
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 0.5)) ≈ 1.5169872981077807e7  # midway

        args_f = (P = P, τII = τII, Pf = 0.5e6)

        @test compute_yieldfunction(p, args_f) ≈ 1.1089745962155614e7    # with Pfluid

        # Test with arrays
        P_array = fill(1.0e6, 10)
        τII_array = fill(20.0e6, 10)
        F_array = similar(P_array)
        compute_yieldfunction!(F_array, p, (; P = P_array, τII = τII_array))
        @test F_array[1] ≈ 1.0839745962155614e7

        Pf_array = ones(10) * 0.5e6
        Ff_array = similar(P_array)
        compute_yieldfunction!(Ff_array, p, (; P = P_array, τII = τII_array, Pf = Pf_array))
        @test Ff_array[1] ≈ 1.1089745962155614e7

        # Check that it works if we give a phase array
        MatParam = (
            SetMaterialParams(; Name = "Mantle", Phase = 1, Plasticity = DruckerPrager()),
            SetMaterialParams(; Name = "Crust", Phase = 2, Plasticity = DruckerPrager(; ϕ = 10)),
            SetMaterialParams(;
                Name = "Crust", Phase = 3, HeatCapacity = ConstantHeatCapacity(; Cp = 1100J / kg / K)
            ),
        )

        # test computing material properties
        n = 100
        Phases = ones(Int64, n, n, n)
        Phases[:, :, 20:end] .= 2
        Phases[:, :, 60:end] .= 2

        τII = fill(10.0e6, size(Phases)...)
        P = fill(1.0e6, size(Phases)...)
        Pf = fill(0.5e6, size(Phases)...)
        F = zero(P)
        args = (P = P, τII = τII)
        compute_yieldfunction!(F, MatParam, Phases, args)    # computation routine w/out P (not used in most heat capacity formulations)
        @test maximum(F[1, 1, :]) ≈ 839745.962155614

        args_f = (P = P, τII = τII, Pf = Pf)
        args_f1 = (Pf = Pf, τII = τII, P = P)

        Ff = zero(P)
        compute_yieldfunction!(Ff, MatParam, Phases, args_f)    # computation routine w/out P (not used in most heat capacity formulations)
        @test maximum(Ff[1, 1, :]) ≈ 1.089745962155614e6

        # test if we provide phase ratios
        PhaseRatio = zeros(n, n, n, 3)
        for i in CartesianIndices(Phases)
            j = Phases[i]
            I = CartesianIndex(i, j)
            PhaseRatio[I] = 1.0
        end
        compute_yieldfunction!(F, MatParam, PhaseRatio, args)
        num_alloc = @allocated compute_yieldfunction!(F, MatParam, PhaseRatio, args)
        @test maximum(F[1, 1, :]) ≈ 839745.962155614
        @test num_alloc == 0

        # Test plastic potential derivatives
        ## 2D physical tensor flow direction
        τij = (1.0, 2.0, 3.0)
        fxx(τij) = 0.5 * τij[1] / second_invariant(τij)
        fyy(τij) = 0.5 * τij[2] / second_invariant(τij)
        fxy(τij) = τij[3] / second_invariant(τij)
        solution2D = [fxx(τij), fyy(τij), fxy(τij)]

        # using StaticArrays (SVector{3} dispatch of ∂Q∂τ)
        out1 = ∂Q∂τ(p, @SVector [1.0, 2.0, 3.0])
        @test out1 isa SVector && collect(out1) ≈ solution2D

        # using tuples
        τij_tuple = (1.0, 2.0, 3.0)
        out2 = ∂Q∂τ(p, τij_tuple)
        @test out2 == Tuple(solution2D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(p, τij_tuple)

        # must agree with the equivalent explicit 3D tensor flow direction
        out2_as_3D = ∂Q∂τ(p, (τij[1], τij[2], -τij[1] - τij[2], 0.0, 0.0, τij[3]))
        @test all(isapprox.(out2, (out2_as_3D[1], out2_as_3D[2], out2_as_3D[6])))

        ## 3D
        τij = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        gxx(τij) = 0.5 * τij[1] / second_invariant(τij)
        gyy(τij) = 0.5 * τij[2] / second_invariant(τij)
        gzz(τij) = 0.5 * τij[3] / second_invariant(τij)
        gyz(τij) = τij[4] / second_invariant(τij)
        gxz(τij) = τij[5] / second_invariant(τij)
        gxy(τij) = τij[6] / second_invariant(τij)
        solution3D = [gxx(τij), gyy(τij), gzz(τij), gyz(τij), gxz(τij), gxy(τij)]

        # using StaticArrays (SVector{6} dispatch of ∂Q∂τ)
        out3 = ∂Q∂τ(p, @SVector [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        @test out3 isa SVector && collect(out3) ≈ solution3D

        # using tuples
        τij_tuple = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        out4 = ∂Q∂τ(p, τij_tuple)
        @test out4 == Tuple(solution3D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(p, τij_tuple)

        # using AD
        Q = second_invariant # where second_invariant is a function
        ad4 = ∂Q∂τ(Q, τij_tuple)
        @test ad4 == Tuple(solution3D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(Q, τij_tuple)

        # -----------------------

        # composite rheology with plasticity
        η, G = 10, 1
        t_M = η / G
        εII = 1.0
        args = (;)
        pl2 = DruckerPrager(; C = η, ϕ = 0)                # plasticity
        c_pl = CompositeRheology(LinearViscous(; η = η * Pa * s), ConstantElasticity(; G = G * Pa), pl2) # linear VEP
        c_pl2 = CompositeRheology(ConstantElasticity(; G = G * Pa), pl2) # linear VEP

        # case where old stress is below yield & new stress is above
        args = (τII_old = 9.8001101017963, P = 0.0, τII = 9.8001101017963)
        F_old = compute_yieldfunction(c_pl.elements[3], args)

        #
        τ1, = local_iterations_εII(c_pl, εII, args; verbose = false, max_iter = 10)
        τ2, = compute_τII(c_pl, εII, args; verbose = false)
        @test τ1 == τ2

        args = merge(args, (τII = τ1,))
        F_check = compute_yieldfunction(c_pl.elements[3], args)
        @test abs(F_check) < 1.0e-12
    end

    @testset "DruckerPrager_regularised" begin

        # DruckerPrager_regularised ---------
        p = DruckerPrager_regularised()
        info = param_info(p)
        @test info.Equation === L"$F = \tau_{II} - \cos(ϕ)C - \sin(ϕ)(P-P_f) - 2\eta_{vp}\dot{\varepsilon}^{pl}_{II}; Q=\tau_{II} - \sin(Ψ)(P-P_f)$"
        @test sprint(show, p) == "Regularized Drucker-Prager plasticity with: C = 1.0e7 Pa, ϕ = 30.0ᵒ, Ψ = 0.0ᵒ, η_vp=1.0e20 Pa s"
        @test isbits(p)
        @test NumValue(p.ϕ) == 30
        @test isvolumetric(p) == false
        @test repr("text/plain", p) isa String


        p_nd = p
        p_nd = nondimensionalize(p_nd, CharUnits_GEO)

        @test p_nd.C.val ≈ 1

        # Compute with dimensional units
        τII = 20.0e6
        P = 1.0e6
        args = (P = P, τII = τII)
        args1 = (τII = τII, P = P)
        @test compute_yieldfunction(p, args) ≈ 1.0839745962155614e7            # no Pfluid
        @test compute_yieldfunction(p, args) ≈ compute_yieldfunction(p, args1) # different order

        # test cohesion perturbation
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 1.0)) ≈ 1.0839745962155614e7  # no perturbation
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 0.0)) == 1.95e7                # cohesion = 0.0
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 0.5)) ≈ 1.5169872981077807e7  #

        args_f = (P = P, τII = τII, Pf = 0.5e6)

        @test compute_yieldfunction(p, args_f) ≈ 1.1089745962155614e7    # with Pfluid

        # test with arrays
        P_array = fill(1.0e6, 10)
        τII_array = fill(20.0e6, 10)
        F_array = similar(P_array)
        compute_yieldfunction!(F_array, p, (; P = P_array, τII = τII_array))
        @test F_array[1] ≈ 1.0839745962155614e7

        Pf_array = ones(10) * 0.5e6
        Ff_array = similar(P_array)
        compute_yieldfunction!(Ff_array, p, (; P = P_array, τII = τII_array, Pf = Pf_array))
        @test Ff_array[1] ≈ 1.1089745962155614e7

        # Check that it works if we give a phase array
        MatParam = (
            SetMaterialParams(; Name = "Mantle", Phase = 1, Plasticity = DruckerPrager_regularised()),
            SetMaterialParams(; Name = "Crust", Phase = 2, Plasticity = DruckerPrager_regularised(; ϕ = 10)),
            SetMaterialParams(;
                Name = "Crust", Phase = 3, HeatCapacity = ConstantHeatCapacity(; Cp = 1100J / kg / K)
            ),
        )

        # test computing material properties
        n = 100
        Phases = ones(Int64, n, n, n)
        Phases[:, :, 20:end] .= 2
        Phases[:, :, 60:end] .= 2

        τII = fill(10.0e6, size(Phases)...)
        P = fill(1.0e6, size(Phases)...)
        Pf = fill(0.5e6, size(Phases)...)
        F = zero(P)
        args = (P = P, τII = τII)
        compute_yieldfunction!(F, MatParam, Phases, args)    # computation routine w/out P (not used in most heat capacity formulations)
        @test maximum(F[1, 1, :]) ≈ 839745.962155614

        args_f = (P = P, τII = τII, Pf = Pf)
        args_f1 = (Pf = Pf, τII = τII, P = P)

        Ff = zero(P)
        compute_yieldfunction!(Ff, MatParam, Phases, args_f)
        @test maximum(Ff[1, 1, :]) ≈ 1.089745962155614e6

        # test if we provide phase ratios
        PhaseRatio = zeros(n, n, n, 3)
        for i in CartesianIndices(Phases)
            j = Phases[i]
            I = CartesianIndex(i, j)
            PhaseRatio[I] = 1.0
        end
        compute_yieldfunction!(F, MatParam, PhaseRatio, args)
        num_alloc = @allocated compute_yieldfunction!(F, MatParam, PhaseRatio, args)
        @test maximum(F[1, 1, :]) ≈ 839745.962155614
        # @test num_alloc <= 32

        # Test plastic potential derivatives
        ## 2D physical tensor flow direction
        τij = (1.0, 2.0, 3.0)
        fxx(τij) = 0.5 * τij[1] / second_invariant(τij)
        fyy(τij) = 0.5 * τij[2] / second_invariant(τij)
        fxy(τij) = τij[3] / second_invariant(τij)
        solution2D = [fxx(τij), fyy(τij), fxy(τij)]

        # using StaticArrays (SVector{3} dispatch of ∂Q∂τ)
        out1 = ∂Q∂τ(p, @SVector [1.0, 2.0, 3.0])
        @test out1 isa SVector && collect(out1) ≈ solution2D

        # using tuples
        τij_tuple = (1.0, 2.0, 3.0)
        out2 = ∂Q∂τ(p, τij_tuple)
        @test out2 == Tuple(solution2D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(p, τij_tuple)

        # must agree with the equivalent explicit 3D tensor flow direction
        out2_as_3D = ∂Q∂τ(p, (τij[1], τij[2], -τij[1] - τij[2], 0.0, 0.0, τij[3]))
        @test all(isapprox.(out2, (out2_as_3D[1], out2_as_3D[2], out2_as_3D[6])))

        ## 3D
        τij = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        gxx(τij) = 0.5 * τij[1] / second_invariant(τij)
        gyy(τij) = 0.5 * τij[2] / second_invariant(τij)
        gzz(τij) = 0.5 * τij[3] / second_invariant(τij)
        gyz(τij) = τij[4] / second_invariant(τij)
        gxz(τij) = τij[5] / second_invariant(τij)
        gxy(τij) = τij[6] / second_invariant(τij)
        solution3D = [gxx(τij), gyy(τij), gzz(τij), gyz(τij), gxz(τij), gxy(τij)]

        # using StaticArrays (SVector{6} dispatch of ∂Q∂τ)
        out3 = ∂Q∂τ(p, @SVector [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        @test out3 isa SVector && collect(out3) ≈ solution3D

        # using tuples
        τij_tuple = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        out4 = ∂Q∂τ(p, τij_tuple)
        @test out4 == Tuple(solution3D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(p, τij_tuple)

        # using AD
        Q = second_invariant # where second_invariant is a function
        ad4 = ∂Q∂τ(Q, τij_tuple)
        @test ad4 == Tuple(solution3D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(Q, τij_tuple)

        # -----------------------

        # composite rheology with plasticity
        η, G = 10, 1
        t_M = η / G
        εII = 1.0
        args = (;)
        pl2 = DruckerPrager_regularised(; C = η, ϕ = 00)                # plasticity
        c_pl = CompositeRheology(LinearViscous(; η = η * Pa * s), ConstantElasticity(; G = G * Pa), pl2) # linear VEP
        c_pl2 = CompositeRheology(ConstantElasticity(; G = G * Pa), pl2) # linear VEP

        # case where old stress is below yield & new stress is above
        args = (τII_old = 9.0, P = 0.0, τII = 9.0)
        F_old = compute_yieldfunction(c_pl.elements[3], args)

        #
        τ1, = local_iterations_εII(c_pl, εII, args; verbose = false, max_iter = 10)
        τ2, = compute_τII(c_pl, εII, args; verbose = false)
        @test τ1 == τ2

        args = merge(args, (τII = τ1,))
        F_check = compute_yieldfunction(c_pl.elements[3], args)
        @test abs(F_check) < 1.0e-12
    end


    @testset "DruckerPragerCap" begin

        # DruckerPragerCap ---------
        p = DruckerPragerCap()
        info = param_info(p)
        @test info.Equation === L"$F = \tau_{II} - kP - c \;\;\mathrm{or}\;\; a(\sqrt{\tau_{II}^2 + (P-p_y)^2} - R_y),\; Q = \tau_{II} - k_q P - \mathrm{const} \;\mathrm{or}\;\; b(\sqrt{\tau_{II}^2 + (P-p_q)^2} - R_f)$"
        @test sprint(show, p) == "DruckerPragerCap(ϕ=30.0, Ψ=0.0, C=1.0e7 Pa, η_vp=1.0e20 Pa s, pT=-100000.0 Pa)"
        @test isbits(p)

        # mixed-units constructor: C/pT unit promotion warning branches
        cp_mix1 = DruckerPragerCap(; C = 10.0e6, pT = -1.0e5Pa)   # C unitless, pT united
        @test cp_mix1 isa DruckerPragerCap
        cp_mix2 = DruckerPragerCap(; C = 10.0e6Pa, pT = -1.0e5)   # C united, pT unitless
        @test cp_mix2 isa DruckerPragerCap
        @test NumValue(p.ϕ) == 30
        @test NumValue(p.pT) == -1.0e5
        @test isvolumetric(p) == false
        @test repr("text/plain", p) isa String

        p_nd = p
        p_nd = nondimensionalize(p_nd, CharUnits_GEO)
        @test p_nd.C.val ≈ 1

        #Compute with dimensional units
        τII = 20.0e6
        P = 1.0e6
        args = (P = P, τII = τII)
        args1 = (τII = τII, P = P)
        @test compute_yieldfunction(p, args) ≈ 1.0991085617509069e7
        @test compute_yieldfunction(p, args) ≈ compute_yieldfunction(p, args1) # different order

        # test cohesion perturbation
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 1.0)) ≈ 1.0991085617509069e7  # no perturbation
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 0.0)) ≈ 1.95e7  # cohesion and pT = 0.0
        @test compute_yieldfunction(p, (τII = τII, P = P, perturbation_C = 0.5)) ≈ 1.5169872981077807e7  # midway

        args_f = (P = P, τII = τII, Pf = 0.5e6)

        @test compute_yieldfunction(p, args_f) ≈ 1.1297073589335589e7    # with Pfluid

        # test with arrays
        P_array = fill(1.0e6, 10)
        τII_array = fill(20.0e6, 10)
        F_array = similar(P_array)
        compute_yieldfunction!(F_array, p, (; P = P_array, τII = τII_array))
        @test F_array[1] ≈ 1.0991085617509069e7

        Pf_array = ones(10) * 0.5e6
        Ff_array = similar(P_array)
        compute_yieldfunction!(Ff_array, p, (; P = P_array, τII = τII_array, Pf = Pf_array))
        @test Ff_array[1] ≈ 1.1297073589335589e7  # with Pfluid

        # Check that it works if we give a phase array
        MatParam = (
            SetMaterialParams(; Name = "Mantle", Phase = 1, Plasticity = DruckerPragerCap()),
            SetMaterialParams(; Name = "Crust", Phase = 2, Plasticity = DruckerPragerCap(; ϕ = 10)),
            SetMaterialParams(;
                Name = "Crust", Phase = 3, HeatCapacity = ConstantHeatCapacity(; Cp = 1100J / kg / K)
            ),
        )

        # test computing material properties
        n = 100
        Phases = ones(Int64, n, n, n)
        Phases[:, :, 20:end] .= 2
        Phases[:, :, 60:end] .= 2

        τII = fill(10.0e6, size(Phases)...)
        P = fill(1.0e6, size(Phases)...)
        Pf = fill(0.5e6, size(Phases)...)
        F = zero(P)
        args = (P = P, τII = τII)
        compute_yieldfunction!(F, MatParam, Phases, args)    # computation routine w/out P (not used in most heat capacity formulations)
        @test maximum(F[1, 1, :]) ≈ 2.919742711754192e6

        args_f = (P = P, τII = τII, Pf = Pf)
        args_f1 = (Pf = Pf, τII = τII, P = P)

        Ff = zero(P)
        compute_yieldfunction!(Ff, MatParam, Phases, args_f)
        @test maximum(Ff[1, 1, :]) ≈ 3.2926429126483365e6

        # test if we provide phase ratios
        PhaseRatio = zeros(n, n, n, 3)
        for i in CartesianIndices(Phases)
            j = Phases[i]
            I = CartesianIndex(i, j)
            PhaseRatio[I] = 1.0
        end
        compute_yieldfunction!(F, MatParam, PhaseRatio, args)
        num_alloc = @allocated compute_yieldfunction!(F, MatParam, PhaseRatio, args)
        @test maximum(F[1, 1, :]) ≈ 2.919742711754192e6
        @test num_alloc == 0

        # Test plastic potential derivatives
        ## 2D physical tensor flow direction
        τij = (1.0, 2.0, 3.0)
        τII_test = second_invariant(τij)
        dQτII = ∂Q∂τII(p, τII_test)
        fxx(τij) = dQτII * τij[1] / second_invariant(τij)
        fyy(τij) = dQτII * τij[2] / second_invariant(τij)
        fxy(τij) = 2 * dQτII * τij[3] / second_invariant(τij)
        solution2D = [fxx(τij), fyy(τij), fxy(τij)]

        # using tuples
        τij_tuple = (1.0, 2.0, 3.0)
        out2 = ∂Q∂τ(p, τij_tuple)
        @test out2 == Tuple(solution2D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(p, τij_tuple)

        # must agree with the equivalent explicit 3D tensor flow direction
        out2_as_3D = ∂Q∂τ(p, (τij[1], τij[2], -τij[1] - τij[2], 0.0, 0.0, τij[3]))
        @test all(isapprox.(out2, (out2_as_3D[1], out2_as_3D[2], out2_as_3D[6])))

        ## 3D
        τij = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        dQτII = ∂Q∂τII(p, second_invariant(τij))
        gxx(τij) = dQτII * τij[1] / second_invariant(τij)
        gyy(τij) = dQτII * τij[2] / second_invariant(τij)
        gzz(τij) = dQτII * τij[3] / second_invariant(τij)
        gyz(τij) = 2 * dQτII * τij[4] / second_invariant(τij)
        gxz(τij) = 2 * dQτII * τij[5] / second_invariant(τij)
        gxy(τij) = 2 * dQτII * τij[6] / second_invariant(τij)
        solution3D = [gxx(τij), gyy(τij), gzz(τij), gyz(τij), gxz(τij), gxy(τij)]

        # using tuples
        τij_tuple = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        out4 = ∂Q∂τ(p, τij_tuple)
        @test out4 == Tuple(solution3D)
        @test compute_plasticpotentialDerivative(p, τij_tuple) == ∂Q∂τ(p, τij_tuple)

        # using AD
        Q = second_invariant # where second_invariant is a function
        ad4 = ∂Q∂τ(Q, τij_tuple)
        @test all(isapprox.(2 .* dQτII .* ad4, Tuple(solution3D); rtol = 1.0e-5))
        @test all(isapprox.(compute_plasticpotentialDerivative(p, τij_tuple), 2 .* dQτII .* ad4; rtol = 1.0e-5))

        # -----------------------

        # composite rheology with plasticity
        η, G = 10, 1
        t_M = η / G
        εII = 1.0
        args = (;)
        pl2 = DruckerPragerCap(C = η, ϕ = 00, pT = -1)                # plasticity
        c_pl = CompositeRheology(LinearViscous(; η = η * Pa * s), ConstantElasticity(; G = G * Pa), pl2) # linear VEP
        c_pl2 = CompositeRheology(ConstantElasticity(; G = G * Pa), pl2) # linear VEP

        # case where old stress is below yield & new stress is above
        args = (τII_old = 9.8001101017963, P = 0.0, τII = 20.8001101017963)
        F_old = compute_yieldfunction(c_pl.elements[3], args)
        #
        τ1, = local_iterations_εII(c_pl, εII, args; verbose = false, max_iter = 10)
        τ2, = compute_τII(c_pl, εII, args; verbose = false)
        @test τ1 == τ2

        args = merge(args, (τII = τ1,))
        F_check = compute_yieldfunction(c_pl.elements[3], args)
        @test abs(F_check) < 1.0e-12
    end

    @testset "no functor ambiguities" begin
        # The specialized yield-function functors must each be a strict subtype of the
        # generic one (free softening type vars bounded by AbstractSoftening), otherwise
        # `compute_yieldfunction` throws a MethodError on real calls. Guard against the
        # regression where the specializations were either dead or mutually ambiguous.
        mod = GeoParams.MaterialParameters.ConstitutiveRelationships
        amb = Test.detect_ambiguities(mod; recursive = false)
        plast = filter(
            m -> occursin("Plasticity", string(m[1].file)) || occursin("Plasticity", string(m[2].file)),
            amb,
        )
        @test isempty(plast)

        # every softening combination must dispatch and apply softening at EII > 0
        sC = LinearSoftening(0.0e0, 1.0e7, 0.0e0, 1.0e0)
        sϕ = LinearSoftening(15.0e0, 30.0e0, 0.0e0, 1.0e0)
        sΨ = LinearSoftening(0.0e0, 20.0e0, 0.0e0, 1.0e0)
        for p in (
                DruckerPrager(; softening_C = sC),
                DruckerPrager(; softening_ϕ = sϕ),
                DruckerPrager(; softening_ϕ = sϕ, softening_C = sC),
                DruckerPrager_regularised(; softening_C = sC),
                DruckerPrager_regularised(; softening_ϕ = sϕ),
                DruckerPragerCap(; Ψ = 20.0, softening_C = sC),
                DruckerPragerCap(; Ψ = 20.0, softening_ϕ = sϕ, softening_Ψ = sΨ),
                DruckerPragerCap(; Ψ = 20.0, softening_ϕ = sϕ, softening_C = sC, softening_Ψ = sΨ),
            )
            F0 = compute_yieldfunction(p; P = 1.0e6, τII = 2.0e7, EII = 0.0)
            F1 = compute_yieldfunction(p; P = 1.0e6, τII = 2.0e7, EII = 1.0)
            @test isfinite(F0) && isfinite(F1)
        end
    end

    @testset "in-place routines agree with the scalar ones" begin
        softening_C = LinearSoftening(0.0, 1.0e7, 0.0, 1.0)
        P, τII, Pf, EII = [-1.0e5, 1.0e6, 3.0e7], [1.0e6, 1.0e7, 5.0e7], [0.0, 1.0e5, 2.0e5], [0.0, 0.3, 2.0]
        λ = [0.0, 1.0e-15, 1.0e-14]
        for (p, extra) in (
                    (DruckerPrager(; softening_C), (;)),
                    (DruckerPrager_regularised(; softening_C), (; λ)),
                    (DruckerPragerCap(; softening_C, Ψ = 10.0), (;)),
                ), perturbation_C in (1.0, 0.0, 0.7, [0.5, 1.0, 1.5])
            states = (; P, τII, Pf, EII, perturbation_C, extra...)
            at(i) = map(x -> x[i], states)
            F = similar(P)
            compute_yieldfunction!(F, p; states...)
            @test F == [compute_yieldfunction(p; at(i)...) for i in 1:3]
            compute_yieldfunction!(F, p, states)
            @test F == [compute_yieldfunction(p; at(i)...) for i in 1:3]
            if p isa DruckerPragerCap
                compute_flowpotential!(F, p; states...)
                @test F == [compute_flowpotential(p; at(i)...) for i in 1:3]
            end
        end
    end

    @testset "plastic_strain / lambda" begin
        # plastic strain rate from named multiplier and stress
        dp = DruckerPrager(; C = 1.0e6Pa)
        @test compute_εII(dp, (; λ = 2.0, τII = 1.0e8, P = 0.0)) == compute_εII(dp, 2.0, 1.0e8, (; τII = 1.0e8, P = 0.0))
        @test compute_εII(dp, (; λ = 2.0f0, τII = 1.0f8, P = 0.0f0)) === 1.0f0
        @test compute_εII(dp, (; λ = 2.0, τII = 1.0e5, P = 0.0)) == 0
        # yielding is tested at the positional τII
        for p in (dp, DruckerPrager_regularised(; C = 1.0e6Pa, η_vp = 1.0e6Pa * s))
            @test compute_εII(p, 2.0, 1.0e8, (; P = 0.0)) == 1
            @test compute_εII(p, 2.0, 1.0e8) == 1
            @test compute_εII(p, 2.0, 1.0e8, (; P = 0.0, τII = 0.0)) == 1
            @test compute_εII(p, 2.0, 1.0e5, (; P = 0.0, τII = 1.0e8)) == 0
            @test compute_εII(p, 2.0f0, 1.0f8, (; P = 0.0f0)) === 1.0f0
        end
        mod = GeoParams.MaterialParameters.ConstitutiveRelationships
        p = DruckerPrager(; ϕ = 30.0, Ψ = 10.0, C = 1.0e7Pa)
        εvp = mod.plastic_strain(p, (1.0, 1.0, 1.0), 1.0e-15)
        @test isfinite(εvp) && εvp > 0
        # accumulating form: plastic_strain(εvp, p, τij, λ̇, dt)
        εvp2 = mod.plastic_strain(0.0, p, (1.0, 1.0, 1.0), 1.0e-15, 1.0e3)
        @test isfinite(εvp2) && εvp2 > 0
        # the precision of the state may differ from that of the law
        @test mod.plastic_strain(0.0f0, p, (1.0f0, 1.0f0, 1.0f0), 1.0f-15, 1.0f3) ≈ Float32(εvp2)
        @test isfinite(mod.lambda(1.0e6, p, 1.0e20, 1.0e19))
        @test isfinite(mod.lambda(1.0e6, p, 1.0e20, 1.0e19; K = 2.0e10, dt = 1.0e3, h = 1.0e5, τij = (1.0e6, 1.0e6, 1.0e6)))
        # hardening enters through dε_pl/dλ̇ = plastic_strain(p, τij, 1)
        τij = (1.0e6, -5.0e5, 3.0e5)
        kw = (K = 2.0e10, dt = 1.0e10, τij = τij)
        λ_h = mod.lambda(1.0e6, p, 1.0e20, 1.0e19; h = 1.0e10, kw...)
        @test λ_h < mod.lambda(1.0e6, p, 1.0e20, 1.0e19; h = 0.0, kw...)
        denom = 1.0e20 + 1.0e19 + 2.0e10 * 1.0e10 * sind(10) * sind(30) + 1.0e10 * cosd(30) * 1.0e10 * mod.plastic_strain(p, τij, 1.0)
        @test λ_h ≈ 1.0e6 / denom

        # √(2/3 ε:ε) of Drucker-Prager flow is λ̇/√3 for every stress state
        for τ in ((0.0, 0.0, 3.0e6), (1.0e6, -1.0e6, 0.0), (2.0e6, 5.0e5, -7.0e5))
            @test mod.plastic_strain(p, τ, 1.0) ≈ 1 / √3
        end
        for τ in ((0.0, 0.0, 0.0, 2.0e6, 0.0, 0.0), (1.0e6, -1.0e6, 0.0, 0.0, 0.0, 0.0))
            @test mod.plastic_strain(p, τ, 1.0) ≈ 1 / √3
        end

        # ∂Q∂τ with a NamedTuple argument (dispatches on args.τij)
        @test ∂Q∂τ(p, (; τij = (1.0, 2.0, 3.0))) == ∂Q∂τ(p, (1.0, 2.0, 3.0))
    end

    @testset "dimensionalize round-trip" begin
        CharDim = GEO_units(; viscosity = 1.0e19, length = 10km)
        @test dimensionalize(NoSoftening(), CharDim) === NoSoftening()
        for p in (
                DruckerPrager(; C = 1.0e7Pa, ϕ = 30.0),
                DruckerPrager_regularised(; C = 1.0e7Pa, η_vp = 1.0e20Pa * s),
                DruckerPragerCap(; C = 1.0e7Pa, pT = -5.0e5Pa, η_vp = 1.0e20Pa * s, Ψ = 10.0),
            )
            pd = dimensionalize(nondimensionalize(p, CharDim), CharDim)
            @test pd.C.val ≈ p.C.val
        end
    end

    @testset "DruckerPragerCap flow potential & derivatives" begin
        p = DruckerPragerCap()
        P, τII = 1.0e6, 20.0e6
        # regression values for the cap flow potential and its derivatives
        @test compute_flowpotential(p; P = P, τII = τII) ≈ 1.3360009139380395e7 rtol = 1.0e-9
        @test compute_flowpotential(p, (; P = P, τII = τII)) ≈ 1.3360009139380395e7 rtol = 1.0e-9
        @test ∂Q∂P(p, P; τII = τII) ≈ -0.31343077600453645 rtol = 1.0e-9
        @test ∂Q∂τII(p, P; τII = τII) ≈ 0.06521675174605653 rtol = 1.0e-9
        @test ∂F∂P(p, P; τII = τII) ≈ -0.6037375326226843 rtol = 1.0e-9
        @test ∂F∂τII(p, P; τII = τII) ≈ 0.08062094643606207 rtol = 1.0e-9

        # array variant matches the scalar result
        Pa = fill(P, 5)
        τa = fill(τII, 5)
        Q = similar(Pa)
        compute_flowpotential!(Q, p; P = Pa, τII = τa)
        @test Q[1] ≈ 1.3360009139380395e7 rtol = 1.0e-9

        # softening functor variants (EII > 0 path)
        sC = LinearSoftening(0.0e0, 1.0e7, 0.0e0, 1.0e0)
        sϕ = LinearSoftening(15.0e0, 30.0e0, 0.0e0, 1.0e0)
        sΨ = LinearSoftening(0.0e0, 20.0e0, 0.0e0, 1.0e0)

        p_soft = DruckerPragerCap(; C = 1.0e7, pT = -5.0e6, softening_C = sC)
        p_equiv = DruckerPragerCap(; C = 5.0e6, pT = -2.5e6)
        cap_args = (; P = -1.0e6, τII = 1.0e6, EII = 0.5)
        @test compute_yieldfunction(p_soft; cap_args...) ≈ compute_yieldfunction(p_equiv; cap_args...)
        @test compute_flowpotential(p_soft; cap_args...) ≈ compute_flowpotential(p_equiv; cap_args...)
        @test ∂Q∂P(p_soft, cap_args.P; τII = cap_args.τII, EII = cap_args.EII) ≈ ∂Q∂P(p_equiv, cap_args.P; τII = cap_args.τII)
        @test ∂Q∂τII(p_soft, cap_args.τII; P = cap_args.P, EII = cap_args.EII) ≈ ∂Q∂τII(p_equiv, cap_args.τII; P = cap_args.P)
        @test ∂F∂P(p_soft, cap_args.P; τII = cap_args.τII, EII = cap_args.EII) ≈ ∂F∂P(p_equiv, cap_args.P; τII = cap_args.τII)
        @test ∂F∂τII(p_soft, cap_args.τII; P = cap_args.P, EII = cap_args.EII) ≈ ∂F∂τII(p_equiv, cap_args.τII; P = cap_args.P)
        @test compute_yieldfunction(p_soft; cap_args..., perturbation_C = 0.8) ≈ compute_yieldfunction(DruckerPragerCap(; C = 4.0e6, pT = -2.0e6); cap_args...)
        @test all(isfinite, GeoParams.ConstitutiveRelationships._soften_cap_cohesion(DruckerPragerCap(; C = 0.0, pT = 0.0), 0.5, 1.0, 0.0, 0.0))

        for ps in (
                DruckerPragerCap(; Ψ = 20.0, softening_C = sC),
                DruckerPragerCap(; Ψ = 20.0, softening_ϕ = sϕ),
                DruckerPragerCap(; Ψ = 20.0, softening_Ψ = sΨ),
                DruckerPragerCap(; Ψ = 20.0, softening_ϕ = sϕ, softening_C = sC),
                DruckerPragerCap(; Ψ = 20.0, softening_ϕ = sϕ, softening_Ψ = sΨ),
                DruckerPragerCap(; Ψ = 20.0, softening_C = sC, softening_Ψ = sΨ),
                DruckerPragerCap(; Ψ = 20.0, softening_ϕ = sϕ, softening_C = sC, softening_Ψ = sΨ),
            )
            @test compute_yieldfunction(ps; P = P, τII = τII, EII = 0.5) isa Number
            @test compute_flowpotential(ps; P = P, τII = τII, EII = 0.5) isa Number
        end
    end

    @testset "DruckerPragerCap derivatives in mixed precision" begin
        softenings = (NoSoftening(), LinearSoftening(0.0, 1.0e7, 0.0, 1.0), DecaySoftening())
        for softening_C in softenings, T in (Float32, Float64)
            p = convert_precision(T, DruckerPragerCap(; Ψ = 10.0, softening_C))
            # shear branch, tensile cap and the center of the cap
            for (P, τII) in ((1.0e8, 1.0e8), (-5.0e4, 1.0e5), (-1.0e5, 0.0)), T1 in (Float32, Float64), T2 in (Float32, Float64)
                kw = (; Pf = T2(1.0e3), EII = T2(0.25), perturbation_C = T2(0.9))
                kw64 = (; Pf = 1.0e3, EII = 0.25, perturbation_C = 0.9)
                for f in (∂Q∂P, ∂F∂P)
                    @test (@inferred f(p, T1(P); τII = T2(τII), kw...))::T1 ≈ f(p, P; τII, kw64...) rtol = 1.0e-3
                end
                for f in (∂Q∂τII, ∂F∂τII)
                    @test (@inferred f(p, T1(τII); P = T2(P), kw...))::T1 ≈ f(p, τII; P, kw64...) rtol = 1.0e-3
                end
                for τ in ((τII, -τII, 0.0), (0.0, 0.0, 0.0, τII, 0.0, 0.0))
                    g = @inferred ∂Q∂τ(p, T1.(τ); P = T2(P), kw...)
                    @test eltype(g) == T1
                    @test all(isapprox.(g, ∂Q∂τ(p, τ; P, kw64...); rtol = 1.0e-3))
                end
            end
        end

        # dual numbers in the differentiated variable or in the state
        cap = DruckerPragerCap(; Ψ = 10.0)
        for (P, τII) in ((1.0e8, 1.0e8), (-5.0e4, 1.0e5))
            hs = ((P, τII) -> ∂Q∂P(cap, P; τII), (P, τII) -> ∂F∂P(cap, P; τII), (P, τII) -> ∂Q∂τII(cap, τII; P), (P, τII) -> ∂F∂τII(cap, τII; P))
            for h in hs
                x, y = P, τII
                xd, yd = ForwardDiff.Dual(x, 1.0), ForwardDiff.Dual(y, 1.0)
                dx, dy = cbrt(eps()) * abs(x), cbrt(eps()) * abs(y)
                @test ForwardDiff.partials(@inferred(h(xd, y)), 1) * x ≈ (h(x + dx, y) - h(x - dx, y)) / 2dx * x atol = 1.0e-6
                @test ForwardDiff.partials(@inferred(h(x, yd)), 1) * y ≈ (h(x, y + dy) - h(x, y - dy)) / 2dy * y atol = 1.0e-6
            end
        end

        # dual numbers in the softening variables
        for g in (
                x -> compute_yieldfunction(cap; P = -5.0e4, τII = 1.0e6, perturbation_C = x),
                x -> compute_flowpotential(cap; P = -5.0e4, τII = 1.0e6, perturbation_C = x),
                x -> ∂Q∂P(cap, -5.0e4; τII = 1.0e6, perturbation_C = x),
            )
            @test ForwardDiff.derivative(g, 0.9) ≈ (g(0.9 + 1.0e-5) - g(0.9 - 1.0e-5)) / 2.0e-5 rtol = 1.0e-6
        end
    end

    @testset "DruckerPragerCap tensile strength" begin
        # The cap lies between the apex -C cot(ϕ) of the Drucker-Prager line and zero pressure
        for (C, pT) in ((1.0e7, 1.0e5), (0.0, -1.0e5), (1.0e4, -1.0e5), (1.0e7, -1.8e7), (1.0e7, NaN), (Inf, -1.0e5))
            @test_throws ArgumentError DruckerPragerCap(; C = C * Pa, pT = pT * Pa)
        end
        @test_throws "pT ≤ 0" DruckerPragerCap(; pT = 1.0e5Pa)
        @test_throws "C cos(ϕ) + pT sin(ϕ) ≥ 0" DruckerPragerCap(; C = 0.0Pa)
        @test DruckerPragerCap(; C = 0.0Pa, ϕ = 0.0) isa DruckerPragerCap
        @test_throws ArgumentError DruckerPragerCap(; C = 1.0e7, pT = -1.8e7)

        # With pT at the apex the cap vanishes and the law is Drucker-Prager, also when rounding, here
        # or by a change of units or precision, moves pT past the apex.
        for T in (Float64, Float32), ϕ in T.(1:7:85), C in T.((1.0e6, 1.3e7, 3.7e7))
            cap = DruckerPragerCap(; ϕ, C = C * Pa, pT = -C * cotd(ϕ) * Pa)
            dp = DruckerPrager(; ϕ, C = C * Pa)
            @test nondimensionalize(cap, CharUnits_GEO) isa DruckerPragerCap
            @test convert_precision(Float32, cap) isa DruckerPragerCap{Float32}
            for P in T.((0.0, 1.0e7, 1.0e9)), τII in T.((0.0, 1.0e6, 1.0e8))
                @test compute_yieldfunction(cap; P, τII) ≈ compute_yieldfunction(dp; P, τII) atol = 10 * eps(T) * (C + P + τII)
            end
        end

        # Without cohesion Q = τII - sin(Ψ) P
        soft = DruckerPragerCap(; Ψ = 10.0, softening_C = LinearSoftening(0.0, 1.0e7, 0.0, 1.0))
        for (p, state) in (
                (DruckerPragerCap(; Ψ = 10.0, C = 0.0Pa, pT = 0.0Pa), (;)),
                (DruckerPragerCap(; Ψ = 10.0), (; perturbation_C = 0.0)),
                (soft, (; EII = 1.0)),
            )
            @test compute_flowpotential(p; P = 1.0e6, τII = 1.0e7, state...) ≈ 1.0e7 - sind(10) * 1.0e6
            @test compute_yieldfunction(p; P = 1.0e6, τII = 1.0e7, state...) ≈ 1.0e7 - 0.5e6
        end

        # C and pT may be given in different units of stress, and pT defaults to Pa
        state = (; P = 1.0, τII = 20.0)
        cap = DruckerPragerCap(; C = 10.0MPa)
        @test UnitValue(cap.pT) ≈ -0.1MPa
        @test compute_yieldfunction(cap; state...) ≈ compute_yieldfunction(DruckerPragerCap(); P = 1.0e6, τII = 2.0e7) / 1.0e6
        @test compute_yieldfunction(DruckerPragerCap(; pT = -0.1MPa); P = 1.0e6, τII = 2.0e7) ≈
            compute_yieldfunction(DruckerPragerCap(); P = 1.0e6, τII = 2.0e7)
    end

    @testset "DruckerPrager generic (args, kwargs) interfaces" begin
        p = DruckerPrager(; C = 1.0e6)
        a = (; P = 1.0e6, τII = 2.0e7)
        # functor + generic positional-args forms (regression values)
        @test p(a) ≈ 1.863397459621556e7 rtol = 1.0e-9
        @test compute_yieldfunction(p, a) ≈ 1.863397459621556e7 rtol = 1.0e-9
        @test ∂Q∂P(p, a, (;)) == -0.0   # associated DP with Ψ = 0 -> ∂Q/∂P = 0

        # ∂Q∂τ on a user function (AD gradient over a Vector)
        Q(τ) = sqrt(sum(abs2, τ))
        @test ∂Q∂τ(Q, [1.0, 2.0, 2.0]) ≈ [1 / 3, 2 / 3, 2 / 3] rtol = 1.0e-9
        # 3-arg (args, kwargs) form + the MaterialParams plasticity dispatch
        τ = @SVector [1.0, 2.0, 3.0]
        @test ∂Q∂τ(p, τ, (;)) ≈ [0.125, 0.25, 0.75] rtol = 1.0e-9
        mp = SetMaterialParams(; Phase = 1, Plasticity = DruckerPrager(; C = 1.0e6))
        @test ∂Q∂τ(mp, τ) ≈ [0.125, 0.25, 0.75] rtol = 1.0e-9
    end

    @testset "∂Q∂τ forwards state keywords" begin
        CR = GeoParams.MaterialParameters.ConstitutiveRelationships
        p = DruckerPragerCap(; C = 1.0, ϕ = 30.0, Ψ = 0.0, η_vp = 0.1, pT = -0.5)
        state = (; P = -0.8, Pf = 0.1, EII = 0.3, perturbation_C = 0.9)
        τ2 = (0.3, -0.3, 1.0)
        τ3 = (0.3, -0.1, -0.2, 0.4, 0.5, 1.0)
        for τ in (τ2, τ3), conv in (identity, SVector{length(τ)} ∘ collect)
            t = conv(τ)
            g = ∂Q∂τ(p, t; state...)
            @test g[1] == CR.∂Q∂τxx(p, t; state...)
            @test g[2] == CR.∂Q∂τyy(p, t; state...)
            @test g[end] == CR.∂Q∂τxy(p, t; state...)
            @test g[end] != ∂Q∂τ(p, t)[end]   # state matters on the cap
            @test CR.plastic_strain_rate(p, t, 2.0; state...) == g .* 2.0
        end
        # state keywords are accepted (and ignored) by pressure-independent potentials
        for pp in (DruckerPrager(), DruckerPrager_regularised())
            @test ∂Q∂τ(pp, τ2; state...) == ∂Q∂τ(pp, τ2)
            @test ∂Q∂τ(pp, τ3; state...) == ∂Q∂τ(pp, τ3)
        end
    end

end

@testset "Drucker-Prager shared stress invariant" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    for law in (DruckerPrager(), DruckerPrager_regularised()), T in (Float32, Float64), N in (3, 6)
        stress = ntuple(i -> T(i * (-1)^i), N)
        τII = second_invariant(stress)
        diagonal = N == 3 ? 2 : 3
        expected = ntuple(i -> stress[i] / (i <= diagonal ? 2τII : τII), N)
        components = N == 3 ? (CR.∂Q∂τxx, CR.∂Q∂τyy, CR.∂Q∂τxy) :
            (CR.∂Q∂τxx, CR.∂Q∂τyy, CR.∂Q∂τzz, CR.∂Q∂τyz, CR.∂Q∂τxz, CR.∂Q∂τxy)
        for τij in (stress, SVector(stress))
            result = @inferred ∂Q∂τ(law, τij)
            @test result isa typeof(τij)
            @test all(isapprox.(result, expected))
            @test all(isapprox.(∂Q∂τ(law, τij; τII, P = T(10)), result))
            @test all(isapprox.(∂Q∂τ(law, τij, (; τII, P = T(10))), result))
            # Deliberately different supplied invariant proves it is used, rather than recomputed.
            @test all(isapprox.(∂Q∂τ(law, τij; τII = 2τII), result ./ 2))
            for (i, component) in enumerate(components)
                @test component(law, τij; τII) ≈ expected[i]
                @test component(law, τij; τII = 2τII) ≈ expected[i] / 2
            end
        end
    end
end

@testset "Drucker-Prager at zero stress" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    for law in (DruckerPrager(), DruckerPrager_regularised(), DruckerPragerCap()), T in (Float32, Float64), N in (3, 6)
        zeros_N = ntuple(_ -> zero(T), N)
        components = N == 3 ? (CR.∂Q∂τxx, CR.∂Q∂τyy, CR.∂Q∂τxy) :
            (CR.∂Q∂τxx, CR.∂Q∂τyy, CR.∂Q∂τzz, CR.∂Q∂τyz, CR.∂Q∂τxz, CR.∂Q∂τxy)
        for τij in (zeros_N, SVector(zeros_N))
            @test (@inferred ∂Q∂τ(law, τij)) === τij
            @test (@inferred ∂Q∂τ(law, τij; τII = zero(T))) === τij
            @test all(f -> f(law, τij) === zero(T), components)
            @test all(f -> f(law, τij; τII = zero(T)) === zero(T), components)
            @test CR.plastic_strain(law, τij, one(T)) === zero(T)
        end
        # the convention is confined to zero stress
        @test all(isnan, ∂Q∂τ(law, ntuple(i -> i == 1 ? T(NaN) : zero(T), N)))
        law isa DruckerPragerCap && continue
        @test iszero(ForwardDiff.jacobian(τ -> ∂Q∂τ(law, τ), SVector(zeros_N)))
        @test ∂Q∂τII(law, zero(T)) === T(0.5)
    end
    for T in (Float32, Float64)
        F, ηve, ηvp = T(1.0e6), T(1.0e20), T(1.0e19)
        kw = (; K = T(2.0e10), dt = T(1.0e3), h = T(1.0e10), τij = (zero(T), zero(T), zero(T)))
        λ = @inferred CR.lambda(F, DruckerPrager(), ηve, ηvp; kw...)
        @test λ isa T && λ ≈ F / (ηve + ηvp)
    end
end

@testset "plastic multiplier without dilation" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    for T in (Float32, Float64)
        F, ηve, ηvp = T(1.0e6), T(1.0e20), T(1.0e19)
        for dt in (zero(T), T(1.0e3))
            λ = @inferred CR.lambda(F, DruckerPrager(), ηve, ηvp; K = T(Inf), dt)
            @test λ isa T && λ ≈ F / (ηve + ηvp)
        end
        # incompressible elasticity permits no dilation
        @test iszero(CR.lambda(F, DruckerPrager(; Ψ = 10.0), ηve, ηvp; K = T(Inf), dt = T(1.0e3)))
    end
end

@testset "extra keywords are ignored" begin
    state = (; P = 1.0e6, τII = 1.0e7, Pf = 1.0e5, EII = 0.1, perturbation_C = 0.9)
    softening_C = LinearSoftening(0.0, 1.0e7, 0.0, 1.0)
    allocated(f::F, p, x; kw...) where {F} = @allocated f(p, x; kw...)
    allocated_F(p; kw...) = @allocated compute_yieldfunction(p; kw...)
    for law in (DruckerPrager, DruckerPrager_regularised, DruckerPragerCap), p in (law(), law(; softening_C))
        s = p isa DruckerPrager_regularised ? merge(state, (; λ = 1.0e-15)) : state
        F = @inferred compute_yieldfunction(p; s..., T = 300.0, phase = 1)
        @test F === compute_yieldfunction(p; s...) === compute_yieldfunction(p, merge(s, (; T = 300.0)))
        allocated_F(p; s..., T = 300.0)
        @test allocated_F(p; s..., T = 300.0) == 0
        for f in (∂Q∂P, ∂F∂P, ∂Q∂τII, ∂F∂τII, ∂F∂λ)
            @test (@inferred f(p, 1.0e6; T = 300.0)) === f(p, 1.0e6)
            allocated(f, p, 1.0e6; T = 300.0)
            @test allocated(f, p, 1.0e6; T = 300.0) == 0
        end
        @test ∂Q∂τ(p, (1.0, 2.0, 3.0); T = 300.0) === ∂Q∂τ(p, (1.0, 2.0, 3.0))
    end
    cap = DruckerPragerCap()
    @test compute_flowpotential(cap; state..., T = 300.0) === compute_flowpotential(cap; state...)
end

@testset "friction and dilation angles" begin
    for law in (DruckerPrager, DruckerPrager_regularised, DruckerPragerCap)
        for ϕ in (-10, -1.0e-3, 90, 120.0, NaN, Inf)
            @test_throws "0 ≤ ϕ < 90" law(; ϕ, sinϕ = 0.5, cosϕ = 0.5)
        end
        for Ψ in (NaN, Inf)
            @test_throws "finite dilation angle" law(; Ψ, sinΨ = 0.0, cosΨ = 1.0)
        end
        @test law(; ϕ = 0) isa law
        @test law(; ϕ = 89.0) isa law
        @test NumValue(law(; Ψ = -10).Ψ) == -10
        @test law(; ϕ = 30.0f0, C = 1.0f7Pa) isa law
    end
end

@testset "DruckerPragerCap with a friction angle that changes" begin
    # C cos(ϕ) + pT sin(ϕ) is zero at ϕ = 45
    strengths = (; ϕ = 30.0, C = 1.0e7Pa, pT = -1.0e7Pa)
    for softening_ϕ in (
            LinearSoftening(60.0, 30.0, 0.0, 1.0),
            NonLinearSoftening(; ξ₀ = 30.0, Δ = -30.0),
            NonLinearSoftening(; ξ₀ = 60.0, Δ = 30.0),
            DecaySoftening(; n = -0.1),
        )
        @test_throws "at every friction angle" DruckerPragerCap(; strengths..., softening_ϕ)
        # a tensile strength of zero is above the apex at every angle below 90
        softening_ϕ isa DecaySoftening || @test DruckerPragerCap(; strengths..., pT = 0.0Pa, softening_ϕ) isa DruckerPragerCap
    end
    CharDim = GEO_units(; viscosity = 1.0e19, length = 10km)
    for softening_ϕ in (
            LinearSoftening(10.0, 30.0, 0.0, 1.0),
            LinearSoftening(44.0, 30.0, 0.0, 1.0),
            LinearSoftening(45.0, 30.0, 0.0, 1.0),
            NonLinearSoftening(; ξ₀ = 30.0, Δ = 20.0),
            DecaySoftening(),
        )
        p = DruckerPragerCap(; strengths..., softening_ϕ)
        @test nondimensionalize(p, CharDim) isa DruckerPragerCap
        @test convert_precision(Float32, p) isa DruckerPragerCap{Float32}
        for EII in (0.0, 0.5, 1.0, 10.0)
            # the end of the cap stays at pT
            @test compute_yieldfunction(p; P = -1.0e7, τII = 0.0, EII) ≈ 0 atol = 1.0
        end
    end
end

@testset "DruckerPragerCap flow potential for a dilation angle of either sign" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    for (ϕ, Ψ) in (Iterators.product((0, 10, 30, 60), (-15, -10, 0, 10, 60))..., (0, -80), (10, -45), (30, -35))
        p = DruckerPragerCap(; ϕ, Ψ)
        Q(P, τII) = compute_flowpotential(p; P, τII)
        F(P, τII) = compute_yieldfunction(p; P, τII)
        cap = CR._softened_cap(p, Float64, 0.0, 1.0)
        for τII in (1.0e5, 1.0e7, 3.0e7)
            # Q and its gradient are continuous on the ray through the delimiter point, F on its own ray
            for (f, P₀, dfdP, dfdτ) in (
                    (Q, cap.pq - cap.kq * τII, P -> ∂Q∂P(p, P; τII), P -> 2 * ∂Q∂τII(p, τII; P)),
                    (F, cap.py - cap.k * τII, P -> ∂F∂P(p, P; τII), P -> ∂F∂τII(p, τII; P)),
                )
                @test f(P₀ - 1.0, τII) ≈ f(P₀ + 1.0, τII) atol = 2.1
                @test dfdP(P₀ - 1.0) ≈ dfdP(P₀ + 1.0) atol = 1.0e-4
                @test dfdτ(P₀ - 1.0) ≈ dfdτ(P₀ + 1.0) atol = 1.0e-4
            end
            for P in (-3.0e7, 0.0, 8.0e6, 6.0e7)
                @test ∂Q∂P(p, P; τII) ≈ (Q(P + 1, τII) - Q(P - 1, τII)) / 2 atol = 1.0e-6
                @test 2 * ∂Q∂τII(p, τII; P) ≈ (Q(P, τII + 1) - Q(P, τII - 1)) / 2 atol = 1.0e-6
            end
        end
    end
    # P = 8e6 lies above the pressure pd of the delimiter point and still on the cap
    p = DruckerPragerCap(; Ψ = -10)
    @test CR._softened_cap(p, Float64, 0.0, 1.0).pd < 8.0e6
    @test ∂Q∂P(p, 8.0e6; τII = 3.0e7) ≈ 0.08638248782804749
end

@testset "friction and dilation angles under softening" begin
    for law in (DruckerPrager, DruckerPrager_regularised, DruckerPragerCap)
        for softening_ϕ in (
                LinearSoftening(-10.0, 30.0, 0.0, 1.0),
                LinearSoftening(95.0, 30.0, 0.0, 1.0),
                NonLinearSoftening(; ξ₀ = 30.0, Δ = 40.0),
                NonLinearSoftening(; ξ₀ = 100.0, Δ = 70.0),
                DecaySoftening(; n = -0.1),
            )
            @test_throws "0 ≤ ϕ < 90 at every friction angle" law(; softening_ϕ)
        end
        for softening_ϕ in (LinearSoftening(0.0, 30.0, 0.0, 1.0), NonLinearSoftening(; ξ₀ = 30.0, Δ = 30.0), DecaySoftening())
            p = law(; softening_ϕ)
            @test nondimensionalize(p, GEO_units()) isa law
            @test convert_precision(Float32, p) isa law
        end
    end
    @test_throws "finite dilation angle at every" DruckerPragerCap(; Ψ = 10, softening_Ψ = DecaySoftening(; n = -0.1))
    @test DruckerPragerCap(; Ψ = 10, softening_Ψ = LinearSoftening(-5.0, 10.0, 0.0, 1.0)) isa DruckerPragerCap
end

@testset "precomputed sines and cosines" begin
    for law in (DruckerPrager, DruckerPrager_regularised, DruckerPragerCap)
        for (name, value) in ((:sinϕ, -0.5), (:sinϕ, 0.51), (:sinϕ, NaN), (:cosϕ, 0.5), (:sinΨ, 0.1), (:cosΨ, 0.0))
            @test_throws ArgumentError law(; ϕ = 30, name => value)
        end
        @test_throws "requires sinϕ = " law(; ϕ = 30, sinϕ = -0.5)
        for T in (Float32, Float64), ϕ in T.((0, 1, 30, 89)), Ψ in T.((-170, -10, 0, 33.3, 740.1))
            p = law(; ϕ, Ψ)
            @test law(; ϕ, Ψ, sinϕ = sind(ϕ), cosϕ = cosd(ϕ), sinΨ = sind(Ψ), cosΨ = cosd(Ψ)) == p
            @test convert_precision(Float32, p) isa law
        end
    end
end

@testset "cohesion and regularization viscosity" begin
    for law in (DruckerPrager, DruckerPrager_regularised)
        @test_throws "C that is a number" law(; C = NaN * Pa)
        @test compute_yieldfunction(law(; C = Inf * Pa); P = 1.0e6, τII = 1.0e8) == -Inf
    end
    for η_vp in (-1.0, NaN, Inf)
        @test_throws "a finite η_vp ≥ 0" DruckerPrager_regularised(; η_vp = η_vp * Pa * s)
    end
    # without regularization the law is Drucker-Prager
    state = (; P = 1.0e6, τII = 1.0e7)
    @test compute_yieldfunction(DruckerPrager_regularised(; η_vp = 0.0Pa * s); state..., λ = 1.0e-10) == compute_yieldfunction(DruckerPrager(); state...)
end

@testset "DruckerPrager_regularised derivatives" begin
    for T in (Float32, Float64)
        p = DruckerPrager_regularised(; Ψ = 10, η_vp = 1.0e20Pa * s)
        P, τII, λ = T(1.0e8), T(1.0e8), T(1.0e-14)
        F(; kw...) = compute_yieldfunction(p; P, τII, λ, kw...)
        @test (@inferred ∂F∂λ(p, τII))::T ≈ ForwardDiff.derivative(λ -> F(; λ), λ)
        @test (@inferred ∂F∂P(p, P))::T ≈ ForwardDiff.derivative(P -> F(; P), P)
        @test (@inferred ∂F∂τII(p, τII))::T ≈ ForwardDiff.derivative(τII -> F(; τII), τII)
    end
end

@testset "pressure derivative of F with a softened friction angle" begin
    softening_ϕ = LinearSoftening(10.0, 30.0, 0.0, 1.0)
    for law in (DruckerPrager, DruckerPrager_regularised), T in (Float32, Float64), EII in T.((0, 0.3, 2))
        for p in (law(), law(; softening_ϕ))
            d = @inferred ∂F∂P(p, T(1.0e8); EII)
            @test d isa T
            @test d ≈ ForwardDiff.derivative(P -> compute_yieldfunction(p; P, τII = T(1.0e8), EII), T(1.0e8))
            @test ∂F∂P(p, T(1.0e8), (; EII, τII = T(1.0e8))) === d
        end
    end
end

@testset "DruckerPragerCap plastic strain-rate invariant" begin
    p = DruckerPragerCap(; Ψ = 10)
    for (P, τII) in ((1.0e8, 1.0e8), (1.0e6, 2.0e7), (-1.0e6, 1.0e6), (1.0e8, 1.0e6)), T in (Float32, Float64)
        state = (; P = T(P), EII = T(0.1))
        yields = compute_yieldfunction(p; state..., τII = T(τII)) > 0
        ε = @inferred compute_εII(p, T(2), T(τII), state)
        @test ε === (yields ? T(2) * ∂Q∂τII(p, T(τII); state...) : zero(T))
        @test compute_εII(p, (; λ = T(2), τII = T(τII), state...)) === ε
        # invariant of the deviatoric plastic strain rate tensor
        τij = (T(τII), -T(τII), zero(T))
        ε_ij = 2 .* ∂Q∂τ(p, τij; state...)
        yields && @test second_invariant(ε_ij[1], ε_ij[2], ε_ij[3] / 2) ≈ ε
    end
end

@testset "DruckerPragerCap differentiated at zero stress and at the center of the cap" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    softening_C = LinearSoftening(0.0, 1.0e7, 0.0, 1.0)
    for p in (DruckerPragerCap(; Ψ = 10), DruckerPragerCap(; Ψ = -10, softening_C)), T in (Float32, Float64), N in (3, 6)
        τ₀ = zero(SVector{N, T})
        kw = (; Pf = T(1.0e5), EII = T(0.2), perturbation_C = T(0.9))
        # On the cap Q is smooth at zero stress and ∂Q∂τ is linear in the stress
        P = T(-5.0e4)
        J = ForwardDiff.jacobian(τ -> ∂Q∂τ(p, τ; P, kw...), τ₀)
        for i in 1:N
            e = SVector(ntuple(j -> T(i == j), N))
            @test J[:, i] ≈ ∂Q∂τ(p, e; P, kw...) rtol = 1.0e-3
            @test J[i, i] > 0
        end
        # on the shear branch zero stress is the apex of the cone
        @test iszero(ForwardDiff.jacobian(τ -> ∂Q∂τ(p, τ; P = T(1.0e8), kw...), τ₀))
        @test iszero(∂Q∂τ(p, τ₀; P, kw...))
    end
    p = DruckerPragerCap(; Ψ = 10)
    cap = CR._softened_cap(p, Float64, 0.0, 1.0)
    for (P, fs) in (
                (cap.pq, (P -> compute_flowpotential(p; P), P -> ∂Q∂P(p, P), P -> ∂Q∂τII(p, 0.0; P))),
                (cap.py, (P -> compute_yieldfunction(p; P), P -> ∂F∂P(p, P), P -> ∂F∂τII(p, 0.0; P))),
            ), f in fs, seed in (1.0, -1.0)
        d = f(ForwardDiff.Dual(P, seed))
        @test ForwardDiff.value(d) == f(P)
        @test isfinite(ForwardDiff.partials(d, 1))
    end
end

@testset "in-place routines take numbers or arrays" begin
    P, τII = [-1.0e5, 1.0e6, 3.0e7], [1.0e6, 1.0e7, 5.0e7]
    F = similar(P)
    for (p, kw) in (
                (DruckerPrager_regularised(), (; Pf = 1.0e5, EII = 0.1, λ = 1.0e-14)),
                (DruckerPragerCap(), (; Pf = 1.0e5, EII = 0.1)),
            ), (f!, f) in ((compute_yieldfunction!, compute_yieldfunction), (compute_flowpotential!, compute_flowpotential))
        f === compute_flowpotential && !(p isa DruckerPragerCap) && continue
        f!(F, p; P, τII, kw...)
        @test F == [f(p; P = P[i], τII = τII[i], kw...) for i in 1:3]
        @test_throws DimensionMismatch f!(F, p; P, τII, Pf = zeros(2))
    end
end

@testset "plastic multiplier with dilation in incompressible elasticity" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    p = DruckerPrager(; Ψ = 10)
    @test iszero(CR.lambda(1.0e6, p, 1.0e20, 1.0e19; K = Inf, dt = 1.0))
    @test isnan(CR.lambda(1.0e6, p, 1.0e20, 1.0e19; K = Inf, dt = 0.0))
end

@testset "DruckerPragerCap: smallest dilation angle" begin
    # the center of the flow potential cap lies above pT for sin(Ψ) > sin(ϕ) - √(1 + sin(ϕ)²)
    for ϕ in (0.0, 10.0, 30.0, 60.0, 89.0)
        Ψ₀ = asind(sind(ϕ) - sqrt(1 + sind(ϕ)^2))
        @test_throws "requires sin(Ψ) > sin(ϕ) - √(1 + sin(ϕ)²)" DruckerPragerCap(; ϕ, Ψ = max(Ψ₀ - 0.1, -90.0))
        p = DruckerPragerCap(; ϕ, Ψ = Ψ₀ + 0.1)
        # plastic flow below pT is dilatant and moves P towards the yield surface
        pT = NumValue(p.pT)
        @test ∂Q∂P(p, pT - 1.0; τII = 0.0) < 0
        @test nondimensionalize(p, GEO_units()) isa DruckerPragerCap
        # the sign of the angle does not matter beyond half a turn
        @test DruckerPragerCap(; ϕ, Ψ = Ψ₀ + 360.1) isa DruckerPragerCap
    end
    message = "at every pair of angles that softening_ϕ and softening_Ψ give"
    @test_throws message DruckerPragerCap(; ϕ = 30, softening_Ψ = LinearSoftening(-45.0, 0.0, 0.0, 1.0))
    @test_throws message DruckerPragerCap(; ϕ = 10, Ψ = -35, softening_ϕ = LinearSoftening(60.0, 10.0, 0.0, 1.0))
    # -90 lies between the angles
    @test_throws message DruckerPragerCap(; ϕ = 30, Ψ = 0, softening_Ψ = LinearSoftening(-180.0, 0.0, 0.0, 1.0))
    @test DruckerPragerCap(; ϕ = 30, softening_Ψ = LinearSoftening(-35.0, 0.0, 0.0, 1.0)) isa DruckerPragerCap
end

@testset "DruckerPragerCap derivatives at the center of the cap" begin
    CR = GeoParams.MaterialParameters.ConstitutiveRelationships
    p = DruckerPragerCap(; ϕ = 30, Ψ = 10)
    (; py, pq) = CR._softened_cap(p, Float64, 0.0, 1.0)
    @test ∂F∂P(p, py; τII = 0.0) == -NumValue(p.sinϕ)
    @test ∂F∂τII(p, 0.0; P = py) == 1
    @test ∂Q∂P(p, pq; τII = 0.0) == -NumValue(p.sinΨ)
    @test ∂Q∂τII(p, 0.0; P = pq) == 1 / 2
end
