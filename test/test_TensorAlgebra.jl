using Test, GeoParams, StaticArrays, LinearAlgebra
import GeoParams: tensor2voigt, voigt2tensor

@testset "Tensor to Voigt notation" begin
    ## 2D transformations
    A2D_tensor = [
        1 2
        2 3
    ]
    A_Voigt = tensor2voigt(A2D_tensor)
    @test A_Voigt == [1, 3, 2]
    sA2D_tensor = SA[
        1 2
        2 3
    ]
    sA_Voigt = tensor2voigt(sA2D_tensor)
    @test sA_Voigt == SA[1, 3, 2]

    ## 3D transformations
    A3D_tensor = [
        1 2 3
        2 3 4
        3 4 5
    ]
    A_Voigt = tensor2voigt(A3D_tensor)
    @test A_Voigt == [1, 3, 5, 4, 3, 2]
    sA3D_tensor = @SMatrix [
        1 2 3
        2 3 4
        3 4 5
    ]
    sA_Voigt = tensor2voigt(sA3D_tensor)
    @test sA_Voigt == SA[1, 3, 5, 4, 3, 2]
end

@testset " Voigt notation to tensor form" begin
    ## 2D transformations
    A_Voigt = [1, 3, 2]
    @test voigt2tensor(A_Voigt) == [
        1 2
        2 3
    ]
    A_Voigt = SA[1, 3, 2]
    @test voigt2tensor(A_Voigt) == SA[
        1 2
        2 3
    ]
    A_Voigt = 1, 3, 2
    @test voigt2tensor(A_Voigt) == SA[
        1 2
        2 3
    ]
    ## 3D transformations
    A_Voigt = [1, 3, 5, 4, 3, 2]
    @test voigt2tensor(A_Voigt) == [
        1 2 3
        2 3 4
        3 4 5
    ]
    A_Voigt = SA[1, 3, 5, 4, 3, 2]
    @test voigt2tensor(A_Voigt) == SA[
        1 2 3
        2 3 4
        3 4 5
    ]
    A_Voigt = 1, 3, 5, 4, 3, 2
    @test voigt2tensor(A_Voigt) == SA[
        1 2 3
        2 3 4
        3 4 5
    ]
end

@testset "Unsupported tensor sizes" begin
    for A in (zeros(2, 3), zeros(4, 4), @SMatrix(zeros(4, 4)))
        @test_throws ArgumentError tensor2voigt(A)
        @test_throws "2×2 or 3×3 tensor; got size $(size(A))" tensor2voigt(A)
    end
    for A in (zeros(4), @SVector(zeros(2)))
        @test_throws ArgumentError voigt2tensor(A)
        @test_throws "3 or 6 components; got $(length(A))" voigt2tensor(A)
    end
    @test @inferred(tensor2voigt([1.0 2.0; 2.0 3.0])) == [1.0, 3.0, 2.0]
end

@testset "Tensor algebra" begin
    # J2 TENSOR INVARIANT: 2D TESTS
    τ_xx, τ_yy, τ_xy = 1.0, 2.0, 3.0
    # Include the third diagonal component for plane strain: τ_zz = -τ_xx - τ_yy
    τ_zz = -τ_xx - τ_yy  # = -1.0 - 2.0 = -3.0
    τII = √(0.5 * (τ_xx^2 + τ_yy^2 + τ_zz^2) + τ_xy^2)

    # test standard 2D interfaces
    @test τII == second_invariant(τ_xx, τ_yy, τ_xy)
    @test τII == second_invariant((τ_xx, τ_yy, τ_xy))
    @test τII == second_invariant(@SVector([τ_xx, τ_yy, τ_xy]))

    # test for staggered grids
    τ_xy_ij = τ_xy_11, τ_xy_12, τ_xy_21, τ_xy_22 = 3.0, 3.0, 3.5, 3.5 # shear stress at the center of the cell around the grid nodes
    τ_xy2_av = sum(ij^2 for ij in τ_xy_ij) * 0.25
    # Include the third diagonal component in staggered calculation
    τII = √(0.5 * (τ_xx^2 + τ_yy^2 + (-τ_xx - τ_yy)^2) + τ_xy2_av)
    @test τII == second_invariant_staggered(τ_xx, τ_yy, τ_xy_ij)

    # J2 TENSOR INVARIANT: 3D TESTS
    τ_xx, τ_yy, τ_zz, τ_yz, τ_xz, τ_xy = 1.0, 2.0, 3.0, 4.0, 5.0, 6.0
    τII = √(0.5 * (τ_xx^2 + τ_yy^2 + τ_zz^2) + τ_yz^2 + τ_xz^2 + τ_xy^2)

    # test standard 3D interfaces
    @test τII == second_invariant(τ_xx, τ_yy, τ_zz, τ_yz, τ_xz, τ_xy)
    @test τII == second_invariant((τ_xx, τ_yy, τ_zz, τ_yz, τ_xz, τ_xy))
    @test τII == second_invariant(@SVector([τ_xx, τ_yy, τ_zz, τ_yz, τ_xz, τ_xy]))

    # test for staggered grids
    # shear stress at the center of the cell around the grid nodes
    τ_yz_ij = τ_yz_11, τ_yz_12, τ_yz_21, τ_yz_22 = 4.0, 4.0, 4.5, 4.5
    τ_xz_ij = τ_xz_11, τ_xz_12, τ_xz_21, τ_xz_22 = 5.0, 5.0, 5.5, 5.5
    τ_zy_ij = τ_zy_11, τ_zy_12, τ_zy_21, τ_zy_22 = 6.0, 6.0, 6.5, 6.5
    τ_yz2_av = sum(ij^2 for ij in τ_yz_ij) * 0.25
    τ_xz2_av = sum(ij^2 for ij in τ_xz_ij) * 0.25
    τ_xy2_av = sum(ij^2 for ij in τ_xy_ij) * 0.25
    τII = √(0.5 * (τ_xx^2 + τ_yy^2 + τ_zz^2) + τ_yz2_av + τ_xz2_av + τ_xy2_av)

    @test τII == second_invariant_staggered(τ_xx, τ_yy, τ_zz, τ_yz_ij, τ_xz_ij, τ_xy_ij)

    # normal stress at the center of the cell around the grid nodes
    τ_xx_ij = τ_xx_11, τ_xx_12, τ_yz_21, τ_xx_22 = 1.0, 1.0, 1.5, 1.5
    τ_yy_ij = τ_yy_11, τ_yy_12, τ_xz_21, τ_yy_22 = 2.0, 2.0, 2.5, 2.5
    τ_zz_ij = τ_zz_11, τ_zz_12, τ_zy_21, τ_zz_22 = 3.0, 3.0, 3.5, 3.5
    τ_xx2_av = sum(ij^2 for ij in τ_xx_ij) * 0.25
    τ_yy2_av = sum(ij^2 for ij in τ_yy_ij) * 0.25
    τ_zz2_av = sum(ij^2 for ij in τ_zz_ij) * 0.25
    τII = √(0.5 * (τ_xx2_av + τ_yy2_av + τ_zz2_av) + τ_yz^2 + τ_xz^2 + τ_xy^2)

    @test τII == second_invariant_staggered(τ_xx_ij, τ_yy_ij, τ_zz_ij, τ_yz, τ_xz, τ_xy)

    ## ELASTIC STRESS ROTATIONS
    dt = 1.0

    # 2D
    ω = 0.5
    # collocated grid
    τ = 1.0, 1.5, 2.0
    τ_rot = rotate_elastic_stress(ω, τ, dt)
    @test all(τ_rot .≈ (-0.5680175460828278, 3.068017546082828, 0.8702368655343053))
    # staggered grid
    τ = 1.0, 1.5, (1.5, 1.5, 2.5, 2.5)
    τ_rot = rotate_elastic_stress(ω, τ, dt)
    @test all(τ_rot .≈ (-0.5680175460828278, 3.068017546082828, 0.8702368655343053))

    # 3D
    ω = 0.25, 0.5, 0.75
    # collocated grid
    τ = 1.0, 1.5, 2.0, 3.0, 4.0, 5.0
    τ_rot = rotate_elastic_stress(ω, τ, dt)
    @test all(
        τ_rot .≈ (
            -0.6334717907929696,
            4.273905166156677,
            0.8595666246362923,
            3.453565065782815,
            3.7179652749210286,
            4.262794766379919,
        ),
    )
    # a rigid rotation must preserve the second invariant of the stress tensor
    @test second_invariant(τ_rot...) ≈ second_invariant(τ...)
    # staggered grid
    τyz = 2.5, 2.5, 3.5, 3.5
    τxz = 3.5, 3.5, 4.5, 4.5
    τxy = 4.5, 4.5, 5.5, 5.5
    τ = 1.0, 1.5, 2.0, τyz, τxz, τxy
    τ_rot = rotate_elastic_stress(ω, τ, dt)
    @test all(
        τ_rot .≈ (
            -0.6334717907929696,
            4.273905166156677,
            0.8595666246362923,
            3.453565065782815,
            3.7179652749210286,
            4.262794766379919,
        ),
    )

    # Zero vorticity leaves the stress unrotated. Both vorticity branches return an
    # `SVector`, so the result type does not depend on the value of ω. See #345.
    τ0 = (1.0, 2.0, 3.0, 0.1, 0.2, 0.3)
    @test Tuple(@inferred GeoParams.rotate_elastic_stress3D((0.0, 0.0, 0.0), τ0, dt)) == τ0
    @test Tuple(@inferred GeoParams.rotate_elastic_stress3D((0.0, 0.0, 0.0), SVector(τ0), dt)) == τ0

    # The rotation axis carries the precision of the input rather than widening it.
    τ32 = Float32.(τ0)
    @test eltype(@inferred GeoParams.rotate_elastic_stress3D((0.5f0, -0.4f0, 0.2f0), τ32, 1.0f-3)) == Float32
    @test eltype(@inferred GeoParams.rotate_elastic_stress3D((0.0f0, 0.0f0, 0.0f0), τ32, 1.0f-3)) == Float32

    # With inputs of different precisions, both vorticity branches return the promoted one.
    for ω in ((0.0, 0.0, 0.0), (0.5, -0.4, 0.2)), dt in (1.0f0, 1.0)
        @test eltype(@inferred GeoParams.rotate_elastic_stress3D(ω, τ32, dt)) == Float64
        @test eltype(@inferred GeoParams.rotate_elastic_stress3D(Float32.(ω), τ32, dt)) == typeof(dt)
    end
    # A `Vector` is rotated for every vorticity.
    @test GeoParams.rotate_elastic_stress3D([0.0, 0.0, 0.0], collect(τ0), dt) == collect(τ0)

    # Both rotations reproduce the Jaumann update τ ← R τ Rᵀ with R = exp(W dt) and
    # W = ½(∇v − ∇vᵀ), for a velocity field v = (γ y, 0, 0).
    γ, dt = 0.2, 1.0
    W = [0 γ / 2 0; -γ / 2 0 0; 0 0 0]
    R = exp(W * dt)
    T = [1.0 0.3 0.0; 0.3 -0.5 0.0; 0.0 0.0 -0.5]
    Tj = R * T * R'
    # 2D: ω = ½(∂vy/∂x − ∂vx/∂y)
    @test all(GeoParams.rotate_elastic_stress2D(-γ / 2, (T[1, 1], T[2, 2], T[1, 2]), dt) .≈ (Tj[1, 1], Tj[2, 2], Tj[1, 2]))
    # 3D: ω = ∇ × v
    τ3 = (T[1, 1], T[2, 2], T[3, 3], T[2, 3], T[1, 3], T[1, 2])
    @test all(GeoParams.rotate_elastic_stress3D((0.0, 0.0, -γ), τ3, dt) .≈ (Tj[1, 1], Tj[2, 2], Tj[3, 3], Tj[2, 3], Tj[1, 3], Tj[1, 2]))
end


dt = 1.0
# 2D
ω = 0.5
# collocated grid
τxx, τyy, τxy = 1.0, 1.5, 2.0

@testset "second invariant: SMatrix & staggered" begin
    # SMatrix dispatch
    A = @SMatrix [1.0 2.0; 2.0 3.0]
    # 2×2 tensors include the plane-strain τzz = -τxx - τyy, like the Voigt form
    @test GeoParams.doubledot(A, A) ≈ sum(A .* A) + (-1.0 - 3.0)^2
    @test GeoParams.second_invariant(A) ≈ second_invariant((1.0, 3.0, 2.0))
    @test GeoParams.second_invariant(Matrix(A)) ≈ second_invariant((1.0, 3.0, 2.0))
    B = @SMatrix [1.0 2.0 0.5; 2.0 3.0 0.1; 0.5 0.1 -4.0]
    @test GeoParams.second_invariant(B) ≈ second_invariant((1.0, 3.0, -4.0, 0.1, 0.5, 2.0))
    @test GeoParams.second_invariant(Matrix(B)) ≈ second_invariant((1.0, 3.0, -4.0, 0.1, 0.5, 2.0))
    # identity fallbacks
    M = [1.0 2.0; 3.0 4.0]
    @test voigt2tensor(M) === M
    @test GeoParams.staggered_tensor_average(5.0) == 5.0
    # staggered: off-diagonals given per cell-center (NTuple{4}) — regression values
    t4 = (0.1, 0.2, 0.3, 0.4)
    @test GeoParams.second_invariant(1.0, 2.0, t4) ≈ 2.659887215654077 rtol = 1.0e-12        # 2D
    @test GeoParams.second_invariant(1.0, 2.0, 3.0, t4, t4, t4) ≈ 2.6879360111431225 rtol = 1.0e-12  # 3D diag scalars
    @test GeoParams.second_invariant(t4, 2 .* t4, 3.0) === GeoParams.second_invariant_staggered(t4, 2 .* t4, 3.0)       # 2D off-diag scalar
    @test GeoParams.second_invariant((1.0, 1.0, 1.0, 1.0), (2.0, 2.0, 2.0, 2.0), 3.0) ≈ second_invariant(1.0, 2.0, 3.0)
    @test GeoParams.second_invariant(t4, t4, t4, 0.1, 0.2, 0.3) ≈ 0.5024937810560446 rtol = 1.0e-12   # 3D off-diag scalars
end
