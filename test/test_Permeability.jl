using Test, GeoParams, StaticArrays, LaTeXStrings, ForwardDiff

@testset "Permeability.jl" begin

    # Make sure that structs are isbits
    x = ConstantPermeability()
    @test isbits(x)
    @test param_info(x).Equation === L"k = cst"
    str = sprint(show, x)
    @test occursin("Constant permeability", str)
    @test isdimensional(x) === true
    @test repr("text/plain", x) isa String

    x = HazenPermeability()
    @test isbits(x)
    @test param_info(x).Equation === L"k = C \cdot D_{10}^2"
    @test sprint(show, x) == "Hazen permeability: k = C * D10^2; C=1.0; D10=0.0001"
    @test isdimensional(x) === true

    x = PowerLawPermeability()
    @test isbits(x)
    @test param_info(x).Equation === L"k = c \cdot k_0 \cdot \phi^n"
    @test sprint(show, x) == "Power-law permeability: k = c* k0 * ϕ^n; c = 1.0, k0=1.0e-12; n=3.0"
    @test isdimensional(x) === true

    x = CarmanKozenyPermeability()
    @test isbits(x)
    @test param_info(x).Equation === L"k = c \left(\frac{\phi}{\phi_0}\right)^n"
    @test sprint(show, x) == "Carman-Kozeny permeability: k = c * (ϕ / ϕ0)^n; c=1.0; ϕ0=0.01; n=3.0"
    @test isdimensional(x) === true
    @test isdimensional(nondimensionalize(x, GEO_units())) === false

    # Test the permeability calculations with units
    x1 = ConstantPermeability(; k = 1.0e-12m^2)
    @test x1.k.val == 1.0e-12
    @test GeoParams.get_k(x1) == 1.0e-12
    @test compute_permeability(x1) ≈ 1.0e-12

    # in-place fill for a single ConstantPermeability struct
    karr = zeros(3)
    compute_permeability!(karr, x1)
    @test all(karr .≈ 1.0e-12)

    x2 = HazenPermeability(; C = 1.0, D10 = 1.0e-4m)
    args = (; ϕ = 0.4)
    @test compute_permeability(x2, args) ≈ 1.0 * (0.1e-3)^2
    @test x2() ≈ 1.0 * (0.1e-3)^2

    x3 = PowerLawPermeability(; c = 1.0, k0 = 1.0e-12m^2, n = 3)
    args = (; ϕ = 0.4)
    @test compute_permeability(x3, args) ≈ 1.0 * 1.0e-12 * (0.4)^3
    @test x3(args) ≈ 1.0 * 1.0e-12 * (0.4)^3

    x4 = CarmanKozenyPermeability(; c = 1.0, ϕ0 = 0.3, n = 3)
    args = (; ϕ = 0.4)
    @test compute_permeability(x4, args) ≈ 1.0 * (0.4 / 0.3)^3
    @test x4(args) ≈ 1.0 * (0.4 / 0.3)^3

    # Test the permeability calculations with non-dimensionalized units
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 1000km)
    x1 = nondimensionalize(x1, CharUnits_GEO)
    @test x1.k.val ≈ 1.0e-24

    x2 = nondimensionalize(x2, CharUnits_GEO)
    @test x2.C.val ≈ 1.0
    @test x2.D10.val ≈ 1.0e-10

    x3 = nondimensionalize(x3, CharUnits_GEO)
    @test x3.k0.val ≈ 1.0e-24

    x4 = nondimensionalize(x4, CharUnits_GEO)
    @test x4.c.val ≈ 1.0


    # Define material parameters with different permeability parameterizations
    Mat_tup = (
        SetMaterialParams(;
            Name = "Mantle", Phase = 1, Permeability = ConstantPermeability(; k = 1.0e-12m^2)
        ),
        SetMaterialParams(; Name = "Crust", Phase = 2, Permeability = HazenPermeability(; C = 1.0, D10 = 1.0e-4m)),
        SetMaterialParams(;
            Name = "UpperCrust",
            Phase = 3,
            Permeability = PowerLawPermeability(; c = 1.0, k0 = 1.0e-12m^2, n = 3, ϕ = 0.1),
            Density = PT_Density(),
        ),
        SetMaterialParams(; Name = "LowerCrust", Phase = 4, Permeability = CarmanKozenyPermeability(; c = 1.0, ϕ0 = 0.3, n = 3), Density = PT_Density()),
    )

    n = 100
    Phases = ones(Int64, n, n, n)
    Phases[:, :, 20:end] .= 2
    Phases[:, :, 50:end] .= 3
    Phases[:, :, 70:end] .= 4

    ϕ = fill(1.0e-2, size(Phases))
    T = fill((800 + 273.15), size(Phases))
    P = fill(10, size(Phases))
    args = (P = P, T = T)

    @test compute_permeability(Mat_tup, Phases[1], args) == 1.0e-12

    compute_permeability!(ϕ, Mat_tup, Phases, args)

    @test sum(ϕ) / n^3 ≈ 1.1484481671481687e-5  # Adjust this value based on expected results

    # Test PhaseRatio and StaticArrays PhaseRatios as input
    args = (P = 0.0, T = 1000.0 + 273.15)
    PhaseRatio = (0.25, 0.25, 0.25, 0.25)
    @test compute_permeability_ratio(PhaseRatio, Mat_tup, args) == 9.26175950925951e-6 # Adjust this value based on expected results

    SvPhaseRatio = SA[0.25, 0.25, 0.25, 0.25]
    @test compute_permeability_ratio(SvPhaseRatio, Mat_tup, args) == 9.26175950925951e-6  # Adjust this value based on expected results

    # No_MaterialParam fallback + ConstantPermeability `(s)(args)` form + in-place w/ args
    @test compute_permeability(GeoParams.No_MaterialParam{Float64}()) == 0.0
    xc = ConstantPermeability(; k = 1.0e-12m^2)
    @test xc((;)) ≈ 1.0e-12          # callable with an args NamedTuple
    kk = zeros(3)
    compute_permeability!(kk, xc, (;))
    @test all(kk .≈ 1.0e-12)

    # "empty" permeability routine for a phase without a permeability field
    nmp = GeoParams.No_MaterialParam{Float64}()
    @test compute_permeability(nmp) == 0.0
    @test compute_permeability!(zeros(3), nmp) == 0.0

    @testset "constructors reject parameters outside the domain" begin
        for (law, valid, invalid) in (
                (HazenPermeability, (; C = 0.0, D10 = 0.0m), (; C = -1.0, D10 = -1.0e-4m)),
                (PowerLawPermeability, (; c = 0.0, k0 = 0.0m^2, n = 0), (; c = -1.0, k0 = -1.0e-12m^2, n = -1)),
                (CarmanKozenyPermeability, (; c = 0.0m^2, n = 0), (; c = -1.0m^2, n = -1, ϕ0 = 0.0)),
            )
            for name in keys(valid)
                @test law(; valid[(name,)]...) isa law
            end
            for (name, v) in pairs(invalid), x in (v, NaN * oneunit(v), Inf * oneunit(v))
                @test_throws ArgumentError law(; NamedTuple{(name,)}((x,))...)
                @test_throws "$(nameof(law)) requires a finite $name" law(; NamedTuple{(name,)}((x,))...)
            end
        end
        @test_throws "requires a finite ϕ0 > 0; got ϕ0 = -0.1" CarmanKozenyPermeability(; ϕ0 = -0.1)
        @test_throws "requires a finite ϕ0 > 0" CarmanKozenyPermeability(1.0m^2, 0.0, 3)
    end

    @testset "the stored porosity of PowerLawPermeability is not read" begin
        for ϕ in (0.01, 0.1, 0.5)
            x = PowerLawPermeability(; ϕ)
            @test compute_permeability(x, (; ϕ = 0.2)) ≈ 1.0e-12 * 0.2^3
            @test compute_permeability(x, (;)) ≈ 1.0e-12 * 0.01^3
        end
    end

    @testset "PowerLawPermeability derivative at zero porosity" begin
        # d/dϕ of c k0 ϕ^n is c k0 n ϕ^(n - 1), for integer n and others
        for n in (2.5, 3)
            k = PowerLawPermeability(; n)
            for ϕ in (0.0, 0.2)
                @test ForwardDiff.derivative(ϕ -> k(; ϕ), ϕ) ≈ 1.0e-12 * n * ϕ^(n - 1)
            end
        end
    end
end

@testset "no permeability law" begin
    none = No_MaterialParam()
    args = (; ϕ = 0.1)
    @test compute_permeability(none) === compute_permeability(none, args) === 0.0
    for a in ((), (args,))
        k = fill(NaN, 3)
        @test compute_permeability!(k, none, a...) === nothing
        @test k == zeros(3)
    end

    phase = SetMaterialParams(; Phase = 1, Density = PT_Density())
    with_law = SetMaterialParams(; Phase = 2, Permeability = ConstantPermeability())
    message = "a phase has no permeability law"
    k, ϕ = zeros(2), fill(0.1, 2)
    @test_throws message compute_permeability(phase, args)
    @test_throws message compute_permeability((phase, with_law), 1, args)
    @test_throws message compute_permeability!(k, (phase, with_law), [2, 1], (; ϕ))
    @test_throws message compute_permeability_ratio((0.5, 0.5), (phase, with_law), args)
    @test compute_permeability((phase, with_law), 2, args) == 1.0e-12
end
