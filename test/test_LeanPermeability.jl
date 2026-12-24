using Test, GeoParams
using Unitful: @u_str
include("lean_golden/common.jl")

@testset "Lean conformance: Permeability" begin
    laws = (
        (
            HazenPermeability(),
            HazenPermeability(; C = 6.5e-4, D10 = 2.5e-3m),
            HazenPermeability(; C = 0.0),
        ),
        (
            PowerLawPermeability(),
            PowerLawPermeability(; c = 2.0, k0 = 3.0e-11m^2, ϕ = 0.3, n = 2.5),
            PowerLawPermeability(; c = 0.5, k0 = 1.0e-10m^2, ϕ = 0.05, n = 1),
            PowerLawPermeability(; c = 2.0, k0 = 1.0e-13m^2, ϕ = 0.2, n = 0),
            PowerLawPermeability(; c = 0.0),
        ),
        (
            CarmanKozenyPermeability(),
            CarmanKozenyPermeability(; c = 2.0e-10m^2, ϕ0 = 0.3, n = 2.5),
            CarmanKozenyPermeability(; c = 1.0e-13m^2, ϕ0 = 0.05, n = 1),
            CarmanKozenyPermeability(; c = 1.0e-13m^2, ϕ0 = 0.2, n = 0),
            CarmanKozenyPermeability(; c = 0.0m^2, ϕ0 = 0.2, n = 2),
        ),
    )
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    k_char = ustrip(dimensionalize(1.0, m^2, CD))
    for (; law, set, phi, value) in read_golden("Permeability.csv")
        p = laws[Int(law)][Int(set)]
        args = (; ϕ = phi)
        @test compute_permeability(p, args) ≈ value rtol = RTOL
        @test compute_permeability(nondimensionalize(p, CD), args) * k_char ≈ value rtol = RTOL
        # A porosity with a unit gives a permeability with a unit.
        law == 1 && continue
        @test ustrip(m^2, compute_permeability(p, (; ϕ = 100phi * u"percent"))) ≈ value rtol = RTOL
    end
end
