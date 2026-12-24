using Test, GeoParams
include("lean_golden/common.jl")

@testset "Lean conformance: Heating" begin
    CD = GEO_units(; viscosity = 1.0e21, length = 100km, temperature = 800C, stress = 50MPa)
    tensor(row, name, n) = ntuple(i -> row[Symbol(name, i)], n)
    # the tuple `(x..., x[end])` or `(x..., x[4:6]...)` of all components
    full(x::NTuple{3}) = (x..., x[3])
    full(x::NTuple{6}) = (x..., x[4:6]...)
    full(x) = x
    for row in read_golden("Heating.csv")
        (; law, n, p, value) = row
        if law == 1
            H_0, z_0, z = row.a1, row.a2, row.a3
            heat = ExpDepthDependentRadioactiveHeat(; H_0 = H_0 * Watt / m^3, h_r = p * m, z_0 = z_0 * m)
            @test compute_radioactive_heat(heat, (; z)) ≈ value rtol = RTOL
            @test only(compute_radioactive_heat(heat, [z])) ≈ value rtol = RTOL
            @test ustrip(Watt / m^3, compute_radioactive_heat(heat, (; z = z * m))) ≈ value rtol = RTOL
            scaled = compute_radioactive_heat(nondimensionalize(heat, CD), (; z = nondimensionalize(z * m, CD)))
            @test scaled * ustrip(dimensionalize(1.0, Watt / m^3, CD)) ≈ value rtol = RTOL
        else
            heating = ConstantShearheating(p)
            τ, ε, ε_el = (tensor(row, name, Int(n)) for name in ("a", "b", "c"))
            elastic = law == 3 ? (ε_el,) : ()
            H(args...) = compute_shearheating(heating, args...)
            @test close_to(H(τ, ε, elastic...), value, 1)
            # the types of the entries of a tuple may differ
            @test close_to(H((Base.front(τ)..., big(last(τ))), ε, elastic...), value, 1)
            # vectors hold all components
            @test close_to(H(map(collect ∘ full, (τ, ε, elastic...))...), value, 1)
            arrays = map(x -> map(v -> [v], x), (τ, ε, elastic...))
            H_s = [NaN]
            compute_shearheating!(H_s, heating, arrays...)
            @test close_to(only(H_s), value, 1)
            stress, rate = ustrip(dimensionalize(1.0, Pa, CD)), ustrip(dimensionalize(1.0, s^-1, CD))
            scaled = compute_shearheating(
                nondimensionalize(heating, CD), τ ./ stress, ε ./ rate, map(x -> x ./ rate, elastic)...
            )
            @test close_to(scaled * stress * rate, value, 1)
        end
    end
end
