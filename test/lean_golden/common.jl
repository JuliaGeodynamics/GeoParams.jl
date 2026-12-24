# Golden vectors written by `lake env lean --run Golden.lean` from the Lean specification in
# `lean/`. Values are stored as the hex bits of Float64, so they round-trip exactly.
function read_golden(name)
    lines = readlines(joinpath(@__DIR__, name))
    header = Tuple(Symbol.(split(lines[1], ',')))
    return map(lines[2:end]) do line
        vals = map(s -> reinterpret(Float64, parse(UInt64, s)), split(line, ','))
        NamedTuple{header}(Tuple(vals))
    end
end

const RTOL = 1.0e-12

# Results that cancel to zero in exact arithmetic need an absolute tolerance
# relative to the magnitude of the inputs.
close_to(x, y, scale) = isapprox(x, y; rtol = RTOL, atol = RTOL * scale)
