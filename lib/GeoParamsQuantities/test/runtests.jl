using Test
using GeoParamsQuantities
using Unitful

@testset "GeoParamsQuantities" begin
    include("backend.jl")
    include("geo_unit.jl")
    include("units.jl")
    include("constructors.jl")
    include("nondimensionalize.jl")
    include("display.jl")
    include("arithmetic.jl")
    include("dimensionalize.jl")
    include("type_stability.jl")
    include("quality.jl")
end
