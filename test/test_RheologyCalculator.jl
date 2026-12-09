using Test
using GeoParams
using RheologyCalculator
using ForwardDiff
const RC = RheologyCalculator
const RM = RheologyCalculator.RheologyModels

@testset "RheologyCalculator extension" begin
    @test Base.get_extension(GeoParams, :GeoParamsRheologyCalculatorExt) !== nothing
    @test_throws "has no RheologyCalculator equivalent" to_rcmodel(ConstantDensity())
end
