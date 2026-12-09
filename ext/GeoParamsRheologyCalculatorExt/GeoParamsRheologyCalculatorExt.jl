module GeoParamsRheologyCalculatorExt

using GeoParams
import GeoParams: to_rcmodel, compute_τII_rc
using RheologyCalculator
const RC = RheologyCalculator
const RM = RheologyCalculator.RheologyModels

to_rcmodel(x, args::NamedTuple = (;)) =
    throw(ArgumentError("$(nameof(typeof(x))) has no RheologyCalculator equivalent"))

include("viscous.jl")
include("elastic_plastic.jl")
include("composite.jl")
include("solve.jl")

end
