# Strain rates add in a `CompositeRheology` and stresses add in a `Parallel`, the same
# composition rules as RheologyCalculator's `SeriesModel` and `ParallelModel`.
to_rcmodel(c::CompositeRheology, args::NamedTuple = (;)) =
    RC.SeriesModel(map(e -> to_rcmodel(e, args), c.elements)...)

to_rcmodel(p::Parallel, args::NamedTuple = (;)) =
    RC.ParallelModel(map(e -> to_rcmodel(e, args), p.elements)...)

function to_rcmodel(m::MaterialParams, args::NamedTuple = (;))
    isempty(m.CompositeRheology) &&
        throw(ArgumentError("MaterialParams without a CompositeRheology has no RheologyCalculator equivalent"))
    return to_rcmodel(m.CompositeRheology[1], args)
end
