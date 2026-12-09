# A single element is solved as a one-element series model.
_composite(m::Union{RC.SeriesModel, RC.ParallelModel}) = m
_composite(m) = RC.SeriesModel(m)

_nsprings(r) = Int(r isa RC.AbstractElasticity)
_nsprings(c::Union{RC.SeriesModel, RC.ParallelModel}) =
    sum(_nsprings, c.leafs; init = 0) + sum(_nsprings, c.branches; init = 0)

function compute_τII_rc(c, εII, args; kwargs...)
    model = _composite(to_rcmodel(c, args))
    keys = RC.x_keys(model)
    iτ = findfirst(==(:τ), keys)
    P = get(args, :P, zero(εII))

    # RheologyCalculator takes one stress and pressure history per spring; GeoParams
    # carries a single `τII_old` and `P_old`, which every spring receives.
    nsprings = _nsprings(model)
    nsprings > 0 && !haskey(args, :dt) &&
        throw(ArgumentError("args must contain the time step `dt` for a rheology with elasticity"))
    τ0 = ntuple(_ -> get(args, :τII_old, zero(εII)), nsprings)
    P0 = ntuple(_ -> get(args, :P_old, P), nsprings)

    # Unknowns of the model, such as `P` with compressible elasticity, are solved for and
    # cannot also be prescribed.
    others = Base.structdiff(merge(args, (; τ0, P0)), NamedTuple{keys})
    vars = (; ε = εII, θ = get(args, :θ, zero(εII)))
    x0 = RC.initial_guess_x(model, vars, (; τ = zero(εII), P), others)

    # Residuals are scaled by the stress and strain-rate magnitudes so that the solver
    # tolerances hold for dimensional as well as nondimensional inputs. The strain-rate
    # residual at the seed carries the elastic history, which sets the scale when `εII`
    # alone is zero (stress relaxation).
    r0 = RC.compute_residual(model, x0, vars, others)
    xnorm0 = RC.normalisation_x(model, x0[iτ], max(abs(εII), abs(r0[iτ])))
    sol = RC.solve(model, x0, vars, others; xnorm0, kwargs...)
    return sol.x[iτ]
end
