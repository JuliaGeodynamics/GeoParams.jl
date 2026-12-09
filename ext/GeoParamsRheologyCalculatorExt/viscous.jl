# GeoParams flow laws enter RheologyCalculator through a wrapper that keeps the GeoParams
# law (including its `Apparatus` tensor correction) and evaluates it on RheologyCalculator's
# keyword arguments.
struct GPViscous{L} <: RC.AbstractViscosity
    law::L
end

to_rcmodel(law::Union{AbstractCreepLaw, CustomRheology}, args::NamedTuple = (;)) = GPViscous(law)

RC.series_state_functions(::GPViscous) = (RC.compute_strain_rate,)
RC.parallel_state_functions(::GPViscous) = (RC.compute_stress,)

RC.compute_strain_rate(w::GPViscous; τ = 0, kwargs...) = compute_εII(w.law, τ, values(kwargs))
RC.compute_stress(w::GPViscous; ε = 0, kwargs...) = compute_τII(w.law, ε, values(kwargs))
RC.compute_viscosity(w::GPViscous; ε = 0, kwargs...) = compute_viscosity_εII(w.law, ε, values(kwargs))
RC.compute_viscosity_parallel(w::GPViscous; τ = 0, kwargs...) = compute_viscosity_τII(w.law, τ, values(kwargs))

RC.viscosity_depends_on_state(w::GPViscous) = islinear(w.law) isa NonLinearRheologyTrait
