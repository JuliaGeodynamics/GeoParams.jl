# Plasticity

Plasticity is a non-linear rheology that is activated once stresses exceed a certain yield criteria.

## Implemented laws
The following plastic law are implemented:
```@docs
GeoParams.MaterialParameters.ConstitutiveRelationships.DruckerPrager
GeoParams.MaterialParameters.ConstitutiveRelationships.DruckerPrager_regularised
GeoParams.MaterialParameters.ConstitutiveRelationships.DruckerPragerCap
```

For `DruckerPragerCap`, strain softening of cohesion scales tensile strength `pT` by the same ratio. This keeps the tensile cap geometry consistent as cohesion weakens.

## Computational routines
Usually, plasticity should be defined as part of a `CompositeRheology` structure and calculations can be done as with all other rheology computations by using `compute_τII`.
