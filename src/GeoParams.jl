"""
    module GeoParams

Typical geodynamic simulations involve a large number of material parameters that have units that are often inconvenient to be directly used in numerical models
This package has two main features that help with this:
- Create a nondimensionalization object, which can be used to transfer dimensional to non-dimensional parameters (usually better for numerical solvers)
- Create an object in which you can specify material parameters employed in the geodynamic simulations

The material parameter object is designed to be extensible and can be passed on to the solvers, such that new creep laws or features can be readily added.
We also implement some typically used creep law parameters, together with tools to plot them versus and compare our results with those of published papers (to minimize mistakes).
"""
module GeoParams

using Parameters         # helps setting default parameters in structures
using Unitful            # Units
using BibTeX             # references of creep laws
using StaticArrays
using LinearAlgebra
using ForwardDiff
using MuladdMacro

import Base: getindex

# Scalars and Symbols index to themselves, so the compute routines (and downstream packages such
# as JustRelax) can index array-valued and scalar arguments alike.
for T in (:Real, :Symbol)
    @eval begin
        Base.getindex(val::$(T), I::Vararg{Integer, N}) where {N} = val
        Base.getindex(val::$(T), I::Integer) = val
    end
end

export @u_str,
    uconvert,
    unit,
    ustrip,
    NoUnits, #  Units
    GeoUnit,
    GeoUnits,
    GEO_units,
    SI_units,
    NO_units,
    AbstractGeoUnit,
    nondimensionalize,
    dimensionalize,
    dimensionalize_and_strip,
    @dimstrip,
    superscript,
    upreferred,
    GEO,
    SI,
    NONE,
    isDimensional,
    Value,
    NumValue,
    unpack_units,
    Unit,
    UnitValue,
    isdimensional,
    km,
    m,
    cm,
    mm,
    μm,
    Myr,
    yr,
    s,
    GPa,
    MPa,
    Pa,
    bar,
    kbar,
    Pas,
    K,
    C,
    g,
    kg,
    mol,
    J,
    kJ,
    Watt,
    μW,
    Quantity

#
"""
    AbstractMaterialParam

Supertype of every individual material property parameterization (density, elasticity,
viscosity, conductivity, …). Concrete subtypes are callable and evaluate the property they
describe.
"""
abstract type AbstractMaterialParam end

"""
    AbstractMaterialParamsStruct

Supertype of the per-phase container that bundles all `AbstractMaterialParam`s belonging to a
single material phase (see `MaterialParams`).
"""
abstract type AbstractMaterialParamsStruct end

"""
    AbstractPhaseDiagramsStruct <: AbstractMaterialParam

Supertype of material parameters obtained by interpolating a precomputed phase diagram lookup
table as a function of pressure and temperature.
"""
abstract type AbstractPhaseDiagramsStruct <: AbstractMaterialParam end

"""
    AbstractConstitutiveLaw{T} <: AbstractMaterialParam

Supertype of the constitutive laws that relate stress and strain rate (creep laws, elasticity,
plasticity). `T` is the numeric element type.
"""
abstract type AbstractConstitutiveLaw{T} <: AbstractMaterialParam end

"""
    AbstractComposite <: AbstractMaterialParam

Supertype of composite rheologies that combine several constitutive laws (see
[`CompositeRheology`](@ref) and [`Parallel`](@ref)).
"""
abstract type AbstractComposite <: AbstractMaterialParam end

function PerpleX_LaMEM_Diagram end                                         # necessary as we already use this function in Units, but only define it later in PhaseDiagrams

"""
    param_info(s::AbstractMaterialParam) -> MaterialParamsInfo

Returns a `MaterialParamsInfo` describing the parameterization `s`: its governing equation (as a
`LaTeXString`) and, where available, a comment and BibTeX reference. Each concrete
material-parameter type provides its own method.
"""
function param_info end
export AbstractMaterialParam, AbstractMaterialParamsStruct, AbstractPhaseDiagramsStruct

include("Utils.jl")
export value_and_partial

include("TensorAlgebra/TensorAlgebra.jl")
export second_invariant, second_invariant_staggered, rotate_elastic_stress

# note that this throws a "Method definition warning regarding superscript"; that is expected & safe
#  as we add a nicer way to create output of superscripts. I have been unable to get rid of this warning,
#  as I am indeed redefining a method originally defined in Unitful
include("Units.jl")
using .Units
export @unpack_units, @unpack_val
export precision_of, convert_precision
export compute_units, udim

include("Interpolations.jl")
using .Interpolations
export LinearInterpolator, interpolate_field

# Define Material Parameter structure
include("MaterialParameters.jl")
using .MaterialParameters
export MaterialParams, SetMaterialParams, No_MaterialParam, MaterialParamsInfo

# Phase Diagrams
using .MaterialParameters.PhaseDiagrams
export PhaseDiagram_LookupTable, PerpleX_LaMEM_Diagram, MAGEMin_Diagram, MAGEMin_LookupTable

# Density
using .MaterialParameters.Density
export compute_density, # computational routines
    compute_density!,
    param_info,
    AbstractDensity,
    ConduitDensity,
    ConstantDensity,
    PT_Density,
    Compressible_Density,
    T_Density,
    Vector_Density,
    PhaseDiagram_LookupTable,
    MeltDependent_Density,
    BubbleFlow_Density,
    GasPyroclast_Density,
    RedlichKwong_Density,
    IdealGas_Density,
    HalbachChatterjee_Density,
    ThreePhase_Density,
    Melt_DensityX,
    compute_density_ratio

# Constitutive relationships laws
using .MaterialParameters.ConstitutiveRelationships
export AxialCompression, SimpleShear, Invariant

#       Calculation routines
export dεII_dτII,
    dτII_dεII,
    dεII_dτII_AD,
    dτII_dεII_AD,
    dεvol_dp,
    dp_dεvol,
    compute_εII!,
    compute_εII,
    compute_εII_AD,
    compute_τII!,
    compute_τII,
    compute_τII_AD,
    compute_εvol!,
    compute_εvol,
    compute_p!,
    compute_p,
    CorrectionFactor,
    remove_tensor_correction,
    isvolumetric,

    #       Viscous creep laws
    AbstractCreepLaw,
    LinearViscous,
    LinearMeltViscosity,
    ViscosityPartialMelt_Costa_etal_2009,
    GiordanoMeltViscosity,
    MeltWeakening,
    PowerlawViscous,
    ArrheniusType,
    HerschelBulkley,
    Suspension,
    Roscoe1952_Crystals,
    Mueller2010_Crystals,
    IshiiZuber1979_Bubbles,
    Mader2013_Bubbles,
    Vona2011_Crystals,
    compute_relative_viscosity,
    CustomRheology,
    DislocationCreep,
    SetDislocationCreep,
    DiffusionCreep,
    SetDiffusionCreep,
    GrainBoundarySliding,
    SetGrainBoundarySliding,
    VolumeBoundaryDiffusionCreep,
    SetVolumeBoundaryDiffusionCreep,
    PeierlsCreep,
    SetPeierlsCreep,
    NonLinearPeierlsCreep,
    SetNonLinearPeierlsCreep,
    Transform_DislocationCreep,
    Transform_DiffusionCreep,
    Transform_GrainBoundarySliding,
    Transform_VolumeBoundaryDiffusionCreep,
    Transform_PeierlsCreep,
    Transform_NonLinearPeierlsCreep,
    Peierls_stress_iterations,

    #       Elasticity
    AbstractElasticity,
    ConstantElasticity,
    SetConstantElasticity,
    effective_εII,
    iselastic,
    get_shearmodulus,
    get_bulkmodulus,

    #       softening
    AbstractSoftening,
    NoSoftening,
    LinearSoftening,
    NonLinearSoftening,
    DecaySoftening,

    #       Plasticity
    AbstractPlasticity,
    compute_yieldfunction,
    compute_yieldfunction!,
    compute_flowpotential,
    compute_flowpotential!,
    DruckerPrager,
    DruckerPrager_regularised,
    DruckerPragerCap,
    compute_plasticpotentialDerivative,
    ∂Q∂τ,
    ∂Q∂P, ∂Q∂τII,
    ∂F∂τII, ∂F∂P, ∂F∂λ,

    #       Composite rheologies
    AbstractConstitutiveLaw,
    AbstractComposite,
    computeViscosity_εII,
    computeViscosity_εII_AD,
    local_iterations_εII,
    local_iterations_εII_AD,
    local_iterations_τII,
    local_iterations_τII_AD,
    InverseCreepLaw,
    CompositeRheology,
    Parallel,
    create_rheology_string, print_rheology_matrix,
    compute_εII_harmonic, compute_τII_AD,
    isplastic, isvolumetricplastic,
    compute_p_τII,
    local_iterations_εvol,
    compute_p_harmonic

# Constitutive relationships laws
include("StressComputations/StressComputations.jl")
export compute_τij, compute_p_τij, compute_τij_stagcenter!, compute_p_τij_stagcenter!, compute_τij!, compute_p_τij!

include("Rheology_Utils.jl")
export time_τII_0D, time_τII_0D!, time_p_τII_0D, time_p_τII_0D!

include("Viscosity/Viscosity.jl")
export compute_viscosity_εII,
    compute_viscosity_τII,
    compute_elastoviscosity,
    compute_elastoviscosity_εII,
    compute_elastoviscosity_τII,
    compute_viscosity,
    compute_elasticviscosity

# Gravitational Acceleration
using .MaterialParameters.GravitationalAcceleration
export compute_gravity, # computational routines
    ConstantGravity,
    DippingGravity


using .MaterialParameters.ChemicalDiffusion
export AbstractChemicalDiffusion,
    DiffusionData,
    MeltMulticompDiffusionData,
    compute_D,
    compute_D!,
    compute_λ,
    compute_λ!,
    SetChemicalDiffusion,
    SetMulticompChemicalDiffusion,
    Transform_ChemicalDiffusion


export Rutile,
    Garnet,
    Olivine,
    Melt

# Energy parameters: Heat Capacity, Thermal conductivity, latent heat, radioactive heat
using .MaterialParameters.HeatCapacity
export compute_heatcapacity,
    compute_heatcapacity!, compute_enthalpy, ConstantHeatCapacity, T_HeatCapacity_Whittington, T_HeatCapacity_Moitra, T_HeatCapacity_Moitra_smoothed, ThreePhase_HeatCapacity, Latent_HeatCapacity, Vector_HeatCapacity

using .MaterialParameters.Conductivity
export compute_conductivity,
    compute_conductivity!,
    ConstantConductivity,
    T_Conductivity_Whittington,
    T_Conductivity_Whittington_parameterised,
    TP_Conductivity,
    T_Conductivity_Moitra,
    T_Conductivity_Moitra_smoothed,
    IAPWS_H2O_Conductivity,
    GasMixture_Conductivity,
    Maxwell_Conductivity,
    Set_TP_Conductivity

using .MaterialParameters.LatentHeat
export compute_latent_heat, compute_latent_heat!, ConstantLatentHeat

using .MaterialParameters.RadioactiveHeat
export compute_radioactive_heat,
    compute_radioactive_heat!, ConstantRadioactiveHeat, ExpDepthDependentRadioactiveHeat

using .MaterialParameters.Shearheating
export compute_shearheating!, compute_shearheating, ConstantShearheating

# Add TAS classification
include("./RockClassification/TASclassification.jl")
using .TASclassification
export TASclassificationData, computeTASclassification, retrieveTASrockType

# Add zircon saturation parameterizations
include("./ZirconAge/ZirconAges.jl")
using .ZirconAges
export ZirconAgeData,
    compute_zircon_age_PDF,
    compute_zircons_Ttpath,
    zircon_age_PDF,
    compute_zircons_convert_vecs2mat

# Seismic velocities
using .MaterialParameters.SeismicVelocity
export compute_wave_velocity,
    compute_wave_velocity!,
    ConstantSeismicVelocity,
    anelastic_correction,
    melt_correction,
    porosity_correction,
    correct_wavevelocities_phasediagrams,
    melt_correction_Takei

# Add melting parameterizations
include("./MeltFraction/MeltingParameterization.jl")
using .MeltingParam
export compute_meltfraction,
    compute_meltfraction!, # calculation routines
    compute_meltfraction_ratio,
    compute_dϕdT,
    compute_dϕdT!,
    MeltingParam_Caricchi,
    MeltingParam_Smooth3rdOrder,
    MeltingParam_4thOrder,
    MeltingParam_5thOrder,
    MeltingParam_Quadratic,
    MeltingParam_Assimilation,
    MeltingParam_Volatile,
    MeltingParam_MaficVolatile,
    Vector_MeltingParam,
    SmoothMelting


using .MaterialParameters.Permeability
export compute_permeability,
    compute_permeability!,
    compute_permeability_ratio,
    param_info,
    AbstractPermeability,
    ConstantPermeability,
    HazenPermeability,
    PowerLawPermeability,
    CarmanKozenyPermeability

using .MaterialParameters.Solubility
export compute_dissolved,
    compute_dissolved!,
    compute_dissolved_ratio,
    ∂dissolved_∂P,
    ∂dissolved_∂T,
    ∂dissolved_∂Xco2,
    find_Xco2,
    compute_saturation_pressure,
    AbstractSolubility,
    Liu2005_Solubility,
    Mafic_Solubility,
    SunYao2026_Solubility,
    GasMixture,
    compute_gas_heatcapacity,
    effective_molar_mass,
    compute_gas_fraction

# Water fugacity (Pitzer & Sterner 1994; Shinevar et al. 2015) and water content of olivine
include("Fugacity/WaterFugacity.jl")
using .WaterFugacity
export compute_water_fugacity, compute_water_fugacity_Shinevar, compute_water_content_olivine

# Magma fragmentation criteria (Sparks 1978; Papale 1999)
include("Fragmentation/Fragmentation.jl")
using .Fragmentation
export AbstractFragmentation, CriticalPorosityFragmentation, StrainRateFragmentation, compute_fragmentation

include("Traits/rheology.jl")
export RheologyTrait
export islinear, LinearRheologyTrait, NonLinearRheologyTrait
export isviscoelastic, ElasticRheologyTrait, NonElasticRheologyTrait
export isplasticity, PlasticRheologyTrait, NonPlasticRheologyTrait

include("Traits/density.jl")
export isconstant, DensityTrait, ConstantDensityTrait, NonConstantDensityTrait

include("CreepLaw/Data/DislocationCreep.jl")
using .Dislocation

include("CreepLaw/Data/DiffusionCreep.jl")
using .Diffusion

include("CreepLaw/Data/GrainBoundarySliding.jl")
using .GBS

include("CreepLaw/Data/VolumeBoundaryDiffusionCreep.jl")
using .VolumeBoundaryDiffusion

include("CreepLaw/Data/NonLinearPeierlsCreep.jl")
using .NonLinearPeierls

include("CreepLaw/Data/PeierlsCreep.jl")
using .Peierls

function creeplaw_list(m::Module)
    out = string.(names(m; all = true, imported = true))
    filter!(x -> !startswith(x, "#"), out)
    return [getfield(m, Symbol(x)) for x in out if !isnothing(tryparse(Int, string(x[end]))) || endswith(x, "a") || endswith(x, "b") || endswith(x, "_refit")]
end

"Returns the list of pre-defined diffusion creep laws (entries of the `Diffusion` submodule)."
diffusion_law_list() = creeplaw_list(Diffusion)
"Returns the list of pre-defined dislocation creep laws (entries of the `Dislocation` submodule)."
dislocation_law_list() = creeplaw_list(Dislocation)
"Returns the list of pre-defined grain-boundary-sliding creep laws (entries of the `GBS` submodule)."
grainboundarysliding_law_list() = creeplaw_list(GBS)
"Returns the list of pre-defined volume and grain-boundary diffusion creep laws (entries of the `VolumeBoundaryDiffusion` submodule)."
volumeboundarydiffusion_law_list() = creeplaw_list(VolumeBoundaryDiffusion)
"Returns the list of pre-defined non-linear Peierls creep laws (entries of the `NonLinearPeierls` submodule)."
nonlinearpeierls_law_list() = creeplaw_list(NonLinearPeierls)
"Returns the list of pre-defined Peierls creep laws (entries of the `Peierls` submodule)."
peierls_law_list() = creeplaw_list(Peierls)

export diffusion_law_list,
    dislocation_law_list,
    grainboundarysliding_law_list,
    volumeboundarydiffusion_law_list,
    nonlinearpeierls_law_list,
    peierls_law_list


# Define Table output functions
include("Tables.jl")
using .Tables
export detachFloatfromExponent, extract_parameters_from_phases, Dict2LatexTable, extract_parameters_from_phases_md, Dict2MarkdownTable, ParameterTable

# Add 1D Strength Envelope
include("./StrengthEnvelope/StrengthEnvelope.jl")

# Add plotting routines - only activated if the "GLMakie.jl" package is loaded
#
# Add function definitions here such that they can be exported from GeoParams.jl
# and extended in the GeoParamsMakieExt package extension or by the
# GLMakie-specific code loaded by Requires.jl
# Each plotting routine is a stub here and implemented in the `GeoParamsMakieExt`
# package extension; a `Makie.jl` backend (e.g. `GLMakie.jl`, or `CairoMakie.jl`
# for headless use) must be loaded for the methods to become available.

"""
    PlotStrainrateStress(x; kwargs...)

Plots deviatoric stress versus deviatoric strain rate for one or more creep laws `x`.
"""
function PlotStrainrateStress end

"""
    PlotStressStrainrate(x; kwargs...)

Plots deviatoric strain rate versus deviatoric stress for one or more creep laws `x`
(the transpose of [`PlotStrainrateStress`](@ref)).
"""
function PlotStressStrainrate end

"""
    PlotStrainrateViscosity(x; kwargs...)

Plots effective viscosity versus deviatoric strain rate for one or more creep laws `x`.
"""
function PlotStrainrateViscosity end

"""
    PlotStressViscosity(x; kwargs...)

Plots effective viscosity versus deviatoric stress for one or more creep laws `x`.
"""
function PlotStressViscosity end

"""
    PlotHeatCapacity(Cp::AbstractHeatCapacity; kwargs...)

Plots heat capacity as a function of temperature for the parameterization `Cp`.
"""
function PlotHeatCapacity end

"""
    PlotConductivity(k::AbstractConductivity; kwargs...)

Plots thermal conductivity as a function of temperature for the parameterization `k`.
"""
function PlotConductivity end

"""
    PlotMeltFraction(p::AbstractMeltingParam; kwargs...)

Plots melt fraction and `dϕ/dT` as a function of temperature for the parameterization `p`.
"""
function PlotMeltFraction end

"""
    PlotPhaseDiagram(p::AbstractPhaseDiagramsStruct, fieldname::Symbol; kwargs...)

Plots the field `fieldname` of a phase diagram as a function of temperature (x-axis) and pressure (y-axis).
"""
function PlotPhaseDiagram end

"""
    Plot_TAS_diagram(point; kwargs...)

Plots a TAS (total-alkali versus silica) classification diagram for the given composition `point`.
"""
function Plot_TAS_diagram end

"""
    Plot_ZirconAge_PDF(time_Ma, PDF_zircons, time_Ma_average, PDF_zircon_average)

Plots the zircon-age probability density function computed from a simulation.
"""
function Plot_ZirconAge_PDF end

"""
    PlotDeformationMap(v; kwargs...)

Plots a deformation-mechanism map (deformation regime as a function of temperature and stress or strain rate) for the rheology `v`.
"""
function PlotDeformationMap end

"""
    PlotStressTime_0D(x; εII, kwargs...)

Plots the stress evolution over time of a 0-D visco-elasto-(plastic) model for the rheology `x`.
"""
function PlotStressTime_0D end

"""
    PlotPressureStressTime_0D(x; εII, εvol, kwargs...)

Plots the pressure and stress evolution over time of a 0-D visco-elasto-(plastic) model for the rheology `x`.
"""
function PlotPressureStressTime_0D end

function StrengthEnvelopePlot end
function PlotDiffusionCoef end

"""
    PlotDiffusionCoefArrhenius(x; kwargs...)

Arrhenius plot of the diffusion coefficient (`log(D)` versus `10⁴/T`) for one or more `ChemicalDiffusionData` structures `x`.
"""
function PlotDiffusionCoefArrhenius end

# Rheology figures of chapter 5 of Becker & Faccenna, Tectonic Geodynamics (draft, 2026).
# Defaults are the book's choices; creep laws are keywords so that any law can be plotted instead.
# Stresses are differential stresses σd = √3 τII; all inputs are in SI units.

"""
    fig = PlotFlowStressTemperature(; laws, P = 0.5e9, εII = (1e-15, 1e-13), T_C = 200:5:1200, f = compute_water_fugacity)

Flow stress of dislocation creep versus temperature (Becker & Faccenna, Fig. 5.6). Each entry of `laws` is a
named tuple `(label, law, color)` with optional fields `f` (water variable: a number or a function `(P, T) -> f`,
default: the keyword `f`, i.e. water saturation) and `light_above` (°C above which the band is drawn light).
Each band spans the strain rates `εII`. The defaults are the book's quartz, anorthite and olivine laws.

# Example
```julia
using GeoParams, CairoMakie
laws = [(label = "Tokle 2019", law = SetDislocationCreep(GeoParams.Dislocation.wet_quartzite_Tokle_2019), color = :red),
        (label = "Lusk 2021", law = SetDislocationCreep(GeoParams.Dislocation.highP_wet_quartzite_Lusk_2021), color = :green)]
PlotFlowStressTemperature(; laws, P = 1.0e9)
```
"""
function PlotFlowStressTemperature end

"""
    fig = PlotWaterFugacity(; P, T, heatflow = (0.05, 0.1), ages = (10, 25, 50, 150), Tm = 1623.15, kwargs...)

Water fugacity (Pitzer & Sterner 1994) with the Shinevar et al. (2015) approximation, and the water content of
olivine at saturation, as functions of pressure `P` [Pa] and temperature `T` in K (Becker & Faccenna, Fig. 5.7).
Linear crustal geotherms for surface heat flows `heatflow` [W/m²] and half-space cooling geotherms for plate
`ages` [Myr] are overlaid.
"""
function PlotWaterFugacity end

"""
    fig = PlotDeformationMechanismMaps(; mechanisms, T = 1523.15, P = 1e9, d = 3e-3, age = 100, kwargs...)

Maps of the dominant deformation mechanism for creep mechanisms acting in series (Becker & Faccenna,
Fig. 5.10): a) stress versus grain size at `T`, `P`; b) stress versus temperature at `d`, `P`; c) stress versus
depth along a half-space cooling geotherm of `age` Myr (plus `dTdz` [K/m]). Contours show the total strain rate.
Each entry of `mechanisms` is a named tuple `(name, law, color)` with optional `Tmax` [K] above which the
mechanism is switched off; `law` can also be a function `T -> law`. The defaults are the dry olivine laws of the
book (Hirth & Kohlstedt 2003 diffusion, dislocation and GBS, Peierls creep of Mei et al. 2010). `yield_law`
(default Goetze & Evans 1979, `nothing` to omit) draws the dashed yield stress in c).

# Example
```julia
using GeoParams, CairoMakie
mechanisms = [(name = "diffusion", law = SetDiffusionCreep(GeoParams.Diffusion.dry_olivine_Faul_2007), color = :gray),
              (name = "dislocation", law = SetDislocationCreep(GeoParams.Dislocation.dry_olivine_Hirth_2003), color = :tan)]
PlotDeformationMechanismMaps(; mechanisms, yield_law = nothing)
```
"""
function PlotDeformationMechanismMaps end

"""
    fig, strength = PlotOceanicStrength(; laws, ages = (25, 50, 150), εII = 5e-15, Tm = 1673.15, λ = 0.0, kwargs...)

Strength of oceanic lithosphere (Becker & Faccenna, Fig. 5.12): creep at strain rate `εII` along half-space
cooling geotherms for plate `ages` [Myr], limited by Byerlee's law in extension (pore pressure factor `λ`). Each
entry of `laws` is a named tuple `(label, law)` with optional `f` (water variable, number or `(P, T) -> f`) and
`linestyle`. The defaults are wet and dry olivine of Table 5.2 of the book. `strength[(age, label)]` is the
depth-integrated strength in TN/m.
"""
function PlotOceanicStrength end

"""
    fig = PlotContinentalStrength(; panels, mantle, heatflow = (0.045, 0.065, 0.085), εII = 1e-15, λ = 0.4, kwargs...)

Strength of continental lithosphere under compression (Becker & Faccenna, Fig. 5.13) for linear geotherms with
surface heat flows `heatflow` [W/m²]. Each entry of `panels` is a named tuple `(title, layers)`, where `layers`
lists the crustal layers from top to bottom as `(bottom, law)` with optional `f`; below the last layer the
`mantle` law applies. Crustal laws use the water fugacity `f` (default: saturation). The defaults are the book's
wet anorthite crust (a) and wet quartz upper crust over anorthite (b), on a dry olivine mantle.

# Example
```julia
using GeoParams, CairoMakie
granite = SetDislocationCreep(GeoParams.Dislocation.granite_Tirel_2008)
panels = [(title = "granite crust", layers = [(bottom = 35.0e3, law = granite)])]
PlotContinentalStrength(; panels)
```
"""
function PlotContinentalStrength end

export PlotStrainrateStress,
    PlotStressStrainrate,
    PlotStrainrateViscosity,
    PlotStressViscosity,
    PlotHeatCapacity,
    PlotConductivity,
    PlotMeltFraction,
    PlotPhaseDiagram,
    Plot_TAS_diagram,
    Plot_ZirconAge_PDF,
    PlotDeformationMap,
    PlotStressTime_0D,
    PlotPressureStressTime_0D,
    StrengthEnvelopePlot,
    PlotDiffusionCoefArrhenius,
    PlotFlowStressTemperature,
    PlotWaterFugacity,
    PlotDeformationMechanismMaps,
    PlotOceanicStrength,
    PlotContinentalStrength

#Set functions aliases using @use
include("aliases.jl")
export ntuple_idx

for modulus in (:G, :Kb)
    fun = Symbol("get_$(string(modulus))")
    @eval begin
        @inline $(fun)(a::ConstantElasticity) = a.$(modulus).val
        @inline $(fun)(c::CompositeRheology) = $(fun)(isviscoelastic(c), c)
        @inline $(fun)(::ElasticRheologyTrait, c::CompositeRheology) = mapreduce(x -> $(fun)(x), +, c.elements)
        @inline $(fun)(r::AbstractMaterialParamsStruct) = $(fun)(r.CompositeRheology[1])
        @inline $(fun)(a::NTuple{N, AbstractMaterialParamsStruct}, phase) where {N} = nphase($(fun), phase, a)
        @inline $(fun)(::NonElasticRheologyTrait, c::CompositeRheology) = 0
        @inline $(fun)(::Union{NonElasticRheologyTrait, AbstractCreepLaw, AbstractPlasticity, AbstractConstitutiveLaw}) = 0
    end
end

"""
    get_G(r)

Returns the elastic shear modulus `G` of the rheology `r` (a `ConstantElasticity`,
[`CompositeRheology`](@ref), or `MaterialParams`), summing the contributions of elastic elements
and returning `0` when `r` is non-elastic. Also available as `get_shearmodulus`.
"""
get_G

"""
    get_Kb(r)

Returns the elastic bulk modulus `Kb` of the rheology `r` (a `ConstantElasticity`,
[`CompositeRheology`](@ref), or `MaterialParams`), summing the contributions of elastic elements
and returning `0` when `r` is non-elastic. Also available as `get_bulkmodulus`.
"""
get_Kb

export get_G, get_Kb

const get_shearmodulus = get_G
const get_bulkmodulus = get_Kb

# RheologyCalculator.jl bridge: stubs implemented in the
# `GeoParamsRheologyCalculatorExt` package extension, which loads with `RheologyCalculator`.

"""
    to_rcmodel(x, args::NamedTuple = (;))

Converts the GeoParams rheology `x` into the equivalent RheologyCalculator.jl element or
composite model. Creep laws are wrapped and keep their GeoParams flow law; elasticity and
plasticity become native RheologyCalculator elements; `CompositeRheology` becomes a
`SeriesModel` and `Parallel` becomes a `ParallelModel`.

`args` supplies state-dependent parameters evaluated at conversion time, such as the
accumulated plastic strain `EII` used by strain softening.

Requires `using RheologyCalculator`. Throws an `ArgumentError` for types without an equivalent.
"""
function to_rcmodel end

"""
    compute_τII_rc(c, εII, args; kwargs...)

Computes the second invariant of the deviatoric stress of rheology `c` at strain-rate
invariant `εII` with RheologyCalculator.jl, using the same `args` as [`compute_τII`](@ref)
(`T`, `P`, `dt`, `τII_old`, `P_old`, …). `kwargs` are passed to `RheologyCalculator.solve`.

Requires `using RheologyCalculator`.
"""
function compute_τII_rc end

export to_rcmodel, compute_τII_rc

end # module GeoParams
