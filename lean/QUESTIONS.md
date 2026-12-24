# Open questions about intent

Places where the Julia code, its docstring, or its units allow more than one
reading, so the specification had to choose. Model the likeliest reading, add an
item here, and continue. A maintainer rules on it.

Append items at the end, below the line, following the template. When an item is
settled, add `(ruled: <decision>)` to its `Ruling` field. Do not delete items.

```
## <law>: <the question in a few words>

- Julia: `<path>`, `<method or docstring>`
- Reading A: <what the code would mean>
- Reading B: <the alternative>
- Modeled: <A or B>, in `<Lean definition or entry id>`
- Why: <the evidence for that choice>
- Ruling: open
```

---

## Melt fraction: should constructors reject `T_s ≥ T_l`?

- Julia: `src/MeltFraction/MeltingParameterization.jl`, constructors and call
  methods of `MeltingParam_Quadratic`, `MeltingParam_4thOrder`,
  `MeltingParam_5thOrder` and `MeltingParam_Assimilation`
- Reading A: a solidus at or above the liquidus is a user error, and the
  constructors should throw.
- Reading B: any `T_s` and `T_l` are accepted, and each law returns whatever its
  branches give.
- Modeled: A, in `ValidInterval` and `ValidAssimilation`
- Why: for `T_l < T < T_s` the docstrings promise both `ϕ = 1` and `ϕ = 0`, and
  the call methods, given such bounds, disagree: at `T_s = 1300 K`,
  `T_l = 1000 K`, `T = 1100 K` the quadratic and assimilation laws test
  `T > T_l` first and return `1.0`, the polynomial laws test `T < T_s` first and
  return `0.0`. At `T_s = T_l = T` the quadratic and assimilation laws divide
  zero by zero and return `NaN`.
- Ruling: (ruled: A. The constructors throw an `ArgumentError` unless `T_s < T_l`.)

## Melt fraction: where is the assimilation `dϕ/dT` continuous?

- Julia: `src/MeltFraction/MeltingParameterization.jl`, docstring of
  `MeltingParam_Assimilation`: "with ϕ and dϕ/dT continuous for any a > 0"
- Reading A: the formula in `X` is continuously differentiable between `T_s` and
  `T_l`, in particular at `X = 1/2`.
- Reading B: `compute_dϕdT` is continuous at every temperature.
- Modeled: A, in `meltfraction-assimilation-derivative-continuous`
- Why: B is false with `apply_bounds = true`: `compute_dϕdT` is `0` outside
  `[T_s, T_l]` and `k a / (T_l - T_s) > 0` at both ends.
- Ruling: (ruled: A. The docstring states the interval and the jumps.)

## Melt fraction: what does `apply_bounds` do in the sigmoid laws?

- Julia: `src/MeltFraction/MeltingParameterization.jl`, field `apply_bounds` of
  `MeltingParam_Caricchi` and `MeltingParam_Smooth3rdOrder`
- Reading A: the flag confines `ϕ` to `[0, 1]` and sets `compute_dϕdT` to zero
  where that changes `ϕ`, as the laws with a solidus and a liquidus do.
- Reading B: the flag has no meaning for laws without `T_s` and `T_l`, and the
  field should be removed.
- Modeled: A, in `confined` and `confinedD`
- Why: the field exists and defaults to `true`. `1/(1 + exp(θ))` lies in `[0, 1]`
  for every `θ`, so both values of the flag give the same results
  (`meltfraction-caricchi-bounds-inactive`,
  `meltfraction-smooth3-bounds-inactive`).
- Ruling: (ruled: A)

## Melt fraction: what does a `Float64` law return at a `Float32` temperature that makes it degenerate?

- Julia: `src/MeltFraction/MeltingParameterization.jl`, `evaluate_narrowed`,
  called by every melt law modeled in `MeltFraction`
- Reading A: parameters that are valid as stored give a finite result at any
  temperature type, also when they are degenerate in `Float32`, such as
  `T_s = 1000.0 K` and `T_l = 1000.00001 K`, or `b = 1e-50 K`.
- Reading B: the constructors reject parameters that are degenerate in `Float32`,
  or the docstrings warn about them.
- Modeled: neither; `ℝ` has no precision to narrow. Tested in the testset
  "Float64 laws at Float32 temperatures" of `test/test_MeltingParam.jl`.
- Why: the formulas run in the precision of the temperature, where a difference
  or a divisor that the constructor checked can become zero and give `NaN`.
- Ruling: (ruled: A. A result that is not finite is evaluated again in the stored
  precision, and only the result is narrowed.)

## Melt_DensityX: is `mH2O` the water mass fraction of the melt?

- Julia: `src/Density/Density.jl`, call method of `Melt_DensityX`, keyword `mH2O`
- Reading A: `100 * mH2O` replaces the ninth entry of `oxd_wt`, and the nine contents are then
  normalized to 100 %.
- Reading B: `mH2O` is the mass fraction of water in the melt, and the other eight oxides share
  `1 - mH2O`.
- Modeled: A, in `withWater` and `equationofstate-melt-specific-volume`
- Why: the code does A. The keyword's name, for a melt water content as a mass fraction, suggests B.
  They agree only if the dry contents add up to `100 (1 - mH2O)`. The default dry contents add up to
  98.97, so `mH2O = 0.05` gives a melt with 4.81 % water.
  Remedies: keep A, or divide the dry contents by their sum and multiply them by
  `100 (1 - mH2O)`, which changes the density of every call with `mH2O`.
- Ruling: (ruled: A. The docstring states the resulting water mass fraction.)

## Melt_DensityX: should the unused keywords be accepted?

- Julia: `src/Density/Density.jl`, keyword constructor of `Melt_DensityX`
- Reading A: `norm_MP` and `sum_XMW` are derived from `oxd_wt` and `MW`, and are keywords only so
  that a law can be rebuilt from its fields.
- Reading B: a caller may set them.
- Modeled: A, in `Oxides`, which has no such fields
- Why: `Melt_DensityX(; sum_XMW = 1kg / mol)` returns the same densities as `Melt_DensityX()`
  without a message. The density does not read `ρ0`, `α`, `β` and `sum_Vliq` either; `get_α` reads
  `α`. Remedies: document the keywords as derived or unused, or reject them.
- Ruling: (ruled: A. The docstring names the derived keywords and the fields that the density does
  not use.)

## Density laws: which units do parameters have when the state has none?

- Julia: `src/Density/Density.jl`, constructors and call methods of all density laws; the values
  come from `convert(GeoUnit, x)` in `src/Units.jl`
- Reading A: parameters must be given in SI units if the law is called with plain numbers.
- Reading B: parameters may be given in any unit and are converted to SI units.
- Modeled: A, in every definition of `Density.EquationOfState`
- Why: the number is stored as given, and a call with plain numbers reads it without its unit.
  `HalbachChatterjee_Density(; Pref = 0.1MPa)(; P = 1e8, T = 1473.15)` returns 2 % of the value for
  `Pref = 1e5Pa`, and `IdealGas_Density(; Rs = 0.4615kJ / kg / K)` a thousand times the value for
  `Rs = 461.5J / kg / K`. Calls with unitful `P` and `T`, and nondimensionalized laws, are correct.
  Other laws built on `GeoUnit` share this.
- Ruling: open, tracked for a package-wide decision. The docstrings of the four laws of
  `Density.EquationOfState` and `docs/src/man/nondimensionalize.md` state reading A.
## Creep laws: must the fugacity `f` be positive?

- Julia: `src/CreepLaw/DislocationCreep.jl` and `src/CreepLaw/DiffusionCreep.jl`, `compute_εII` and
  `compute_τII`; "Water fugacity and water content" in `docs/src/man/creeplaws.md`
- Reading A: `f > 0` is a precondition. `f = 0` is a dry limit in which a wet law (`r > 0`) does not
  flow.
- Reading B: `f = 0` is an error, or selects a dry law.
- Modeled: A, as the hypothesis `0 < f`, and in `dislocation-rate-zero-without-fugacity`,
  `dislocation-stress-unbounded-without-fugacity` and their `diffusion-` counterparts
- Why: for `DislocationCreep(; n = 3.5, r = 1.2)`, `T = 1500.0` and `f = 0.0`, `compute_εII` returns
  `0.0` and `compute_τII` returns `Inf`. With `f = -1.0` and a non-integer `r` both throw a
  `DomainError`. The docstrings of both laws and the manual state the precondition and the limit.
- Ruling: (ruled: A)

## Creep laws: should a constructor reject an `A` whose unit contradicts the exponents?

- Julia: constructors of `DislocationCreep`, `DiffusionCreep` and `GrainBoundarySliding`;
  `nondimensionalize(::GeoUnit, ::GeoUnits)` in `src/Units.jl`
- Reading A: `A` must carry `Pa^(-n - r) * m^(-p) / s`, and anything else is a user error.
- Reading B: the unit of `A` is the caller's responsibility.
- Modeled: B. The unit of `A` is not part of `Params`.
- Why: `nondimensionalize` scales `A` by its own unit. For `n = 3`, `r = 0`, the laws with
  `A = 1.0Pa^-3 / s` and `A = 1.0Pa^-2 / s` have the same `compute_εII` on plain numbers and different
  scaled `A`; an `A` without unit is not scaled. But A would reject two entries of the database,
  `Dislocation.wet_olivine1_Hirth_2003` and `Diffusion.wet_olivine1_Hirth_2003`, whose `f` is a
  dimensionless water content, so that `A` rightly carries `Pa^-n`. It would also reject overrides such
  as `SetDislocationCreep(law; n = 3.1)`, which keep the unit of the tabulated `A`, and laws given in
  plain numbers. Remedies: warn in `nondimensionalize`; accept both `Pa^(-n - r)` and `Pa^-n`, and
  require `A` along with an override of `n`, `r` or `p`; or leave it to the docstrings, which state it.
- Ruling: (ruled: B. No check, because shipped entries differ; the docstrings state the unit that
  `nondimensionalize` needs.)

## Grain boundary sliding: should copies of a law keep a custom gas constant?

- Julia: `src/CreepLaw/GrainBoundarySliding.jl`, `remove_tensor_correction`; also
  `Transform_DislocationCreep`, `Transform_DiffusionCreep` and `Transform_GrainBoundarySliding`
- Reading A: `remove_tensor_correction` changes only `FT` and `FE`, so `R` is kept.
- Reading B: `R` is reset to its default.
- Modeled: neither
- Why: `R` divides the Arrhenius exponent. In a nondimensionalized law it is about 1, so that the
  dimensional default `8.3145` in its place divides the exponent by 8.3. The database entries all use
  the default.
- Ruling: (ruled: A. `remove_tensor_correction` and the `Transform_*` functions keep `R`.)

## Creep laws: which units may an override of `A` have?

- Julia: `Transform_DiffusionCreep` and `Transform_GrainBoundarySliding`, reached by
  `SetDiffusionCreep(law; A)` and `SetGrainBoundarySliding(law; A)`
- Reading A: any unit of the right dimension.
- Reading B: only a product of a length, `Pa` with a prefix, and a time.
- Modeled: neither
- Why: the powers are read from the first and second factor of the unit in alphabetical order, so
  `A = 1.0e-10Pa^-1 / s` with `p = 0` and `A = 1.0e-10bar^-1 * m^3 / s` throw a `DimensionError`. Remedy:
  look the powers up by dimension.
- Ruling: open

## Creep laws: what is the unit of an omitted `f` in the unitful methods?

- Julia: methods for `Quantity` of `DislocationCreep` and `DiffusionCreep`, default `f = 1NoUnits`
- Reading A: 1 Pa for a law in fugacity, as `docs/src/man/creeplaws.md` says ("1 Pa or 1 H/10⁶ Si").
- Reading B: a dimensionless 1.
- Modeled: neither
- Why: for a law in fugacity the code follows B, and the strain rate has the wrong unit:
  `compute_εII(SetDislocationCreep(Dislocation.wet_olivine_Hirth_2003), 1.0e6Pa; T = 1500K)` is in
  `Pa^-1.2 / s`. Its number is that of A. Remedy: choose the unit of the default from that of `A`, or
  require `f` when `r ≠ 0`.
- Ruling: open
## Drucker-Prager: does `compute_εII(p, λdot, τII, args)` test yielding at its argument `τII`?

- Julia: `src/Plasticity/DruckerPrager.jl`, `compute_εII(p::DruckerPrager, λdot, τII, args)`, and the
  method of the same form in `src/Plasticity/DruckerPrager_regularised.jl`
- Reading A: `args` holds the whole state. The yield function is evaluated at `args.τII`, zero if
  absent, and the positional `τII` is not used for it.
- Reading B: the positional `τII` is the stress at which yielding is tested, as in
  `compute_yieldfunction(p, merge(args, (; τII)))`.
- Modeled: neither
- Why: for `p = DruckerPrager(; C = 1e6Pa)`, `compute_εII(p, 2.0, 1e8, (; P = 0.0))` returns `0.0`
  although `τII = 1e8` is far above yield; with `(; P = 0.0, τII = 1e8)` it returns `1.0`. The form
  `compute_εII(p, args)` passes both and is not affected. B changes the first result to `1.0`; a
  third remedy is to throw when `args` has no `τII`.
- Ruling: (ruled: B. The positional `τII` is used, and a `τII` in `args` is ignored.)

## Drucker-Prager: does the in-place yield function apply `perturbation_C`?

- Julia: `compute_yieldfunction!(F, s; P, τII, Pf, EII, kwargs...)` of `DruckerPrager` and
  `DruckerPrager_regularised`
- Reading A: the perturbation of the cohesion is honored, as in the scalar `compute_yieldfunction`
  and in the in-place method of `DruckerPragerCap`.
- Reading B: the in-place method does not support it.
- Modeled: neither; `yieldFunction` models the scalar method, which applies it.
- Why: the keyword is accepted through `kwargs...` and ignored. For `DruckerPrager(; C = 1e6Pa)`,
  `P = 1e6` and `τII = 1e7`, `perturbation_C = 0.0` gives `8.633974596215561e6` in place and `9.5e6`
  from the scalar method. A changes the first value; B should reject the keyword.
- Ruling: (ruled: A. The in-place method agrees with the scalar one, for a number or an array.)

## PowerLawPermeability: is the porosity normalized by the stored `ϕ`?

- Julia: `src/Permeability/Permeability.jl`, `PowerLawPermeability`, field `ϕ` ("reference porosity")
  and its call method
- Reading A: `k = c k0 ϕ^n`, as the formula of the docstring, `param_info`, `show` and the tests say.
  The field is superfluous.
- Reading B: `k = c k0 (ϕ / ϕ_ref)^n`, where `k0` is the "reference permeability" at the stored
  "reference porosity".
- Reading C: `k = c k0 ϕ^n`, and the stored `ϕ` is the porosity where the caller gives none.
- Modeled: A, in `powerLaw` and `permeability-powerlaw-stored-porosity`
- Why: the call method never reads the field, and the docstring cites no reference.
  `PowerLawPermeability(; ϕ = 0.1)(; ϕ = 0.2)` and `PowerLawPermeability(; ϕ = 0.5)(; ϕ = 0.2)` both
  return `8.0e-15`; under B they return `8.0e-12` and `6.4e-14`. `PowerLawPermeability(; ϕ = 0.1)((;))`
  returns `1.0e-18`, the value at the hard-coded default `0.01`; under C it returns `1.0e-15`. B is
  `CarmanKozenyPermeability(; c = c * k0, ϕ0 = ϕ_ref, n)`.
  Remedies: keep A and the docstring, which says that the field is not used; keep A and remove the
  field, which changes the positional constructor; or B, which multiplies every value by
  `ϕ_ref^(-n)`, a factor of `1e6` for the defaults; or C, which changes calls without a porosity.
- Ruling: A. The field is kept and the docstring states that it is not used.

## TP_Conductivity: which shape does an array call return?

- Julia: `src/Energy/Conductivity.jl`, `(s::TP_Conductivity)(P::AbstractArray, T::AbstractArray)`
- Reading A: the shape of `T`, as the array methods of the two Whittington laws return.
- Reading B: a vector with the values in linear order.
- Modeled: neither. The specification is about one point.
- Why: for vectors the readings agree. For matrices, code that expects a vector contradicts A, and code that
  uses the result like `T` contradicts B.
- Ruling: (ruled: A. Arrays `P` and `T` of different sizes throw, also for laws without pressure
  dependence.)

## BubbleFlow_Density: at which pressure are the melt and gas densities evaluated?

- Julia: `src/Density/Density.jl`, call method of `BubbleFlow_Density`
- Reading A: at the pressure of the call, as in `MeltDependent_Density`, `GasPyroclast_Density` and
  `ThreePhase_Density`.
- Reading B: at `P = 0`, so that only sub-laws without a pressure dependence are meaningful.
- Modeled: A, in `bubbleFlow` and `mixtures-bubble-sublaw-state`
- Why: under B an equation of state for the gas has no use: the ideal gas has no density at `P = 0`,
  so the mixture has none either while there is free gas. With `c0 = 0.05`,
  `ρmelt = PT_Density(; ρ0 = 2200kg / m^3)`, `P = 5e8` and `T = 1200.0`, where all volatiles are
  dissolved, A gives the density of the melt, `3238.8`, and B gives `2138.8`.
- Ruling: (ruled: A. Both sub-laws receive the pressure of the call.)

## Density mixtures: what does `get_α` of a mixture mean?

- Julia: `src/Density/Density.jl`, `get_α` of `MeltDependent_Density`, `BubbleFlow_Density` and
  `GasPyroclast_Density`
- Reading A: the thermal expansivity `-(dρ/dT) / ρ` of the mixture at fixed fractions. For the volume
  fractions `ϕᵢ` of `MeltDependent_Density` and `GasPyroclast_Density` it is `Σ ϕᵢ ρᵢ αᵢ / ρ`, with
  the weights that the density gives to `ρᵢ`. `BubbleFlow_Density` fixes mass fractions `xᵢ`, for
  which it is `ρ Σ xᵢ αᵢ / ρᵢ`.
- Reading B: an effective coefficient that applies the formula of the density to the coefficients.
- Modeled: neither
- Why: the code does B. Values at `P = 0` and the reference temperature, with `PT_Density` sub-laws:
  - `GasPyroclast_Density` with `δ = 0`, `β = 0.5` and `α = 3e-5 / K` in both sub-laws: `get_α`
    returns `1.5e-5`, A is `3.0e-5`.
  - `MeltDependent_Density` with `ϕ = 0.5`, a solid of `2900 kg/m^3` and `1e-5 / K`, and a melt of
    `2200 kg/m^3` and `5e-5 / K`: `get_α` returns `3.0e-5`, A is `2.725e-5`.
  - `BubbleFlow_Density` with `c0 = 0.05`, a melt of `2200 kg/m^3` and `3e-5 / K`, and a gas of
    `20 kg/m^3` and `1e-3 / K`: `get_α` returns `3.15e-5`, A is `8.57e-4`.

  Remedies: return A, which changes the values of all three; or keep B and document it.
- Ruling: open
## Shear heating: which arguments are in Voigt notation?

- Julia: `src/Energy/Shearheating.jl`, methods of `_compute_shearheating` for `Voigt2D` and `Voigt3D`
- Reading A: every tuple of 3 or 6 entries is a symmetric tensor whose shear components count twice.
- Reading B: only a tuple whose entries all have the same type is; any other container holds all
  components.
- Modeled: A, in `shearVoigt2` and `shearVoigt3`
- Why: under B, one entry of another type halves the shear terms without a message. For
  `s = ConstantShearheating(1.0)` and `ε = (1.0, 1.0, 1.0)`, `compute_shearheating(s, (1.0, 2.0, 3), ε)`
  would be `6.0` instead of `9.0`, and the derivative with respect to a shear stress by `ForwardDiff`
  `1.0` instead of `2.0`. Vectors and static vectors hold all components, as the docstring states.
- Ruling: (ruled: A. 3 or 6 entries are Voigt notation for any element types.)

## TP_Conductivity: in which unit is a pressure without unit?

- Julia: `src/Energy/Conductivity.jl`, `TP_Conductivity` and the laws of `Set_TP_Conductivity`, whose `d`
  is stored in `1/MPa`
- Reading A: in the unit of `1/d`, MPa for all shipped laws.
- Reading B: in Pa, as in the other conductivity laws and the density laws.
- Modeled: A, in `tp` of `Energy.Conductivity`
- Why: a call with plain numbers reads `d` without its unit. For
  `law = Set_TP_Conductivity("Mantle")` at `T = 1000.0`, `compute_conductivity(law, (; P, T))` is `2.008`
  for `P = 1000.0` and `77224.2` for `P = 1.0e9`. A phase that combines this law with a density law needs
  two different values of `P` in a call with plain numbers. Calls with units and nondimensionalized laws
  are correct. Remedies: keep A, which the docstring states; or store `d` in `1/Pa`, which changes the
  result of every plain-number call of the mantle law. See also "Density laws: which units do parameters
  have when the state has none?".
- Ruling: open
## Peierls creep: what strain rate above the Peierls stress?

- Julia: `src/CreepLaw/PeierlsCreep.jl`, `compute_εII(::PeierlsCreep, τ; T)`
- Reading A: the formula is used as it stands at any stress.
- Reading B: the barrier vanishes above the Peierls stress, as in
  `NonLinearPeierlsCreep`, whose term `1 - (σ_d/σ_p)^o` is clamped at zero.
- Modeled: B, in `peierls-nondecreasing` and `peierls-no-barrier-above`
- Why: with the formula as it stands and `q = 2`, as in all database laws, the
  strain rate falls with stress above `σ_p`: for `dry_olivine_Goetze_1979` at
  1600 K it is `4.9e11` at `σ_p` and `1.6e-6` at `2 σ_p`. With `q = 1.5`,
  the base of the power is negative and the formula has no value.
- Ruling: (ruled: B. The term is clamped at zero, so that the strain rate is
  `A / F_E` at and above `σ_p`.)

## Peierls creep: what stress below the strain rate at zero stress?

- Julia: `src/CreepLaw/PeierlsCreep.jl`, `compute_τII(::PeierlsCreep, ε; T)`
- Reading A: the inverse formula is used as it stands at any strain rate.
- Reading B: `compute_τII` returns zero stress up to the strain rate at zero
  stress, `A exp(-E/RT) / F_E`, and the Peierls stress from `A / F_E` on.
- Modeled: B, in `peierls-zero-stress-at-low-rate` and
  `peierls-peierls-stress-at-high-rate`
- Why: the inverse formula fails at ordinary conditions. For `ε = 1e-15` and
  `T = 1600.0` it gives `-1.15e9` Pa for `dry_olivine_Goetze_1979` (`o = 1`) and
  `3.25e8` Pa for `dry_olivine_Demouchy_2013` (`o = 1/2`), at which the strain
  rate is `2.5e-4`; at `ε = 0` it gives `-Inf` and `Inf`.
- Ruling: (ruled: B. The derivative is zero where the stress is constant. The
  ruling is about the law alone, not about `CompositeRheology`.)

## Elasticity: should `ConstantElasticity` accept inconsistent moduli?

- Julia: `src/Elasticity/Elasticity.jl`, constructor of `ConstantElasticity`
- Reading A: the four fields are independent, and the user keeps them consistent.
- Reading B: two moduli determine the others, as in `SetConstantElasticity`.
- Modeled: B, in `elasticity-moduli-from-any-pair` and
  `elasticity-moduli-consistency-check`
- Why: with independent fields, `ConstantElasticity(; G = 10e9Pa, Kb = 20e9Pa)`
  has the default `ν = 1/2`, so that `isvolumetric` returns `false` for a
  compressible material and `E` is that of an incompressible one.
- Ruling: (ruled: B. Any two parameters determine the others, `ν = 1/2` only for
  `Kb = Inf`, and an inconsistent set throws an `ArgumentError`.)

## Melt viscosities: what is the viscosity below the pole?

- Julia: `src/CreepLaw/MeltViscosity.jl`, `_melt_η` of `LinearMeltViscosity` and
  `GiordanoMeltViscosity`
- Reading A: the formula, with the floor `10^-6` of the Giordano law, is used at any temperature.
- Reading B: the laws have no value at `T ≤ T0` or `T ≤ CT`, and return `NaN` there.
- Modeled: B, in `abovePole`
- Why: with the formula at any temperature the viscosity jumps from infinity just above the pole to
  almost zero just below it: `compute_τII(GiordanoMeltViscosity(), 1.0; T)` is `Inf` at `T = 490.0`
  and `2.0e-6` at `T = 489.0`. A cold cell, or a call without `T`, which then is `1`, gets the least
  viscous melt without a message.
- Ruling: (ruled: B. The viscosity, the strain rate, the stress and the derivatives are `NaN` at and
  below the pole; the floor applies only above it.)

## DruckerPragerCap: is a law with `Ψ = 0` volumetric?

- Julia: `src/Plasticity/DruckerPragerCap.jl`, `isvolumetric(s::DruckerPragerCap)`
- Reading A: `isvolumetric` tells whether the stored dilation angle is nonzero, as for
  `DruckerPrager`. The plastic volume change on the cap is left out where it is `false`.
- Reading B: `isvolumetric` tells whether plastic flow can change the volume. The cap always
  does, and so does a law whose `softening_Ψ` leads away from `Ψ = 0`.
- Modeled: neither
- Why: `isvolumetric(DruckerPragerCap())` is `false`, but
  `∂Q∂P(DruckerPragerCap(), 1.0e6; τII = 2.0e7)` is `-0.313`, and `CompositeRheology` uses
  `isvolumetric` to choose between its deviatoric and its volumetric plastic solution. An existing
  test asserts `false`. B, returning `true`, sends every composite with a cap to the volumetric
  solution, which needs a compressible elastic element.
## Units: what should `nondimensionalize` do with `NO_units()`?

- Julia: `src/Units.jl`, `NO_units` and `_characteristic_value`
- Reading A: the characteristic values are plain numbers, so only plain numbers can be scaled and a
  dimensional parameter is a user error that deserves an `ArgumentError`.
- Reading B: the characteristic values are taken in SI units, so
  `nondimensionalize(10.0Pa, NO_units())` is `10.0`.
- Modeled: neither; `Scaling.Units` stands for the values of `GEO_units` and `SI_units`
- Why: `nondimensionalize(10.0Pa, NO_units())`, `nondimensionalize(PT_Density(), NO_units())` and
  `dimensionalize(2.0, Pa, NO_units())` all throw `FieldError: type Int64 has no field val`, because
  `upreferred` of a plain number has no `val`. The docstring, "all quantities are treated as plain
  numbers", does not say what happens to a parameter with units.
- Ruling: (ruled: A. Scaling a dimensional value with `NO_units()` throws an `ArgumentError` that
  says so.)

## PowerlawViscous: should the stress carry the factor 2 of the other viscous laws?

- Julia: `src/CreepLaw/CreepLaw.jl`, docstring and `compute_τII` of `PowerlawViscous`
- Reading A: `τ = η0 ε0 (ε / ε0)^n`, as the docstring says. The effective viscosity `τ / (2 ε)` at `ε0`
  is `η0 / 2`.
- Reading B: `η0` is the effective viscosity at `ε0`, so that `τ = 2 η0 ε0 (ε / ε0)^n`.
- Modeled: A, in `Powerlaw.τII` and `simpleviscous-powerlaw-reference-viscosity`
- Why: the code, the formula of the docstring and `test/test_CreepLaw.jl` agree on A. But the docstring
  calls `η0` the "reference viscosity", and `LinearViscous` and `ArrheniusType` use `τ = 2 η ε`:
  `compute_τII(PowerlawViscous(; η0 = 1e20Pa*s, n = 1), 1e-14)` is `1.0e6`, and
  `compute_τII(LinearViscous(; η = 1e20Pa*s), 1e-14)` is `2.0e6`. B doubles every stress. The docstring
  states the factor.
- Ruling: open

## MeltWeakening: which melt fraction does the wrapped law see when `ϕ` is omitted?

- Julia: `src/CreepLaw/MeltWeakening.jl`, `compute_εII` and the other three functions, default `ϕ = 0`
- Reading A: `ϕ = 0` is passed on, so the wrapped law is evaluated without melt.
- Reading B: `ϕ` is not passed on, and the wrapped law uses its own default.
- Modeled: A, in `MeltWeakening.no_melt`
- Why: they differ only for a wrapped law that reads `ϕ` and has another default. The one in GeoParams
  is `ViscosityPartialMelt_Costa_etal_2009`, with `ϕ = 1`, which the docstring of `MeltWeakening` excludes as
  crystal-bearing magma. The docstring states A.
- Ruling: open

## LinearViscous: should the constructor reject `η ≤ 0`?

- Julia: `src/CreepLaw/CreepLaw.jl`, constructor of `LinearViscous`
- Reading A: `η` must be finite and positive, and the constructor should throw an `ArgumentError`, as
  those of `PowerlawViscous` and `ArrheniusType` do for `η0`.
- Reading B: a positive `η` is the caller's obligation, which the docstring should state.
- Modeled: neither; `0 < η` is assumed in `suspension-mader-stress-increases-iff` and
  `suspension-vona-mader-stress-increases`
- Why: neither the constructor nor the docstring restricts `η`.
  `compute_εII(LinearViscous(; η = -1.0e20Pa * s), 1.0e6)` is `-5.0e-15`, and with `η = 0Pa * s` it is
  `Inf`. The wrappers pass the sign on:
  `compute_εII(MeltWeakening(LinearViscous(; η = -1.0e20Pa * s); α = 26), 1.0e6; ϕ = 0.05)` is
  `-1.83e-14`.
- Ruling: open

## Creep laws: should a constructor reject a negative activation energy?

- Julia: constructors of `DislocationCreep`, `DiffusionCreep`, `GrainBoundarySliding`,
  `ArrheniusType` (`E_η`), `HerschelBulkley` (`Q`) and `LinearMeltViscosity` (`B`)
- Reading A: these parameters must not be negative, and the constructors should throw, as those of
  `PeierlsCreep` (`E > 0`) and `NonLinearPeierlsCreep` (`E ≥ 0`) do.
- Reading B: the sign is the caller's obligation, which the docstrings should state. `ArrheniusType`
  and `LinearMeltViscosity` say that the viscosity decreases with temperature for a positive value.
- Modeled: neither; assumed as `0 < E + P V` in `dislocation-`, `diffusion-` and
  `gbs-rate-increases-with-temperature`, `0 < E` in `simpleviscous-arrhenius-weakens-with-temperature`,
  `0 < Q` in `herschelbulkley-stress-decreases-with-temperature`, and `0 < B` in
  `meltviscosity-linear-decreasing`, `-limits` and `-lower-bound`
- Why: the constructors only require a finite value. With a negative one the rock weakens on cooling,
  and the numbers are finite. At 1000 K and 1500 K:
  - `compute_εII(DislocationCreep(; n = 3, A = 1.0e-20Pa^-3 / s, E = -5.0e5J / mol, V = 0m^3 / mol), 1.0e6; T)`
    is `5.9e24` and `1.2e16`; with `E = 5.0e5J / mol` it is `3.4e-28` and `1.7e-19`.
  - `compute_τII(ArrheniusType(; η0 = 1e20Pa * s, E_η = -6e4K, T_O = 0K, T_η = 1273K), 1.0e-15; T)` is
    `0.52` and `2.5e8`; with `E_η = 6e4K` it is `7.7e10` and `159.7`.
  - `compute_τII(HerschelBulkley(; Q = -63772.0K), 1.0e-15; T)` is `1.0e8` and `1.53e8`; with
    `Q = 63772.0K` it is `2.4e10` and `1.0e8`.
  - `compute_τII(LinearMeltViscosity(; B = -1.3374e4K), 1.0; T)` is `2.4e-29` and `3.0e-21`; with
    `B = 1.3374e4K` it is `1.0e10` and `82.8`.

  The hypothesis for the first three laws also involves the pressure of the call: `E + P V` can be
  negative for `E > 0` if `V < 0`, which a check of `E` alone does not see.
- Ruling: open

## Creep laws: should a constructor reject a positive grain size exponent `p`?

- Julia: constructors of `DiffusionCreep` and `GrainBoundarySliding`
- Reading A: `p ≤ 0`, and a positive `p` is the sign error of a user whose source writes `d^-p`; the
  constructors should throw.
- Reading B: the sign is the caller's obligation. The docstrings say that `p` is "negative if a smaller
  grain size weakens the material".
- Modeled: neither; `p < 0` is assumed in `diffusion-` and `gbs-rate-decreases-with-grain-size`
- Why: `compute_εII(DiffusionCreep(; p = 3NoUnits), 1.0e6; T = 1500.0, d)` is `8.7e-15` for `d = 1.0e-3`
  and `8.7e-12` for `d = 1.0e-2`. With `p = -3NoUnits` it is `8.7e3` and `8.7`. The result is finite,
  wrong by a factor `d^6`, and grows with grain size.
- Ruling: open

## Creep laws: is `A = 0` a valid law?

- Julia: constructors of `DislocationCreep`, `DiffusionCreep`, `GrainBoundarySliding` and
  `NonLinearPeierlsCreep`
- Reading A: the constructors should reject `A = 0`, as that of `PeierlsCreep` does.
- Reading B: `A = 0` switches the mechanism off, and `A > 0` is the caller's obligation where a stress
  is computed. The docstrings state this.
- Modeled: B. `Params.Valid` admits `A = 0`; `0 < A` is assumed in the entries on positivity,
  monotonicity, inverse pairs and `dτII_dεII` of the first three laws, and in
  `peierls-nonlinear-increasing`. `dislocation-`, `diffusion-` and `gbs-rate-zero-without-prefactor`
  cover `A = 0`.
- Why: `compute_τII(DislocationCreep(; n = 3, A = 0Pa^-3 / s), 1.0e-15; T = 1000.0)` is `Inf`, and at a
  strain rate of `0.0` it is `NaN`. The other two laws also give `Inf`.
  `compute_εII(NonLinearPeierlsCreep(; A = 0Pa^-2 / s), 1.0e8; T = 1000.0)` is `0.0`.
- Ruling: open

## GiordanoMeltViscosity: should compositions with `BT ≤ 0`, or `AT < -6`, be rejected?

- Julia: `src/CreepLaw/MeltViscosity.jl`, constructor of `GiordanoMeltViscosity`
- Reading A: the constructor should reject a composition whose `BT` is not positive, and an `AT` below
  the floor of `-6`.
- Reading B: a composition in the range of natural melts is the caller's obligation. The docstring says
  that the viscosity decreases "with `BT > 0` as in natural melts", and that laws with `AT < -6` reach
  the floor.
- Modeled: neither; `0 < BT` is assumed in `meltviscosity-giordano-floor`, `-decreasing`, `-limits` and
  `-lower-bound`, and `-6 ≤ AT` in `-decreasing` and `-limits`
- Why: `GiordanoMeltViscosity(; oxd_wt = (1.0, 0.0, 0.0, 0.0, 0.0, 99.0, 0.0, 0.0, 0.0))` is accepted
  with `BT = -3712.6 K`. Its viscosity is the floor just above the pole: `compute_τII` of it at
  `(1.0; T = 1500.0)` is `2.0e-6`, as is `compute_τII(GiordanoMeltViscosity(; AT = -8NoUnits), 1.0; T)`
  at both 6000 K and 8000 K. A check in the constructor does not cover the keyword `mH2O`, which
  changes `BT`.
- Ruling: open

## Suspension: which creep laws can be the melt?

- Julia: `src/CreepLaw/Suspension.jl`, constructor of `Suspension`, and `compute_εII`
- Reading A: the constructor should accept only laws whose stress increases strictly and without bound
  from zero, and reject the others by type.
- Reading B: any creep law is accepted, and a suitable melt law is the caller's obligation, which the
  docstring should state.
- Modeled: neither; `Melt.Valid` is assumed in `suspension-fluidity-inverts-viscosity`,
  `suspension-rate-inverts-stress`, `suspension-residual-root-inverts-stress` and the entries on
  derivatives
- Why: the constructor accepts any `AbstractCreepLaw`. The docstring says that `compute_εII` "returns
  `NaN` [...] if it finds no strain rate". The stress of `PeierlsCreep` does not exceed `4.9e9`, so no
  strain rate has the stress `1.0e10`. With
  `s = Suspension(PeierlsCreep(); crystals = Vona2011_Crystals())`,
  `compute_εII(s, 1.0e10; T = 1000.0, ϕ_x = 0.2, ϕ_gas = 0.0)` is `3.26e11`, and `compute_τII` at that
  strain rate is `4.9e9`. Below the Peierls stress, at `1.0e8`, the pair agrees. A melt with negative
  viscosity throws a `DomainError` in the iteration:
  `compute_εII(Suspension(LinearViscous(; η = -1.0e5Pa * s); crystals = Vona2011_Crystals()), 1.0e3; ϕ_x = 0.2, ϕ_gas = 0.0)`.
- Ruling: open

## Creep laws: what do they return at a state outside their domain?

- Julia: the compute functions of all creep laws. No constructor can check these arguments.
- Reading A: a state outside the domain should give `NaN`, as `Suspension` and the melt viscosities do.
- Reading B: a valid state is the caller's obligation, which the docstrings should state.
- Modeled: neither; the entries of the laws assume `0 < T` (`0 < T + T_O` for `ArrheniusType`), `0 < d`,
  `0 < f`, a stress or strain rate that is not negative, and volume fractions in their range
- Why: with `law = DislocationCreep(; n = 3, A = 1.0e-20Pa^-3 / s, V = 0m^3 / mol)`:
  - `T`: `compute_εII(law, 1.0e6; T = -1000.0)` is `3.3e23`, `6.2e-27` at `T = 1000.0`, and `0.0` at
    `T = 0.0`. `compute_εII(PeierlsCreep(), 1.0e8; T = -1000.0)` is `3.6e35`, and
    `compute_τII(HerschelBulkley(), 1.0e-15; T = -1000.0)` is `1.0e8`.
  - `d`: `compute_εII(DiffusionCreep(), 1.0e6; T = 1500.0, d = -1.0e-3)` is `-8.7e3` and `Inf` for
    `d = 0.0`. `GrainBoundarySliding`, with `p = -2`, gives the value for `|d|`.
  - `f`: `f = -1.0` throws a `DomainError` for `r = 1.2`. The case `f = 0` is ruled above.
  - `τII`: `compute_εII(law, -1.0e6; T = 1000.0)` is `-6.2e-27`; with `n = 3.5` it throws a `DomainError`.
    `compute_εII(PeierlsCreep(), -1.0e8; T = 1000.0)` is `6.4e-15`, and
    `compute_τII(PowerlawViscous(), -1.0e-15)` is `1.0e3`, both positive.
  - `mH2O`: `compute_τII(GiordanoMeltViscosity(), 1.0; T = 1500.0, mH2O)` is `0.077` for `1.5`, `126` for
    `-0.001`, and throws a `DomainError` for `-0.02`. `T ≤ CT` gives `NaN`.
  - `ϕ`: `Suspension` gives `NaN` for fractions outside their range.
- Ruling: open

## DruckerPragerCap: may the softened cohesion be negative?

- Julia: `src/Plasticity/DruckerPragerCap.jl`, constructor; also `DruckerPrager` and
  `DruckerPrager_regularised`
- Reading A: the constructors should require a cohesion that is not negative, for the stored value and
  for the range that `softening_C` gives, as they check the range of `softening_ϕ`.
- Reading B: a softening law with values that are not negative is the caller's obligation, which the
  docstrings should state.
- Modeled: neither; `0 ≤ Csoft` is assumed in `druckerpragercap-softening-similar` and
  `druckerpragercap-softening-valid`
- Why: with `soft = LinearSoftening((-5.0e6Pa, 10.0e6Pa), (0.0, 1.0))`,
  `compute_yieldfunction(DruckerPragerCap(; softening_C = soft); P = 0.0, τII = 0.0, EII = 1.0)` is
  `4.33e6`: the material yields without stress. `DruckerPrager(; softening_C = soft)` gives the same.
  The cap rejects a stored `C < 0`; the other two laws, whose entries do not constrain `C`, accept it:
  `compute_yieldfunction(DruckerPrager(; C = -10.0e6Pa); P = 0.0, τII = 0.0)` is `8.66e6`.
  `druckerpragercap-softening-similar` also needs a stored `C > 0`. The constructor accepts `C = 0` with
  `ϕ = 0` or `pT = 0`; `pT` is then not scaled, which `druckerpragercap-softening-valid` covers.
- Ruling: open

## DruckerPrager: is the plastic multiplier defined for a negative dilation angle?

- Julia: `src/Plasticity/DruckerPrager.jl`, constructor and `lambda`
- Reading A: `Ψ ≥ 0`, and the constructor should reject a negative angle.
- Reading B: compaction with `Ψ < 0` is allowed, and `lambda` needs a time step for which
  `ηve + ηvp + K dt sin(Ψ) sin(ϕ) > 0`. This is the caller's obligation, which the docstring of `lambda`
  should state.
- Modeled: A, in `druckerprager-multiplier`, which assumes `0 ≤ sin(Ψ)`
- Why: the constructor requires only a finite `Ψ`, and a comment in `src/Plasticity/Plasticity.jl` says
  that it may be negative, for compaction. For a trial yield function `F = 1.0e6 > 0`,
  `lambda(1.0e6, DruckerPrager(; Ψ = -10), 1.0e19, 0.0; K = 3.0e10, dt = 1.0e10)` is `-6.2e-14`, a
  negative multiplier. It is `2.8e-14` for `Ψ = 10`, and `1.35e-13` for `Ψ = -10` with `dt = 1.0e9`. In
  between, where the sum crosses zero, it is unbounded.
- Ruling: open

## DecaySoftening: should the constructor reject `n < 0`?

- Julia: `src/Softening/Softening.jl`, constructor of `DecaySoftening`
- Reading A: `n ≥ 0`, and the constructor should throw otherwise.
- Reading B: the sign is the caller's obligation. The docstring says that `n ≥ 0` "for a value that
  decays".
- Modeled: neither; `0 ≤ n` and a parameter `≥ 0` are assumed in `softening-decay-decreasing`
- Why: `DecaySoftening(; n = -0.1)(x, 10.0e6)` is `1.0e7` at `x = 0.0` and `2.0e8` at `x = 1.0`. The value
  grows without bound. `LinearSoftening` can harden as well, but only up to `min_value`
  (`softening-linear-hardening`).
- Ruling: open

## Plasticity: what do the laws return at a state outside their domain?

- Julia: `compute_yieldfunction` of the three laws, `lambda`, and the softening laws. No constructor
  can check these arguments.
- Reading A: such a state should give `NaN` or throw.
- Reading B: a valid state is the caller's obligation, which the docstrings should state.
- Modeled: neither; the entries assume `0 ≤ τII`, `0 ≤ perturbation_C`, `0 ≤ λ̇`, an accumulated strain
  that is not negative, and for `lambda` `0 < ηve` and `ηvp`, `K`, `dt`, `h` not negative
- Why: `compute_yieldfunction(DruckerPrager(); P = 0.0, τII = 0.0, perturbation_C = -1.0)` is `8.66e6`, as
  for `DruckerPragerCap()`. `compute_yieldfunction(DruckerPrager(); P = 1.0e7, τII = -1.0e6)` is
  `-1.47e7`. `lambda(1.0e6, DruckerPrager(), ηve, 0.0)` is `Inf` for `ηve = 0.0` and `-1.0e-13` for
  `ηve = -1.0e19`. `DecaySoftening()(-0.1, 1.0e7)` throws a `DomainError`, as its docstring says.
- Ruling: open

## Elasticity: is a finite `Kb` a condition of the volumetric functions?

- Julia: `src/Elasticity/Elasticity.jl`, `compute_p`, `compute_εvol` and their derivatives
- Reading A: an incompressible law, `Kb = Inf`, has no volumetric strain rate or pressure, and these
  functions should throw for it. The constructor has to accept it: it is the default.
- Reading B: a finite `Kb` is the caller's obligation. The docstring of `compute_p` states what it
  returns for `Kb = Inf`.
- Modeled: B; `Kb` is a positive real number in `elasticity-inverse-pressure`,
  `elasticity-inverse-volumetric-strain-rate` and `elasticity-derivative-volumetric-strain-rate`, and
  `ν < 1/2` in the entries on the moduli
- Why: with `e = SetConstantElasticity(; G = 10e9Pa, ν = 0.5)`,
  `compute_p(e, 0.0; P_old = 1.0e8, dt = 1.0e10)` is `NaN`, and it is `-Inf` for a volumetric strain rate
  of `1.0e-15`. `compute_εvol(e, 2.0e8; P_old = 1.0e8, dt = 1.0e10)` is `-0.0`.
- Ruling: open

## Elasticity: what do the laws return for `dt ≤ 0`?

- Julia: `src/Elasticity/Elasticity.jl`, the compute functions. No constructor can check `dt`.
- Reading A: `dt ≤ 0` should give `NaN` or throw.
- Reading B: `dt > 0` is the caller's obligation, which the docstrings should state.
- Modeled: neither; `0 < dt` is assumed in the entries on inverse pairs and in
  `elasticity-derivative-strain-rate` and `elasticity-derivative-volumetric-strain-rate`
- Why: with `e = SetConstantElasticity(; G = 10e9Pa, ν = 0.25)`,
  `compute_εII(e, 1.0e6; τII_old = 0.0, dt)` is `Inf` for `dt = 0.0` and `-5.0e-15` for `dt = -1.0e10`. With
  `τII_old = 1.0e6` and `dt = 0.0` it is `NaN`. An omitted `dt` is `1`, without a message.
- Ruling: open

## Density laws: should the constructors reject a density `≤ 0`?

- Julia: `src/Density/Density.jl`, constructors of `ConstantDensity`, `PT_Density` and
  `Compressible_Density`, and the laws that contain a density law
- Reading A: the reference density must be positive, and the constructors should throw.
- Reading B: a positive density is the caller's obligation. The docstring of `BubbleFlow_Density` says
  so for its two densities; the others do not.
- Modeled: neither; `0 < ρ0` is assumed in `mixtures-pt-negative` and `mixtures-pt-below-compressible`,
  and positive densities of the phases in the `mixtures-bubble-*` entries, `mixtures-pyroclast-bounds`,
  `mixtures-pyroclast-below-gas`, the `heatcapacity-threephase-*` entries and `conductivity-moitra-positive`
- Why: `PT_Density(; ρ0 = -2900kg / m^3)(; P = 1.0e8, T = 1000.0)` is `-3127`. The mixtures can hide the
  sign. With `ρmelt = ConstantDensity(; ρ = -2300kg / m^3)`,
  `compute_heatcapacity(ThreePhase_HeatCapacity(; ρ = ThreePhase_Density(; ρmelt)); P = 1.0e8, T = 1200.0, ϕ_x = 0.3, ϕ_gas = 0.1)`
  is `1935`, and `1447` with the default melt density of `2300`.
  `BubbleFlow_Density(; ρgas = ConstantDensity(; ρ = -1kg / m^3), c0 = 0.05)(; P = 1.0e6)` is `-22`, and `0.0`
  with `ρ = 0kg / m^3`.
- Ruling: open

## Density laws: what do they return at a state outside their domain?

- Julia: the call methods in `src/Density/Density.jl`. No constructor can check these arguments.
- Reading A: such a state should give `NaN`, as `HalbachChatterjee_Density` and `RedlichKwong_Density` do
  for `P ≤ 0`, and as `ThreePhase_HeatCapacity` does for its fractions.
- Reading B: a valid state is the caller's obligation, which the docstrings should state.
- Modeled: neither; the entries assume `0 < T` or `T0 < T`, `0 ≤ P` or `0 < P`, volume fractions between 0
  and 1 with a sum of at most 1, and positive partial molar volumes in the melt law
- Why: silent, finite results are
  - `ThreePhase_Density()(; P = 1.0e8, T = 1200.0, ϕ_x = 0.8, ϕ_gas = 0.5)`: `1480`, with a melt fraction of
    `-0.3`;
  - `MeltDependent_Density()(; ϕ = 1.5)`: `1850`, below both phase densities;
  - `BubbleFlow_Density(; c0 = 0.05)(; P = -1.0e6)`: `21.58`, the value at `P = 1.0e6`;
  - `IdealGas_Density()(; P = 1.0e8, T = -100.0)`: `-2167`, and `Inf` at `T = 0.0`;
  - `Melt_DensityX()(; P = 2.0e10, T = 1473.15)`: `-1.67e4`, which the docstring describes.

  The two Redlich-Kwong laws return `NaN` for `P < 0`, and `HalbachChatterjee_Density` for `T ≤ 0`.
- Ruling: open

## Conductivity laws: should the constructors reject coefficients that make `k ≤ 0`?

- Julia: `src/Energy/Conductivity.jl`, constructors of `ConstantConductivity`, `TP_Conductivity` and
  `IAPWS_H2O_Conductivity`; `src/Energy/HeatCapacity.jl`, constructor of `ConstantHeatCapacity`
- Reading A: `k > 0`, `Cp > 0`, `a, b > 0` and `c, d ≥ 0` are required, and the constructors should throw.
  For the coefficients `L0` of the IAPWS law no simple condition is known.
- Reading B: coefficients that give a positive conductivity are the caller's obligation, which the
  docstrings should state.
- Modeled: neither; assumed in `conductivity-tp-decreasing-temperature`,
  `conductivity-tp-increasing-pressure`, `conductivity-iapws-formula`, `conductivity-iapws-homogeneous`,
  and for the laws inside a mixture in the `conductivity-gas-*` and `conductivity-maxwell-*` entries and
  `conductivity-moitra-positive`
- Why: none of these constructors checks its values.
  - `TP_Conductivity(; b = -474.0Watt / m)(; T, P = 0.0)` is `-0.077` at 300 K and `0.74` at 1000 K.
  - `TP_Conductivity(; c = -300K)(; T, P = 0.0)` is `-473`, `Inf` and `475` at 299 K, 300 K and 301 K.
  - `Maxwell_Conductivity(; kmatrix = ConstantConductivity(; k = 2.0Watt / m / K), kgas = ConstantConductivity(; k = -0.1Watt / m / K))(; ϕ_gas = 0.3)`
    is `1.17`, positive in spite of the gas.
  - `GasMixture_Conductivity(; kh2o = ConstantConductivity(; k = 0.1Watt / m / K), kco2 = ConstantConductivity(; k = 0Watt / m / K))(; X_co2 = 0.0)`
    is `NaN`, though the mixture has no CO2.
  - `IAPWS_H2O_Conductivity(; L0)(; P = 1.0e8, T = 1200.0)` is `-0.24` with the default `L0` negated, and
    `0.24` with the default.
- Ruling: open

## Energy laws: should `T_g ≤ 0` or a negative heat source be rejected?

- Julia: `src/Energy/HeatCapacity.jl`, constructor of `T_HeatCapacity_Moitra_smoothed`;
  `src/Energy/RadioactiveHeat.jl`, constructor of `ExpDepthDependentRadioactiveHeat`
- Reading A: `Tg > 0` and `H_0 ≥ 0`, and the constructors should throw, as they do for `ΔTg` and `h_r`.
- Reading B: these are the caller's obligation, which the docstrings should state.
- Modeled: neither; `0 < Tg` is assumed in `heatcapacity-smoothed-between-branches` and `0 < H_0` in
  `heating-radioactive-decreasing`
- Why: `compute_heatcapacity(T_HeatCapacity_Moitra_smoothed(; Tg = -1000K); T = 900.0)` is `1700`, the melt
  branch, and `1203` with `Tg = 1000K`.
  `compute_radioactive_heat(ExpDepthDependentRadioactiveHeat(; H_0 = -1.0e-6Watt / m^3); z = 1.0e4)` is
  `-3.7e-7`, a heat sink.
- Ruling: open

## Energy laws: what do they return at a state outside their domain?

- Julia: the call methods in `src/Energy`. No constructor can check these arguments.
- Reading A: such a state should give `NaN`.
- Reading B: a valid state is the caller's obligation, which the docstrings should state.
- Modeled: neither; the entries assume `0 < T` or the temperature range of the fit, `0 ≤ P`, and
  fractions between 0 and 1
- Why: the fits return negative values without a message:
  `compute_heatcapacity(T_HeatCapacity_Whittington(); T = 100.0)` is `-1316`,
  `T_Conductivity_Whittington()(; T = 100.0)` is `-19.9`, and
  `T_Conductivity_Whittington_parameterised()(; T = 3000.0)` is `-8.8`. `TP_Conductivity()(; T = -77.0)` is
  `Inf`. A negative `T` throws a `DomainError` in `T_HeatCapacity_Moitra` and `IAPWS_H2O_Conductivity`.
  Fractions out of range give `NaN` in `ThreePhase_HeatCapacity`, `GasMixture_Conductivity` and
  `Maxwell_Conductivity`.
- Ruling: open

## Permeability laws: are zero coefficients and any stored porosity valid?

- Julia: `src/Permeability/Permeability.jl`, constructors of the Hazen, power-law and Carman-Kozeny laws
- Reading A: `C`, `c`, `k0` and `n` must be positive and the stored `ϕ` of `PowerLawPermeability` must lie
  between 0 and 1, and the constructors should throw otherwise.
- Reading B: zero gives an impermeable or a constant law, which is allowed, and the stored `ϕ` does not
  enter the law. The docstrings state both.
- Modeled: B, in `PowerLaw.Valid` and `CarmanKozeny.Valid`. The strict conditions are assumed only in
  `permeability-hazen-increasing`, `permeability-powerlaw-increasing`,
  `permeability-carmankozeny-increasing` and `permeability-powerlaw-stored-porosity`
- Why: `compute_permeability(PowerLawPermeability(; k0 = 0m^2), (; ϕ = 0.1))` is `0.0`, and with `n = 0`
  the permeability is `1.0e-12` even at `ϕ = 0.0`.
  `compute_permeability(PowerLawPermeability(; ϕ), (; ϕ = 0.1))` is `1.0e-15` for a stored `ϕ` of `0.05`,
  `1.5` and `-1.0`.
- Ruling: open

## Permeability laws: what do they return for a porosity outside `[0, 1]`?

- Julia: the call methods in `src/Permeability/Permeability.jl`. No constructor can check `ϕ`.
- Reading A: such a porosity should give `NaN`.
- Reading B: a valid porosity is the caller's obligation, which the docstrings should state.
- Modeled: neither; the entries assume `0 ≤ ϕ`, and `ϕ ≤ 1` in `permeability-powerlaw-bounds`
- Why: `compute_permeability(PowerLawPermeability(), (; ϕ))` is `-1.0e-15` for `ϕ = -0.1` and `3.4e-12`, above
  `k0`, for `ϕ = 1.5`. For `ϕ = -0.1` and `n = 2.5` it throws a `DomainError`.
## Creep laws: must a unitful result have exactly the dimension of a strain rate or a stress?

- Julia: unitful methods of `compute_εII`, `compute_τII`, `dεII_dτII` and `dτII_dεII` in
  `src/CreepLaw/DislocationCreep.jl`, `src/CreepLaw/DiffusionCreep.jl` and
  `src/CreepLaw/GrainBoundarySliding.jl`
- Reading A: yes, so that the result converts to `1/s` or `Pa`.
- Reading B: the dimension is that of the Unitful expression, up to the rounding of its exponents.
- Modeled: neither. The theorems are about values in consistent units.
- Why: Unitful turns a power with a `Float64` exponent into a rational exponent, which for 2.9 is not
  `29//10`. For `p = first(GeoParams.GBS.dry_olivine_disGBS_Hansen_2011())` (`n = 2.9`) the product
  `A τ^n d^p` at `1e8Pa` has a length exponent of about 1e-16, and Unitful does not convert it to
  `1/s`. Integer exponents are affected too, because `1/n` is not exact, mostly in `dτII_dεII`. Of
  the 104 dislocation, diffusion and grain-boundary sliding laws of the database, 66 have at least
  one such result among the four functions. The values are correct, and plain numbers and
  nondimensional laws are not affected.
- Ruling: (ruled: A, by rounding the unit. The result is converted to `s^-1`, `Pa`, `Pa^-1 s^-1` or
  `Pa s` if the exponents of its dimension are within 1e-4 of the expected ones; otherwise the
  method throws an `ArgumentError` with the law and the dimension.)
