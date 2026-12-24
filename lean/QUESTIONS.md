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
  rate is `2.5e-4`; at `ε = 0` it gives `-Inf` and `Inf`. The value is also a
  starting guess of the Newton iterations of `CompositeRheology`:
  `CompositeRheology(SetPeierlsCreep(GeoParams.Peierls.dry_olivine_Demouchy_2013),
  LinearViscous(; η = 1e21Pa * s))` strains faster than that at any stress.
- Ruling: (ruled: B. The derivative is zero where the stress is constant. The
  stress of a composite of serial elements is zero where its elements strain
  faster than the given rate at zero stress.)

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
