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
