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
- Modeled: B, in `bounded`, `boundedSolidusFirst` and the refuted entry
  `meltfraction-bounds-agree-any-order`. The theorems about `T_s`-to-`T_l`
  behavior assume `T_s < T_l`.
- Why: no constructor checks the order. For `T_l < T < T_s` the docstrings
  promise both `ϕ = 1` and `ϕ = 0`, and the laws disagree: at `T_s = 1300 K`,
  `T_l = 1000 K`, `T = 1100 K` the quadratic and assimilation laws test
  `T > T_l` first and return `1.0`, the polynomial laws test `T < T_s` first and
  return `0.0`. At `T_s = T_l = T` the quadratic and assimilation laws divide
  zero by zero and return `NaN`.
- Ruling: open

## Melt fraction: where is the assimilation `dϕ/dT` continuous?

- Julia: `src/MeltFraction/MeltingParameterization.jl`, docstring of
  `MeltingParam_Assimilation`: "with ϕ and dϕ/dT continuous for any a > 0"
- Reading A: the formula in `X` is continuously differentiable between `T_s` and
  `T_l`, in particular at `X = 1/2`.
- Reading B: `compute_dϕdT` is continuous at every temperature.
- Modeled: A, in `meltfraction-assimilation-derivative-continuous`
- Why: the sentence follows the formula and precedes the bounds. B is false with
  `apply_bounds = true`: `compute_dϕdT` is `0` outside `[T_s, T_l]` and
  `k a / (T_l - T_s) > 0` at both ends. If A is meant, the docstring could say
  "between `T_s` and `T_l`".
- Ruling: open
