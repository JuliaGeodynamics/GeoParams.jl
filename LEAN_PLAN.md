# Checking GeoParams.jl against a Lean 4 specification

## What Lean can and cannot check here

Lean cannot read or run Julia. So "Lean checks GeoParams" means two
separate things, joined by a bridge:

1. **Spec proofs (Lean only).** Each material law is written once in Lean as
   a mathematical specification, and Lean proves properties of it over ℝ
   (Mathlib): inversion, monotonicity, positivity, invariance, well-posedness.
   This shows the *model* is sound, not that the Julia code is correct.
2. **Conformance (Lean → Julia).** The *same* Lean definitions are evaluated
   in `Float` to produce golden vectors. A Julia test compares GeoParams
   output against them. That links the Julia code to the proven spec.

Not covered, by design:

- IEEE floating-point behavior: proofs are over ℝ. Rounding, overflow and
  `Float32` precision stay covered by the existing Julia tests
  (`test_Float32.jl`, `test_AD.jl`).
- Convergence of the Newton loops in
  `src/CompositeRheologies/NonlinearIterations.jl`. Lean proves the root they
  look for exists and is unique; whether Newton reaches it is left to tests.
- Units/`GeoUnit` plumbing, GPU kernels, allocation-freedom, plotting, data
  tables.

## Bugs found by Lean are fixed in GeoParams

When a proof fails or a golden vector disagrees, find the cause. If GeoParams
is wrong, fix it in `src/` and add a Julia regression test next to the existing
tests for that law. The spec is not weakened to fit the code, and the tolerance
is not loosened to hide a mismatch. Change the spec only when the spec itself
is wrong, and give the reason in the commit message.

## Avoiding a second, hand-copied spec

The main risk is that the Lean spec and the Float evaluator drift apart (then
the proofs say nothing about the golden vectors). Avoid this by writing each
law **once**, generic over a small scalar class:

```lean
-- lean/GeoParamsSpec/Scalar.lean
class Scalar (α : Type) extends Add α, Sub α, Mul α, Div α, Neg α, Inv α, Zero α, One α,
    NatCast α where
  exp : α → α
  rpow : α → α → α
  -- sqrt, log, log1p, expm1, sin, cos, acos, cbrt, isZero, lt, le

-- lean/GeoParamsSpec/CreepLaw/Dislocation.lean: one definition, used twice
def εII [Scalar α] (p : Params α) (τ T P f : α) : α :=
  p.A * rpow (τ * p.FT) p.n * rpow f p.r * exp (-(p.E + P * p.V) / (p.R * T)) / p.FE
```

- `instance : Scalar ℝ` (noncomputable, Mathlib): theorems are stated here.
  Where useful, `*_def` lemmas proved by `rfl` unfold the generic
  definition to plain `Real` arithmetic for the proofs.
- `instance : Scalar Float`: `lake env lean --run Golden.lean` evaluates the same `def`.

The class carries no algebraic laws: `Float` is not a field, so it only
supplies operations for evaluation.

### Encodings

| Julia | Lean over `Scalar` |
|---|---|
| `log1p(x)`, `expm1(x)`, `acos(x)`, `cbrt(x)` | same names; `-expm1(-x)` is `-expm1 (-x)`, not `1 - exp (-x)`, which cancels in `Float` for small `x` |
| `hypot(a, b)` | `sqrt (a*a + b*b)` |
| `log10(x)`, `exp10(x)` | `log x / log 10`, `rpow 10 x` |
| `tan(x)` | `sin x / cos x` |
| `abs`, `max`, `min`, `clamp`, `copysign` | `if` with `lt` |

## Repository layout

```
lean/
  lean-toolchain, lakefile.toml, lake-manifest.json   # pinned Lean and Mathlib
  GeoParamsSpec.lean          # root import, one line per module
  GeoParamsSpec/
    Scalar.lean               # the scalar class
    Registry.lean             # `Status` and `Entry`
    GoldenFormat.lean         # CSV output of the golden writers
    TensorAlgebra.lean  Elasticity.lean  MeltFraction.lean
    Composite.lean  Scaling.lean  Softening.lean
    CreepLaw/     Dislocation  Diffusion  GrainBoundarySliding  Peierls
                  VolumeBoundaryDiffusion
    Plasticity/   DruckerPrager  DruckerPragerCap
  Golden.lean                 # writes the golden CSVs
  Golden/<Name>.lean          # optional: writer of one more CSV, with its own `main`
  Audit.lean                  # checks the registry, writes registry.tsv
  registry.tsv                # generated and committed
  pins/<Module>.txt           # Julia source each module models
  coverage.tsv                # status of every file in src/
  reviews/<Module>.tsv        # review verdicts
  REVIEW_PROMPT.md            # instructions and rubric for reviewers
  QUESTIONS.md                # unclear intent and the maintainers' rulings
test/
  lean_golden/*.csv           # golden vectors, generated and committed
  lean_golden/common.jl       # CSV reader and tolerances
  test_LeanConformance.jl     # GeoParams against the golden vectors
  test_LeanManifest.jl        # pins, coverage, reviews, refutations
```

A *law module* is any file under `GeoParamsSpec/` except `Scalar`, `Registry`
and `GoldenFormat`. `<Module>` is its path with dots, such as
`CreepLaw.Dislocation`. The files use the Lean module system (`module` /
`public import`) because Mathlib warns otherwise, and `--wfail` would fail on
that warning.

## What is specified

| Julia code | Lean theorems (over ℝ) |
|---|---|
| `DislocationCreep` `compute_εII` / `compute_τII` / `dεII_dτII` / `dτII_dεII` | for n, A, F_T, F_E > 0 and f > 0: ε > 0 for τ > 0; ε strictly increasing in τ; τ(ε(τ)) = τ and ε(τ(ε)) = ε; both derivative functions are the true derivatives (`HasDerivAt`) |
| `DiffusionCreep` (same four functions) | all of the above, transferred by folding `dᵖ` into `A` |
| `second_invariant` (component, Voigt-tuple, four staggered forms) | component and Voigt forms agree (2D, 3D); 2D invariant ≥ 0; zero iff the tensor is zero (2D, 3D); each staggered form equals the collocated one for uniform neighbors |
| `tensor_rotation`, `rotate_elastic_stress2D`, `rodrigues_euler`, `rotate_elastic_stress3D` | 2D rotation preserves trace and invariant; Rodrigues matrix is orthogonal for a unit axis; 3D rotation preserves the invariant; 3D rotation with vorticity (0, 0, 2ω) equals the 2D rotation with ω and leaves zz unchanged |
| `DruckerPrager` yield function, `∂Q∂τ`, `plastic_strain`, `lambda` | 3D `∂Q∂τ` is the gradient of τII in the six Voigt components; 2D `∂Q∂τ` is the plane-strain restriction of 3D; equivalent plastic strain √(2/3 ε:ε) of the flow equals \|λ̇\|/√3 (2D and 3D); `lambda` satisfies viscoplastic consistency (F after the stress, pressure and hardening corrections = η_vp λ̇) |
| `DruckerPragerCap` cohesion softening and mode-switch pressure | softening keeps the ratio of tensile strength to cohesion; scaling both by r scales the switch pressure by r. Defined over ℝ only, so it has no golden CSV |
| `ConstantElasticity`, `SetConstantElasticity` | `compute_τII` / `compute_εII` invert each other; derivatives are correct; the (Kb, ν), (E, ν), (Kb, G) branches agree with the (G, ν) relations; (Kb, G) with positive moduli gives −1 < ν < ½ |
| `MeltingParam_Caricchi`, `_Smooth3rdOrder`, `_Quadratic`, `_4thOrder`, `_5thOrder`, `_Assimilation` | range, monotonicity, values and continuity at T_s and T_l, and derivatives; the exact claims are the `meltfraction-*` rows of `lean/registry.tsv` |
| Composite rheology (series elements, `local_iterations_εII`) | given each εᵢ(τ) continuous, strictly increasing, εᵢ(0)=0, unbounded: Σεᵢ(τ)=ε has exactly one root τ ≥ 0 (IVT + strict monotonicity); effective viscosity is the harmonic combination for linear elements |
| Nondimensionalization (`src/Units.jl`) of `DislocationCreep`, `DiffusionCreep` | a parameter of dimension Pa^a m^b s^c K^d mol^e divided by σ^a L^b t^c Θ^d N^e gives ε_nd(τ/σ, T/Θ, P/σ, f/σ, d/L) = ε t; the Arrhenius exponent is invariant |
| `GrainBoundarySliding` | ε strictly increasing, τ and ε inverses, derivatives; transferred via diffusion creep with r = 0 |
| `PeierlsCreep`, `NonLinearPeierlsCreep` | Peierls: `compute_τII` inverts `compute_εII` and ε is strictly increasing on 0 ≤ F_T τ ≤ τ_P. Nonlinear Peierls: ε strictly increasing for τ > 0 |
| `VolumeBoundaryDiffusionCreep` | coefficient > 0; τ, ε inverses; derivatives correct |
| `LinearSoftening`, `DecaySoftening` | linear: clamped ramp, values in [min, max], continuous, antitone; decay: antitone for x ≥ 0, equals max at 0 |

`lean/coverage.tsv` lists what is not covered and why.

## Registry, pins, coverage and reviews

A proof shows that a statement is true, not that it says something about
GeoParams. These records tie each statement to the code.

- **Registry.** A law module ends with `def entries : List Registry.Entry`,
  which gives each theorem that states a property of the Julia code an id. The
  theorem's docstring states the property and its source. `Audit.lean` rejects
  axioms beyond the three standard ones (so also `sorry`), bad or duplicate
  ids, a status that does not match the statement, and a theorem with
  hypotheses but no `<theorem>_witness` showing that they can hold together. It
  then writes `registry.tsv`. It reports modules without entries as
  `UNMIGRATED` and other public theorems as `UNREGISTERED`, without failing.
- **Pins.** `pins/<Module>.txt` holds verbatim copies of the Julia definitions
  a module models, each under a header `### <path> => <Lean def>, ...`. Each
  copy must occur exactly once in its file, whitespace aside.
- **Coverage.** `coverage.tsv` marks every file in `src/` as `modeled`, with the
  modules that pin it, or `excluded: <reason>`. A new source file needs a row.
- **Reviews.** Someone other than the author judges every entry `FAITHFUL` or
  `HOLLOW` following `REVIEW_PROMPT.md`. A review carries a hash of the module,
  the `GeoParamsSpec` modules it imports and its pin file, so changing any of
  them makes the review stale.

`test_LeanManifest.jl` checks all of this except the audit, without Lean.

### When a pin is stale

`stale pin: <Module>, <path>` means that a modeled Julia definition changed:

1. Copy the new definition into `lean/pins/<Module>.txt`.
2. If the mathematics changed, update the Lean definitions and proofs, and
   regenerate the golden CSVs.
3. If the module has a review, have it reviewed again. The pin is part of the
   key, so this holds even when the mathematics is unchanged.

Without a Lean installation, do step 1 and ask for help with the rest in the
pull request.

### Refutations

When the code violates a documented property, register the proof of its
negation with `status := .refuted` and reproduce it with `@test_broken` in a
`@testset "refuted: <id>"`. This state is temporary: before a pull request
opens, either `src/` or the documentation is fixed, and no refuted entry or
`@test_broken` remains. A documented quirk is a proven entry about the actual
behavior, tested with `@test`. When the intent is unclear, add an item to
`QUESTIONS.md` for a maintainer to rule on.

## Golden vectors (the Lean → Julia bridge)

- Each writer produces self-contained rows: parameters, inputs, outputs. Julia
  rebuilds the struct from the row.
- Values are written as the hex bits of the `Float64` (`0x3ff0…`). Lean's
  decimal `Float` printing rounds to 6 digits, so decimal text is not exact.
- The Julia tests compare with `rtol = 1e-12`, and `1e-10` for the stress found
  by the composite Newton solve. Mismatches fail.
- Results that cancel to zero in exact arithmetic (rotations, yield function)
  get an absolute tolerance of `rtol` times the input magnitude. The
  4th/5th-order melt fits sum terms up to ~10⁵ to give ϕ ≤ 1, so their
  tolerance is `rtol · Σ|cₖ|Tᵏ`.
- The CSVs are committed so the Julia test suite does not need Lean. They are
  bit-exact only for Apple's libm; regenerate them on macOS.

## Running the checks

From `lean/`, after `lake exe cache get` has fetched the Mathlib oleans:

```sh
lake build --wfail
for f in $(git ls-files -co Golden.lean Golden); do
  lake env lean --run "$f" ../test/lean_golden || exit 1
done
lake env lean Audit.lean
```

Commit the CSVs and `registry.tsv` if they changed. From the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.test(; test_args=["test_Lean"])'
```

## CI

`.github/workflows/Lean.yml` runs on pushes to `main` and on pull requests that
touch `lean/**`, `test/**` or the workflow itself. It fails when

1. `lake build --wfail` fails, which includes a proof with `sorry`;
2. the regenerated golden CSVs differ from the committed ones;
3. the audit fails, or `registry.tsv` differs from the committed one;
4. `@test_broken` occurs anywhere in `test/`.

The writers are interpreted, not compiled: linking an executable against Mathlib
takes ~20 minutes.

`CI.yml` runs the two Julia test files on every OS and Julia version, with no
Lean install. They fail when GeoParams no longer matches the golden vectors, or
when a pin, coverage row or review is missing or stale. Changes to `src/`
therefore do not need the Lean job.

The Lean and Mathlib versions are pinned. Mathlib breaks often, so bump them
deliberately.
