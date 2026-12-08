# Plan: checking GeoParams.jl against a Lean 4 specification

## What Lean can and cannot check here

Lean cannot read or run Julia. So "Lean checks GeoParams" has to mean two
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
is wrong, fix it in `src/`. The spec is not weakened to fit the code, and the
tolerance is not loosened to hide it. Each fix gets a Julia regression test
next to the existing tests for that law (e.g. `test/test_DislocationCreep.jl`).
Change the spec only when the spec itself was wrong, and record the reason in
the commit message.

## Avoiding a second, hand-copied spec

The main risk is that the Lean spec and the Float evaluator drift apart (then
the proofs say nothing about the golden vectors). Avoid this by writing each
law **once**, generic over a small scalar class:

```lean
-- lean/GeoParamsSpec/Scalar.lean
class Scalar (α : Type) extends Add α, Sub α, Mul α, Div α, Neg α, Inv α, One α where
  exp  : α → α
  rpow : α → α → α

-- lean/GeoParamsSpec/CreepLaw/Dislocation.lean: one definition, used twice
def εII [Scalar α] (p : Params α) (τ T P f : α) : α :=
  p.A * rpow (τ * p.FT) p.n * rpow f p.r * exp (-(p.E + P * p.V) / (p.R * T)) / p.FE
```

- `instance : Scalar ℝ` (noncomputable, Mathlib): theorems are stated here.
  Each law has `*_def` lemmas, proved by `rfl`, that unfold the generic
  definition to plain `Real` arithmetic for the proofs.
- `instance : Scalar Float`: `lake env lean --run Golden.lean` evaluates the same `def`.

The class carries no algebraic laws: `Float` is not a field, so it only
supplies operations for evaluation.

## Repository layout

```
lean/
  lean-toolchain            # pinned Lean version
  lakefile.toml             # Mathlib dependency; `golden` executable
  GeoParamsSpec.lean        # root import
  GeoParamsSpec/
    Scalar.lean
    TensorAlgebra.lean          # done
    CreepLaw/Dislocation.lean   # done
    CreepLaw/Diffusion.lean     # done
    CreepLaw/GrainBoundarySliding.lean      # done
    CreepLaw/Peierls.lean                   # done (linear and nonlinear)
    CreepLaw/VolumeBoundaryDiffusion.lean   # done
    Composite.lean              # done
    Plasticity/DruckerPrager.lean   # done
    Elasticity.lean             # done
    MeltFraction.lean           # done
    Scaling.lean                # done
    Softening.lean              # done
  Golden.lean               # writes CSVs; run with `lake env lean --run`
test/
  lean_golden/*.csv         # committed output of Golden.lean
  test_LeanConformance.jl   # picked up by ParallelTestRunner's find_tests
```

CI builds with `lake build --wfail`, which turns `declaration uses 'sorry'`
into a build failure, so an unfinished proof cannot pass. The files use the
Lean module system (`module` / `public import`) because Mathlib warns
otherwise, and `--wfail` would fail on that warning.

## Targets, in priority order

Each row = one Lean file with its theorems plus one golden CSV.

| Julia code | Lean theorems (over ℝ) |
|---|---|
| **done:** `DislocationCreep` `compute_εII` / `compute_τII` / `dεII_dτII` / `dτII_dεII` | for n, A, F_T, F_E > 0 and f > 0: ε > 0 for τ > 0; ε strictly increasing in τ; τ(ε(τ)) = τ and ε(τ(ε)) = ε; both derivative functions are the true derivatives (`HasDerivAt`) |
| **done:** `DiffusionCreep` (same four functions) | all of the above, transferred by folding `dᵖ` into `A` |
| **done:** `second_invariant` (component, Voigt-tuple, four staggered forms) | component and Voigt forms agree (2D, 3D); 2D invariant ≥ 0; zero iff the tensor is zero (2D, 3D); each staggered form equals the collocated one for uniform neighbors |
| **done:** `tensor_rotation`, `rotate_elastic_stress2D`, `rodrigues_euler`, `rotate_elastic_stress3D` | 2D rotation preserves trace and invariant; Rodrigues matrix is orthogonal for a unit axis; 3D rotation preserves the invariant; 3D rotation with vorticity (0, 0, 2ω) equals the 2D rotation with ω and leaves zz unchanged |
| **done:** `DruckerPrager` yield function, `∂Q∂τ`, `plastic_strain`, `lambda` | 3D `∂Q∂τ` is the gradient of τII in the six Voigt components; 2D `∂Q∂τ` is the plane-strain restriction of 3D; equivalent plastic strain √(2/3 ε:ε) of the flow equals \|λ̇\|/√3 (2D and 3D); `lambda` satisfies viscoplastic consistency (F after the stress, pressure and hardening corrections = η_vp λ̇) |
| **done:** `ConstantElasticity`, `SetConstantElasticity` | `compute_τII` / `compute_εII` invert each other; derivatives are correct; the (Kb, ν), (E, ν), (Kb, G) branches agree with the (G, ν) relations; (Kb, G) with positive moduli gives −1 < ν < ½ |
| **done:** `MeltingParam_Caricchi`, `_Smooth3rdOrder`, `_Quadratic`, `_4thOrder`, `_5thOrder`, `_Assimilation` | Caricchi: ϕ ∈ (0, 1), strictly increasing for b > 0, derivative correct. Smooth3rdOrder: derivative correct where uncapped; default coefficients give dθ/dx < 0 everywhere. Assimilation: ϕ = 0, ½, 1 at T_s, X = ½, T_l. Quadratic: ϕ ∈ [0, 1], monotone on ℝ, continuous at T_s and T_l, derivative correct. 4th/5th order: derivative correct inside (T_s, T_l). Findings below |
| **done:** Composite rheology (series elements, `local_iterations_εII`) | given each εᵢ(τ) continuous, strictly increasing, εᵢ(0)=0, unbounded: Σεᵢ(τ)=ε has exactly one root τ ≥ 0 (IVT + strict monotonicity); effective viscosity is the harmonic combination for linear elements |
| **done:** Nondimensionalization (`src/Units.jl`) of `DislocationCreep`, `DiffusionCreep` | a parameter of dimension Pa^a m^b s^c K^d mol^e divided by σ^a L^b t^c Θ^d N^e gives ε_nd(τ/σ, T/Θ, P/σ, f/σ, d/L) = ε t; the Arrhenius exponent is invariant |
| **done:** `GrainBoundarySliding` | all dislocation-creep theorems, transferred via diffusion creep with r = 0 |
| **done:** `PeierlsCreep`, `NonLinearPeierlsCreep` | Peierls: `compute_τII` inverts `compute_εII` and ε is strictly increasing on 0 ≤ F_T τ ≤ τ_P. Nonlinear Peierls: ε strictly increasing for τ > 0 |
| **done:** `VolumeBoundaryDiffusionCreep` | coefficient > 0; τ, ε inverses; derivatives correct |
| **done:** `LinearSoftening`, `DecaySoftening` | linear: clamped ramp, values in [min, max], continuous, antitone; decay: antitone for x ≥ 0, equals max at 0 |

`NonLinearSoftening` is not covered: Mathlib has no `erfc` to evaluate in
`Float`.

## Golden vectors (the Lean → Julia bridge)

- `lake env lean --run Golden.lean <dir>` writes one CSV per law. Every row is self-contained:
  parameters, inputs, outputs. Julia rebuilds the struct from the row.
- Values are written as the hex bits of the `Float64` (`0x3ff0…`). Lean's
  decimal `Float` printing rounds to 6 digits, so decimal text is not exact.
- Apparatus correction factors (`CorrectionFactor`) are computed in
  `Golden.lean` and checked against the struct's `FT`/`FE` fields.
- Results that cancel to zero in exact arithmetic (rotations, yield function)
  get an absolute tolerance of `rtol` times the input magnitude. The
  4th/5th-order melt fits sum terms up to ~10⁵ to give ϕ ≤ 1, so their
  tolerance is `rtol · Σ|cₖ|Tᵏ`.
- `test_LeanConformance.jl` checks `isapprox(julia, lean; rtol = 1e-12)` row
  by row. Mismatches fail; there is no fallback tolerance.
- The CSVs are committed so the Julia test suite does not need Lean.

## CI

`.github/workflows/Lean.yml`, separate from `CI.yml` so Julia
contributors are not blocked by a Mathlib download on every push. It runs on
pushes to `main` and on PRs touching `lean/**` or `test/lean_golden/**`:

1. `leanprover/lean-action@v1`: elan, Mathlib cache, `lake build --wfail`.
2. `lake env lean --run Golden.lean ../test/lean_golden`. Interpreted, not
   compiled: linking an executable against Mathlib takes ~20 minutes.
3. Fails if `git status --porcelain test/lean_golden` is non-empty (spec
   changed but CSVs not regenerated and committed).

Changes to `src/` do not need the Lean job: the conformance test in `CI.yml`
catches those.

Julia side: `test_LeanConformance.jl` is found by `find_tests` in `test/runtests.jl`, so
the existing `CI.yml` matrix runs it on every OS/version with no Lean install.

Together:
- Lean job fails → a proof broke, a `sorry` slipped in, or the golden CSVs are
  stale.
- Julia job fails → the Julia implementation no longer matches the spec.

Rollout: the Lean job is its own workflow, so it blocks nothing until it is
marked required in branch protection. Mark it required once Phase 1 has been
green for a few weeks.

## Phases

**Phase 0 — pilot (end-to-end on one law). Done locally.**
`lean/` skeleton, `Scalar`, `DislocationCreep` with the theorems above,
`test/lean_golden/DislocationCreep.csv` (144 rows, 3 parameter sets, one per
apparatus), `test_LeanConformance.jl` (864 checks pass at `rtol = 1e-12`),
`Lean.yml`. Mutation check: changing `(TauII * FT)^n` to `^(n * 1.001)` in
`src/CreepLaw/DislocationCreep.jl` fails all 144 `compute_εII` rows. Not
found: any bug in `DislocationCreep`. Still open: a first green run of
`Lean.yml` on GitHub.

**Phase 1 — core kernels. Done locally.** Tensor algebra, diffusion creep,
Drucker–Prager, elasticity, melt fraction: 9 golden CSVs, 9 618 Julia checks.

Bug found and fixed in GeoParams: `plastic_strain` computed
`√(2/3 · dot(v, v))` on the Voigt vector `v = λ̇ ∂Q∂τ`, whose shear entries
are engineering strains, and in 2D omitted the plane-strain `zz`. For
Drucker–Prager with `λ̇ = 1` it returned 0.4246 … 0.8165 depending on the
stress state, instead of 1/√3. It now halves the shear entries and uses
`doubledot`. This also changes the hardening term of `lambda`. Regression
test in `test/test_Plasticity.jl`.

Bug found and fixed in GeoParams: `MeltingParam_Assimilation` used a fixed
rate `2 ln 100`, so its branches met at X = ½ only for a = 1/199 and
ϕ(T_l) = 1 − a. The rate is now `k = 2 ln(1 + 1/(2a))`, which makes ϕ
point-symmetric about X = ½: ϕ(T_s) = 0, ϕ(½) = ½, ϕ(T_l) = 1 for any a > 0
(`assimilation_branches_at_half`, `assimilation_at_solidus`,
`assimilation_at_liquidus`). Regression test in `test/test_MeltingParam.jl`.

Findings in published default fits, documented as docstring warnings and
left unchanged:
- `MeltingParam_5thOrder` decreases between ≈1298 K and ≈1337 K
  (ϕ 0.9070 → 0.9006), so `compute_dϕdT < 0` there.
  `poly5Default_not_monotone`.
- `MeltingParam_4thOrder` gives ϕ ≈ 0.0097 at T_s and ≈ 0.9978 at T_l
  (found by scan; not formalized).

**Phase 2 — composition. Done locally.** `series_root_unique`: a series
composite of continuous, strictly increasing elements with ε(0) = 0, one of
them unbounded, has exactly one stress τ ≥ 0 for each ε ≥ 0. Dislocation,
diffusion and linear viscous creep are such elements
(`seriesεII_root_unique`); linear elements give τ = 2ε / Σ ηᵢ⁻¹. Golden
vectors check `compute_εII` of `CompositeRheology(DislocationCreep,
DiffusionCreep, LinearViscous)` and that `compute_τII` returns the unique root.

**Phase 3 — scaling. Done locally.** `dislocation_scaling`,
`diffusion_scaling`; golden vectors in `GEO_units()` check the
nondimensional `A`, `E`, `V`, `R` and strain rate.

Bug found and fixed: the default `A` of `DislocationCreep` had units
Pa^-n s^-1, ignoring `r`, while `DiffusionCreep` and the database use
Pa^-(n+r) (fugacity is a stress). With `r ≠ 0` and the default `A`, the
nondimensional strain rate was off by σ^r. The same reasoning gave two more
fixes: `NonLinearPeierlsCreep` defaulted to Pa^-2 for any `n`, and
`GrainBoundarySliding` to m^2 for any `p`. Regression tests in the
corresponding `test/test_*.jl`.

**Phase 4 — remaining laws. Done locally.** GBS, Peierls, nonlinear Peierls,
volume/boundary diffusion, linear and decay softening.

Also fixed while writing the elasticity golden vectors:
`SetConstantElasticity` silently ignored a third modulus and failed with an
unrelated `MethodError` for the pairs (G, E) and (E, Kb). It now throws an
`ArgumentError` unless exactly two (or none) are given and the pair is
supported.

## Open decisions

- Lean/Mathlib version pin and who bumps it (Mathlib breaks often; bump
  deliberately, not via Dependabot autopilot).
- Whether `lean/` lives in this repo (proposed) or a sibling repo that only
  pushes golden CSVs here.
- `rtol = 1e-12` holds on macOS/aarch64 even though GeoParams' `@pow` uses
  `fastpow` and Lean uses libm `pow`. Other CI platforms not yet observed.
