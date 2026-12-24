module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Arrhenius-type and power-law viscosity

Specification of `ArrheniusType` and `PowerlawViscous` in `src/CreepLaw/CreepLaw.jl`:

  ε̇ = τ / (2 η),  η = η₀ exp(E / (T + T_O) - E / (T_η + T_O))
  τ = η₀ ε̇₀ (ε̇ / ε̇₀)ⁿ

The theorems assume the parameters that the constructors accept (`Params.Valid`) and, for
`ArrheniusType`, a temperature with `T + T_O > 0`, as its docstring requires. Stresses and strain
rates are second invariants, which are not negative. They are values in consistent units.

Julia recomputes a `Float32` result in `Float64` when an intermediate leaves the `Float32` range
(`evaluate_widening`). That repeats the same formula, so it has no counterpart here. The shortcuts
of `pow_check` for a base or exponent of 1 and an exponent of 0 return the value of the power.
-/

@[expose] public section

namespace GeoParamsSpec.SimpleViscous

open Scalar

/-! ### `ArrheniusType` -/

namespace Arrhenius

structure Params (α : Type) where
  η0 : α
  E : α
  TO : α
  Tη : α

section Generic

variable {α : Type} [Scalar α]

/-- `_arrhenius_viscosity(::ArrheniusType, x, T)`, first result -/
def viscosity (p : Params α) (T : α) : α :=
  p.η0 * exp (p.E / (T + p.TO) - p.E / (p.Tη + p.TO))

/-- `compute_εII(::ArrheniusType, τ; T)` -/
def εII (p : Params α) (τ T : α) : α := τ / (2 * viscosity p T)

/-- `compute_τII(::ArrheniusType, ε; T)` -/
def τII (p : Params α) (ε T : α) : α := 2 * (viscosity p T * ε)

/-- `dεII_dτII(::ArrheniusType, τ; T)`, which does not depend on the stress -/
def dεII_dτII (p : Params α) (_τ T : α) : α := (2 * viscosity p T)⁻¹

/-- `dτII_dεII(::ArrheniusType, ε; T)`, which does not depend on the strain rate -/
def dτII_dεII (p : Params α) (_ε T : α) : α := 2 * viscosity p T

end Generic

/-- The parameters that the constructor accepts. -/
structure Params.Valid (p : Params ℝ) : Prop where
  η0_pos : 0 < p.η0
  ref_pos : 0 < p.Tη + p.TO

theorem viscosity_def (p : Params ℝ) (T : ℝ) :
    viscosity p T = p.η0 * Real.exp (p.E / (T + p.TO) - p.E / (p.Tη + p.TO)) := rfl

theorem εII_def (p : Params ℝ) (τ T : ℝ) : εII p τ T = τ / (2 * viscosity p T) := rfl

theorem τII_def (p : Params ℝ) (ε T : ℝ) : τII p ε T = 2 * (viscosity p T * ε) := rfl

theorem viscosity_pos {p : Params ℝ} (hp : p.Valid) (T : ℝ) : 0 < viscosity p T :=
  mul_pos hp.η0_pos (Real.exp_pos _)

variable {p : Params ℝ} {T : ℝ}

/-- Parameters used by the witnesses: `ArrheniusType(; η0 = 1e20Pa*s, E_η = 6e4K, T_O = 0K,
T_η = 1273K)`, the example of the docstring. -/
def example1 : Params ℝ := ⟨1e20, 6e4, 0, 1273⟩

theorem example1_valid : example1.Valid := by constructor <;> norm_num [example1]

/-- "`η₀` is the viscosity at the reference temperature `T_η`": there the stress is `2 η₀ ε̇`. -/
theorem τII_reference (_hp : p.Valid) (ε : ℝ) : τII p ε p.Tη = 2 * p.η0 * ε := by
  rw [τII_def, viscosity_def, sub_self, Real.exp_zero]; ring

theorem τII_reference_witness : ∃ p : Params ℝ, p.Valid := ⟨example1, example1_valid⟩

/-- "For `E_η > 0` the viscosity decreases with temperature": so does the stress at a given strain
rate, for all temperatures with `T + T_O > 0`. -/
theorem τII_strictAntiOn_T (hp : p.Valid) (hE : 0 < p.E) {ε : ℝ} (hε : 0 < ε) :
    StrictAntiOn (fun T => τII p ε T) (Set.Ioi (-p.TO)) := by
  intro a ha b _ hab
  have ha' : 0 < a + p.TO := by have : -p.TO < a := ha; linarith
  have hexp : p.E / (b + p.TO) - p.E / (p.Tη + p.TO) < p.E / (a + p.TO) - p.E / (p.Tη + p.TO) :=
    sub_lt_sub_right (div_lt_div_of_pos_left hE ha' (by linarith)) _
  have := hp.η0_pos
  simp only [τII_def, viscosity_def]
  gcongr

theorem τII_strictAntiOn_T_witness :
    ∃ p : Params ℝ, p.Valid ∧ 0 < p.E ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨example1, example1_valid, by norm_num [example1], 1, one_pos⟩

/-- Invariant: the strain rate at the stress that `compute_τII` returns is the given one. -/
theorem εII_τII (hp : p.Valid) (_hT : 0 < T + p.TO) (ε : ℝ) : εII p (τII p ε T) T = ε := by
  have := (viscosity_pos hp T).ne'
  rw [εII_def, τII_def]; field_simp

theorem εII_τII_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T + p.TO :=
  ⟨example1, 1500, example1_valid, by norm_num [example1]⟩

/-- Invariant: the stress at the strain rate that `compute_εII` returns is the given one. -/
theorem τII_εII (hp : p.Valid) (_hT : 0 < T + p.TO) (τ : ℝ) : τII p (εII p τ T) T = τ := by
  have := (viscosity_pos hp T).ne'
  rw [εII_def, τII_def]; field_simp

theorem τII_εII_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T + p.TO := εII_τII_witness

/-- Invariant: `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (_hp : p.Valid) (_hT : 0 < T + p.TO) (τ : ℝ) :
    HasDerivAt (fun τ => εII p τ T) (dεII_dτII p τ T) τ := by
  have h := (hasDerivAt_id' τ).div_const (2 * viscosity p T)
  rwa [one_div] at h

theorem hasDerivAt_εII_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T + p.TO :=
  εII_τII_witness

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate. -/
theorem hasDerivAt_τII (_hp : p.Valid) (_hT : 0 < T + p.TO) (ε : ℝ) :
    HasDerivAt (fun ε => τII p ε T) (dτII_dεII p ε T) ε := by
  have h := ((hasDerivAt_id' ε).const_mul (viscosity p T)).const_mul 2
  rwa [mul_one] at h

theorem hasDerivAt_τII_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T + p.TO :=
  εII_τII_witness

end Arrhenius

/-! ### `PowerlawViscous` -/

namespace Powerlaw

structure Params (α : Type) where
  η0 : α
  n : α
  ε0 : α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::PowerlawViscous, τ)` -/
def εII (p : Params α) (τ : α) : α := rpow (τ / (p.η0 * p.ε0)) (1 / p.n) * p.ε0

/-- `compute_τII(::PowerlawViscous, ε)` -/
def τII (p : Params α) (ε : α) : α := p.ε0 * p.η0 * rpow (ε / p.ε0) p.n

/-- `dεII_dτII(::PowerlawViscous, τ)` -/
def dεII_dτII (p : Params α) (τ : α) : α :=
  rpow (τ / (p.η0 * p.ε0)) ((1 - p.n) / p.n) / (p.n * p.η0)

/-- `dτII_dεII(::PowerlawViscous, ε)` -/
def dτII_dεII (p : Params α) (ε : α) : α := p.n * p.η0 * rpow (ε / p.ε0) (p.n - 1)

end Generic

/-- The parameters that the constructor accepts. -/
structure Params.Valid (p : Params ℝ) : Prop where
  η0_pos : 0 < p.η0
  n_pos : 0 < p.n
  ε0_pos : 0 < p.ε0

theorem εII_def (p : Params ℝ) (τ : ℝ) :
    εII p τ = (τ / (p.η0 * p.ε0)) ^ (1 / p.n) * p.ε0 := rfl

theorem τII_def (p : Params ℝ) (ε : ℝ) : τII p ε = p.ε0 * p.η0 * (ε / p.ε0) ^ p.n := rfl

theorem dεII_dτII_def (p : Params ℝ) (τ : ℝ) :
    dεII_dτII p τ = (τ / (p.η0 * p.ε0)) ^ ((1 - p.n) / p.n) / (p.n * p.η0) := rfl

theorem dτII_dεII_def (p : Params ℝ) (ε : ℝ) :
    dτII_dεII p ε = p.n * p.η0 * (ε / p.ε0) ^ (p.n - 1) := rfl

variable {p : Params ℝ}

/-- Parameters used by the witnesses: the defaults of GeoParams. -/
def default1 : Params ℝ := ⟨1e18, 2, 1e-15⟩

theorem default1_valid : default1.Valid := by constructor <;> norm_num [default1]

/-- Shear-thinning parameters used by the witnesses. -/
def thinning : Params ℝ := ⟨1e18, 0.3, 1e-15⟩

theorem thinning_valid : thinning.Valid := by constructor <;> norm_num [thinning]

/-- "`compute_εII` and `compute_τII` are inverses of each other for a stress or strain rate that is
not negative": the strain rate at the stress that `compute_τII` returns is the given one. -/
theorem εII_τII (hp : p.Valid) {ε : ℝ} (hε : 0 ≤ ε) : εII p (τII p ε) = ε := by
  have h1 := hp.η0_pos; have h2 := hp.ε0_pos; have hn := hp.n_pos.ne'
  have hr : p.ε0 * p.η0 * (ε / p.ε0) ^ p.n / (p.η0 * p.ε0) = (ε / p.ε0) ^ p.n := by field_simp
  rw [εII_def, τII_def, hr, ← Real.rpow_mul (by positivity), mul_one_div_cancel hn, Real.rpow_one]
  field_simp

theorem εII_τII_witness : ∃ p : Params ℝ, p.Valid ∧ ∃ ε : ℝ, 0 ≤ ε :=
  ⟨default1, default1_valid, 1, zero_le_one⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other for a stress or strain rate that is
not negative": the stress at the strain rate that `compute_εII` returns is the given one. -/
theorem τII_εII (hp : p.Valid) {τ : ℝ} (hτ : 0 ≤ τ) : τII p (εII p τ) = τ := by
  have h1 := hp.η0_pos; have h2 := hp.ε0_pos; have hn := hp.n_pos.ne'
  rw [εII_def, τII_def, mul_div_assoc, div_self h2.ne', mul_one, ← Real.rpow_mul (by positivity),
    one_div_mul_cancel hn, Real.rpow_one]
  field_simp

theorem τII_εII_witness : ∃ p : Params ℝ, p.Valid ∧ ∃ τ : ℝ, 0 ≤ τ := εII_τII_witness

/-- Invariant: the stress increases strictly with strain rate, starting at zero strain rate. -/
theorem τII_strictMonoOn (hp : p.Valid) : StrictMonoOn (τII p) (Set.Ici 0) := by
  intro a ha b _ hab
  have h1 := hp.η0_pos; have h2 := hp.ε0_pos
  have hpow : (a / p.ε0) ^ p.n < (b / p.ε0) ^ p.n :=
    Real.rpow_lt_rpow (div_nonneg ha h2.le) (div_lt_div_of_pos_right hab h2) hp.n_pos
  simp only [τII_def]
  gcongr

theorem τII_strictMonoOn_witness : ∃ p : Params ℝ, p.Valid := ⟨default1, default1_valid⟩

/-- "The effective viscosity `τ / (2 ε̇)` at `ε̇₀` is `η₀ / 2`". -/
theorem viscosity_reference (hp : p.Valid) : τII p p.ε0 / (2 * p.ε0) = p.η0 / 2 := by
  have h2 := hp.ε0_pos
  rw [τII_def, div_self h2.ne', Real.one_rpow]; field_simp

theorem viscosity_reference_witness : ∃ p : Params ℝ, p.Valid := ⟨default1, default1_valid⟩

/-- "The law is shear thinning for `n < 1`": the effective viscosity `τ / (2 ε̇)` decreases strictly
with strain rate. -/
theorem viscosity_strictAntiOn (hp : p.Valid) (hn : p.n < 1) :
    StrictAntiOn (fun ε => τII p ε / (2 * ε)) (Set.Ioi 0) := by
  have h1 := hp.η0_pos; have h2 := hp.ε0_pos
  have key : ∀ ε : ℝ, 0 < ε → τII p ε / (2 * ε) = p.η0 / 2 * (ε / p.ε0) ^ (p.n - 1) := by
    intro ε hε
    rw [τII_def, Real.rpow_sub_one (by positivity)]; field_simp
  intro a ha b hb hab
  have ha' : 0 < a := ha
  have hpow : (b / p.ε0) ^ (p.n - 1) < (a / p.ε0) ^ (p.n - 1) :=
    Real.rpow_lt_rpow_of_neg (by positivity) (div_lt_div_of_pos_right hab h2) (by linarith)
  simp only [key a ha, key b hb]
  gcongr

theorem viscosity_strictAntiOn_witness : ∃ p : Params ℝ, p.Valid ∧ p.n < 1 :=
  ⟨thinning, thinning_valid, by norm_num [thinning]⟩

/-- "The exponent `n` is that of the strain rate [...] the inverse of" the exponent of the stress:
a stress `a` times as large gives `a ^ (1 / n)` times the strain rate. -/
theorem εII_stress_exponent (hp : p.Valid) {a τ : ℝ} (ha : 0 ≤ a) (hτ : 0 ≤ τ) :
    εII p (a * τ) = a ^ (1 / p.n) * εII p τ := by
  have h1 := hp.η0_pos; have h2 := hp.ε0_pos
  rw [εII_def, εII_def, mul_div_assoc, Real.mul_rpow ha (by positivity), mul_assoc]

theorem εII_stress_exponent_witness :
    ∃ p : Params ℝ, p.Valid ∧ ∃ a τ : ℝ, 0 ≤ a ∧ 0 ≤ τ :=
  ⟨default1, default1_valid, 2, 1, zero_le_two, zero_le_one⟩

private theorem hasDerivAt_εII_aux (hp : p.Valid) {τ : ℝ}
    (h : τ / (p.η0 * p.ε0) ≠ 0 ∨ 1 ≤ 1 / p.n) :
    HasDerivAt (εII p) (dεII_dτII p τ) τ := by
  have h1 := hp.η0_pos; have h2 := hp.ε0_pos; have hn := hp.n_pos
  have h := (((hasDerivAt_id' τ).div_const (p.η0 * p.ε0)).rpow_const h).mul_const p.ε0
  refine h.congr_deriv ?_
  rw [dεII_dτII_def, show (1 - p.n) / p.n = 1 / p.n - 1 by field_simp]
  field_simp

private theorem hasDerivAt_τII_aux (hp : p.Valid) {ε : ℝ} (h : ε / p.ε0 ≠ 0 ∨ 1 ≤ p.n) :
    HasDerivAt (τII p) (dτII_dεII p ε) ε := by
  have h2 := hp.ε0_pos
  have h := (((hasDerivAt_id' ε).div_const p.ε0).rpow_const h).const_mul (p.ε0 * p.η0)
  refine h.congr_deriv ?_
  rw [dτII_dεII_def]
  field_simp

/-- Invariant: `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (hp : p.Valid) {τ : ℝ} (hτ : 0 < τ) :
    HasDerivAt (εII p) (dεII_dτII p τ) τ :=
  hasDerivAt_εII_aux hp (Or.inl (div_pos hτ (mul_pos hp.η0_pos hp.ε0_pos)).ne')

theorem hasDerivAt_εII_witness : ∃ p : Params ℝ, p.Valid ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨default1, default1_valid, 1, one_pos⟩

/-- Invariant: at zero stress `dεII_dτII` is the one-sided derivative of `compute_εII` if `n ≤ 1`.
For `n > 1` that derivative is infinite. -/
theorem hasDerivWithinAt_εII_zero (hp : p.Valid) (hn : p.n ≤ 1) :
    HasDerivWithinAt (εII p) (dεII_dτII p 0) (Set.Ici 0) 0 :=
  (hasDerivAt_εII_aux hp (Or.inr ((one_le_div hp.n_pos).2 hn))).hasDerivWithinAt

theorem hasDerivWithinAt_εII_zero_witness : ∃ p : Params ℝ, p.Valid ∧ p.n ≤ 1 :=
  ⟨thinning, thinning_valid, by norm_num [thinning]⟩

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate. -/
theorem hasDerivAt_τII (hp : p.Valid) {ε : ℝ} (hε : 0 < ε) :
    HasDerivAt (τII p) (dτII_dεII p ε) ε :=
  hasDerivAt_τII_aux hp (Or.inl (div_pos hε hp.ε0_pos).ne')

theorem hasDerivAt_τII_witness : ∃ p : Params ℝ, p.Valid ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨default1, default1_valid, 1, one_pos⟩

/-- Invariant: at zero strain rate `dτII_dεII` is the one-sided derivative of `compute_τII` if
`n ≥ 1`. For `n < 1` that derivative is infinite. -/
theorem hasDerivWithinAt_τII_zero (hp : p.Valid) (hn : 1 ≤ p.n) :
    HasDerivWithinAt (τII p) (dτII_dεII p 0) (Set.Ici 0) 0 :=
  (hasDerivAt_τII_aux hp (Or.inr hn)).hasDerivWithinAt

theorem hasDerivWithinAt_τII_zero_witness : ∃ p : Params ℝ, p.Valid ∧ 1 ≤ p.n :=
  ⟨default1, default1_valid, by norm_num [default1]⟩

end Powerlaw

def entries : List Registry.Entry := [
  { thm := ``Arrhenius.τII_reference, id := "simpleviscous-arrhenius-reference-viscosity" },
  { thm := ``Arrhenius.τII_strictAntiOn_T,
    id := "simpleviscous-arrhenius-weakens-with-temperature" },
  { thm := ``Arrhenius.εII_τII, id := "simpleviscous-arrhenius-rate-inverts-stress" },
  { thm := ``Arrhenius.τII_εII, id := "simpleviscous-arrhenius-stress-inverts-rate" },
  { thm := ``Arrhenius.hasDerivAt_εII, id := "simpleviscous-arrhenius-rate-derivative" },
  { thm := ``Arrhenius.hasDerivAt_τII, id := "simpleviscous-arrhenius-stress-derivative" },
  { thm := ``Powerlaw.εII_τII, id := "simpleviscous-powerlaw-rate-inverts-stress" },
  { thm := ``Powerlaw.τII_εII, id := "simpleviscous-powerlaw-stress-inverts-rate" },
  { thm := ``Powerlaw.τII_strictMonoOn, id := "simpleviscous-powerlaw-stress-increases-with-rate" },
  { thm := ``Powerlaw.viscosity_reference, id := "simpleviscous-powerlaw-reference-viscosity" },
  { thm := ``Powerlaw.viscosity_strictAntiOn, id := "simpleviscous-powerlaw-shear-thinning" },
  { thm := ``Powerlaw.εII_stress_exponent, id := "simpleviscous-powerlaw-stress-exponent" },
  { thm := ``Powerlaw.hasDerivAt_εII, id := "simpleviscous-powerlaw-rate-derivative" },
  { thm := ``Powerlaw.hasDerivWithinAt_εII_zero,
    id := "simpleviscous-powerlaw-rate-derivative-at-zero" },
  { thm := ``Powerlaw.hasDerivAt_τII, id := "simpleviscous-powerlaw-stress-derivative" },
  { thm := ``Powerlaw.hasDerivWithinAt_τII_zero,
    id := "simpleviscous-powerlaw-stress-derivative-at-zero" }]

end GeoParamsSpec.SimpleViscous

end
