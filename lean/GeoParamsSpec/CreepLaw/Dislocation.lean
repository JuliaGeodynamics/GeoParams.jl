module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Dislocation creep

Specification of `DislocationCreep` in `src/CreepLaw/DislocationCreep.jl`:

  ε̇ = A (τ F_T)ⁿ fʳ exp(-(E + P V) / (R T)) / F_E

where `F_T`, `F_E` convert laboratory measurements to second invariants.

The theorems assume the parameters that the constructor accepts (`Params.Valid`), a temperature
`T > 0` in Kelvin and a fugacity or water content `f > 0`; the docstring of `DislocationCreep`
states both. They hold for either sign of `E + P V`, except where noted. The unit of `A` is not
modeled: the numbers are values in consistent units.

Theorems that need an active mechanism assume a positive prefactor, `0 < A`, on top of
`Params.Valid`, which admits `A = 0`.

Julia recomputes a `Float32` result in `Float64` when an intermediate leaves the `Float32` range
(`evaluate_widening`). That repeats the same formula, so it has no counterpart here.
-/

@[expose] public section

namespace GeoParamsSpec.Dislocation

open Scalar Filter Topology

structure Params (α : Type) where
  n : α
  r : α
  A : α
  E : α
  V : α
  R : α
  FT : α
  FE : α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::DislocationCreep, τ; T, P, f)` -/
def εII (p : Params α) (τ T P f : α) : α :=
  p.A * rpow (τ * p.FT) p.n * rpow f p.r * exp (-(p.E + P * p.V) / (p.R * T)) / p.FE

/-- `compute_τII(::DislocationCreep, ε; T, P, f)` -/
def τII (p : Params α) (ε T P f : α) : α :=
  rpow p.A (-p.n⁻¹) * rpow (ε * p.FE) p.n⁻¹ * rpow f (-(p.r * p.n⁻¹)) *
    exp ((p.E + P * p.V) / (p.n * p.R * T)) / p.FT

/-- `dεII_dτII(::DislocationCreep, τ; T, P, f)` -/
def dεII_dτII (p : Params α) (τ T P f : α) : α :=
  rpow (p.FT * τ) (p.n - 1) * rpow f p.r * p.A * p.FT * p.n *
    exp (-(p.E + P * p.V) / (p.R * T)) * p.FE⁻¹

/-- `dτII_dεII(::DislocationCreep, ε; T, P, f)` -/
def dτII_dεII (p : Params α) (ε T P f : α) : α :=
  p.FE * rpow p.A (-p.n⁻¹) * rpow f (-(p.r * p.n⁻¹)) * rpow (ε * p.FE) (p.n⁻¹ - 1) *
    exp ((p.E + P * p.V) / (p.R * T * p.n)) / (p.FT * p.n)

end Generic

/-- Parameters of a `DislocationCreep`. The constructor throws an `ArgumentError` unless `n` and
`R` are positive and `A` is not negative. `CorrectionFactor` returns
`(FT, FE) = (√3, 2/√3)`, `(2, 2)` or `(1, 1)`. -/
structure Params.Valid (p : Params ℝ) : Prop where
  n_pos : 0 < p.n
  A_nonneg : 0 ≤ p.A
  R_pos : 0 < p.R
  FT_pos : 0 < p.FT
  FE_pos : 0 < p.FE

variable (p : Params ℝ) (T P f : ℝ)

theorem εII_def (τ : ℝ) : εII p τ T P f =
    p.A * (τ * p.FT) ^ p.n * f ^ p.r * Real.exp (-(p.E + P * p.V) / (p.R * T)) / p.FE := rfl

theorem τII_def (ε : ℝ) : τII p ε T P f =
    p.A ^ (-p.n⁻¹) * (ε * p.FE) ^ p.n⁻¹ * f ^ (-(p.r * p.n⁻¹)) *
      Real.exp ((p.E + P * p.V) / (p.n * p.R * T)) / p.FT := rfl

theorem dεII_dτII_def (τ : ℝ) : dεII_dτII p τ T P f =
    (p.FT * τ) ^ (p.n - 1) * f ^ p.r * p.A * p.FT * p.n *
      Real.exp (-(p.E + P * p.V) / (p.R * T)) * p.FE⁻¹ := rfl

theorem dτII_dεII_def (ε : ℝ) : dτII_dεII p ε T P f =
    p.FE * p.A ^ (-p.n⁻¹) * f ^ (-(p.r * p.n⁻¹)) * (ε * p.FE) ^ (p.n⁻¹ - 1) *
      Real.exp ((p.E + P * p.V) / (p.R * T * p.n)) / (p.FT * p.n) := rfl

variable {p T P f}

/-- Parameters used by the witnesses: `n = 3.5`, `r = 1.2`, `Apparatus = Invariant`. -/
def wetExample : Params ℝ := ⟨3.5, 1.2, 1, 5e5, 1e-5, 8.3, 1, 1⟩

theorem wetExample_valid : wetExample.Valid := by
  constructor <;> norm_num [wetExample]

/-- Invariant: the strain rate is positive for a positive stress.
The prefactor is positive: the mechanism is active. -/
theorem εII_pos (hp : p.Valid) (hA : 0 < p.A) (_hT : 0 < T) (hf : 0 < f) {τ : ℝ} (hτ : 0 < τ) :
    0 < εII p τ T P f := by
  have := hp.FT_pos; have := hp.FE_pos
  rw [εII_def]; positivity

theorem εII_pos_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < T ∧ 0 < f ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- Invariant: the strain rate increases strictly with stress, starting at zero stress.
The prefactor is positive: the mechanism is active. -/
theorem εII_strictMonoOn (hp : p.Valid) (hA : 0 < p.A) (_hT : 0 < T) (hf : 0 < f) :
    StrictMonoOn (fun τ => εII p τ T P f) (Set.Ici 0) := by
  intro a ha b hb hab
  simp only [εII_def]
  have := hp.FT_pos; have := hp.FE_pos
  have hpow : (a * p.FT) ^ p.n < (b * p.FT) ^ p.n :=
    Real.rpow_lt_rpow (mul_nonneg ha hp.FT_pos.le)
      (mul_lt_mul_of_pos_right hab hp.FT_pos) hp.n_pos
  gcongr

theorem εII_strictMonoOn_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < T ∧ 0 < f :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, one_pos, by norm_num, by norm_num⟩

/-- Invariant: for an activation enthalpy `E + P V > 0`, the material weakens with temperature.
The prefactor is positive: the mechanism is active. -/
theorem εII_strictMonoOn_T (hp : p.Valid) (hA : 0 < p.A) (hQ : 0 < p.E + P * p.V) (hf : 0 < f)
    {τ : ℝ} (hτ : 0 < τ) : StrictMonoOn (fun T => εII p τ T P f) (Set.Ioi 0) := by
  intro a ha b hb hab
  have ha' : 0 < a := ha
  have hR := hp.R_pos
  simp only [εII_def]
  have := hp.FT_pos; have := hp.FE_pos
  have hexp : -(p.E + P * p.V) / (p.R * a) < -(p.E + P * p.V) / (p.R * b) := by
    rw [neg_div, neg_div, neg_lt_neg_iff]
    exact div_lt_div_of_pos_left hQ (mul_pos hR ha') (mul_lt_mul_of_pos_left hab hR)
  gcongr

theorem εII_strictMonoOn_T_witness :
    ∃ (p : Params ℝ) (P f : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < p.E + P * p.V ∧ 0 < f ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1e9, 1e8, wetExample_valid, one_pos, by norm_num [wetExample], by norm_num, 1,
    one_pos⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other": the strain rate at the stress
that `compute_τII` returns is the given one.
The prefactor is positive: the mechanism is active. -/
theorem εII_τII (hp : p.Valid) (hA : 0 < p.A) (_hT : 0 < T) (hf : 0 < f) {ε : ℝ} (hε : 0 < ε) :
    εII p (τII p ε T P f) T P f = ε := by
  have hn := hp.n_pos.ne'; have hFT := hp.FT_pos; have hFE := hp.FE_pos
  have hX : τII p ε T P f * p.FT =
      p.A ^ (-p.n⁻¹) * (ε * p.FE) ^ p.n⁻¹ * f ^ (-(p.r * p.n⁻¹)) *
        Real.exp ((p.E + P * p.V) / (p.n * p.R * T)) := by
    rw [τII_def]; field_simp
  rw [εII_def, hX, Real.mul_rpow (by positivity) (by positivity),
    Real.mul_rpow (by positivity) (by positivity), Real.mul_rpow (by positivity) (by positivity),
    ← Real.rpow_mul hA.le, ← Real.rpow_mul (by positivity), ← Real.rpow_mul hf.le,
    ← Real.exp_mul]
  have e1 : -p.n⁻¹ * p.n = -1 := by field_simp
  have e2 : p.n⁻¹ * p.n = 1 := by field_simp
  have e3 : -(p.r * p.n⁻¹) * p.n = -p.r := by field_simp
  rw [e1, e2, e3, Real.rpow_one, Real.rpow_neg_one, Real.rpow_neg hf.le]
  have hfr : f ^ p.r ≠ 0 := (Real.rpow_pos_of_pos hf _).ne'
  have hQ : (p.E + P * p.V) / (p.n * p.R * T) * p.n = (p.E + P * p.V) / (p.R * T) := by
    field_simp
  rw [hQ, neg_div, Real.exp_neg]
  field_simp

theorem εII_τII_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < T ∧ 0 < f ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other": the stress at the strain rate
that `compute_εII` returns is the given one.
The prefactor is positive: the mechanism is active. -/
theorem τII_εII (hp : p.Valid) (hA : 0 < p.A) (hT : 0 < T) (hf : 0 < f) {τ : ℝ} (hτ : 0 < τ) :
    τII p (εII p τ T P f) T P f = τ := by
  have hpos : 0 < τII p (εII p τ T P f) T P f := by
    have := hp.FT_pos; have := hp.FE_pos
    have := εII_pos hp hA hT hf (P := P) hτ
    rw [τII_def]; positivity
  exact (εII_strictMonoOn hp hA hT hf).injOn hpos.le hτ.le
    (εII_τII hp hA hT hf (εII_pos hp hA hT hf hτ))

theorem τII_εII_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < T ∧ 0 < f ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- `0 ^ (n - 1)` is the slope of `x ^ n` at zero only for `n ≥ 1`. -/
private theorem hasDerivAt_εII_aux {τ : ℝ} (h : τ * p.FT ≠ 0 ∨ 1 ≤ p.n) :
    HasDerivAt (fun τ => εII p τ T P f) (dεII_dτII p τ T P f) τ := by
  have h := (((hasDerivAt_id' τ).mul_const p.FT).rpow_const (p := p.n) h).const_mul p.A
    |>.mul_const (f ^ p.r)
    |>.mul_const (Real.exp (-(p.E + P * p.V) / (p.R * T))) |>.div_const p.FE
  simp only [εII_def, dεII_dτII_def]
  convert h using 1
  rw [mul_comm p.FT τ]; ring

/-- Invariant: `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (hp : p.Valid) (_hT : 0 < T) (_hf : 0 < f) {τ : ℝ} (hτ : 0 < τ) :
    HasDerivAt (fun τ => εII p τ T P f) (dεII_dτII p τ T P f) τ :=
  hasDerivAt_εII_aux (Or.inl (mul_pos hτ hp.FT_pos).ne')

theorem hasDerivAt_εII_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < T ∧ 0 < f ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, by norm_num, by norm_num, 1, one_pos⟩

/-- Invariant: at zero stress `dεII_dτII` is the one-sided derivative of `compute_εII` if `n ≥ 1`.
For `n < 1` that derivative is infinite. -/
theorem hasDerivWithinAt_εII_zero (_hp : p.Valid) (hn : 1 ≤ p.n) (_hT : 0 < T) (_hf : 0 < f) :
    HasDerivWithinAt (fun τ => εII p τ T P f) (dεII_dτII p 0 T P f) (Set.Ici 0) 0 :=
  (hasDerivAt_εII_aux (Or.inr hn)).hasDerivWithinAt

theorem hasDerivWithinAt_εII_zero_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 1 ≤ p.n ∧ 0 < T ∧ 0 < f :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, by norm_num [wetExample], by norm_num,
    by norm_num⟩

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate.
The prefactor is positive: the mechanism is active. -/
theorem hasDerivAt_τII (hp : p.Valid) (_hA : 0 < p.A) (_hT : 0 < T) (_hf : 0 < f) {ε : ℝ}
    (hε : 0 < ε) :
    HasDerivAt (fun ε => τII p ε T P f) (dτII_dεII p ε T P f) ε := by
  have hFE := hp.FE_pos; have hn := hp.n_pos.ne'
  have h := (((hasDerivAt_id' ε).mul_const p.FE).rpow_const (p := p.n⁻¹)
    (Or.inl (by positivity))).const_mul (p.A ^ (-p.n⁻¹)) |>.mul_const (f ^ (-(p.r * p.n⁻¹)))
    |>.mul_const (Real.exp ((p.E + P * p.V) / (p.n * p.R * T))) |>.div_const p.FT
  simp only [τII_def, dτII_dεII_def]
  convert h using 1
  rw [show p.R * T * p.n = p.n * p.R * T by ring]; ring

theorem hasDerivAt_τII_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < T ∧ 0 < f ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- "With `f = 0` and `r > 0` the strain rate is zero at any stress". -/
theorem εII_zero_fugacity (_hp : p.Valid) (hr : 0 < p.r) (_hT : 0 < T) {τ : ℝ} (_hτ : 0 ≤ τ) :
    εII p τ T P 0 = 0 := by
  rw [εII_def, Real.zero_rpow hr.ne']; ring

theorem εII_zero_fugacity_witness :
    ∃ (p : Params ℝ) (T _P : ℝ), p.Valid ∧ 0 < p.r ∧ 0 < T ∧ ∃ τ : ℝ, 0 ≤ τ :=
  ⟨wetExample, 1500, 1e9, wetExample_valid, by norm_num [wetExample], by norm_num, 1,
    zero_le_one⟩

/-- "With `f = 0` and `r > 0` [...] `compute_τII` returns `Inf`": the stress at a given strain rate
grows without bound as `f` decreases to zero.
The prefactor is positive: the mechanism is active. -/
theorem τII_tendsto_fugacity (hp : p.Valid) (hA : 0 < p.A) (hr : 0 < p.r) (_hT : 0 < T) {ε : ℝ}
    (hε : 0 < ε) :
    Tendsto (fun f => τII p ε T P f) (𝓝[>] 0) atTop := by
  have := hp.FT_pos; have := hp.FE_pos
  have hexp : -(p.r * p.n⁻¹) < 0 := neg_lt_zero.2 (mul_pos hr (inv_pos.2 hp.n_pos))
  simp only [τII_def]
  exact ((((tendsto_rpow_neg_nhdsGT_zero hexp).const_mul_atTop
    (by positivity : 0 < p.A ^ (-p.n⁻¹) * (ε * p.FE) ^ p.n⁻¹)).atTop_mul_const
    (Real.exp_pos _)).atTop_div_const hp.FT_pos)

theorem τII_tendsto_fugacity_witness :
    ∃ (p : Params ℝ) (T _P : ℝ), p.Valid ∧ 0 < p.A ∧ 0 < p.r ∧ 0 < T ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, wetExample_valid, one_pos, by norm_num [wetExample], by norm_num, 1,
    one_pos⟩

/-- "`A = 0` switches the mechanism off: the strain rate and `dεII_dτII` are zero at any finite
stress". At zero stress and for `n < 1`, `dεII_dτII` multiplies the zero by an infinite power. -/
theorem εII_zero_prefactor (_hp : p.Valid) (hA : p.A = 0) (_hT : 0 < T) (_hf : 0 < f) {τ : ℝ}
    (_hτ : 0 ≤ τ) (_hn : 0 < τ ∨ 1 ≤ p.n) :
    εII p τ T P f = 0 ∧ dεII_dτII p τ T P f = 0 := by
  rw [εII_def, dεII_dτII_def, hA]; constructor <;> ring

theorem εII_zero_prefactor_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ p.A = 0 ∧ 0 < T ∧ 0 < f ∧
      ∃ τ : ℝ, 0 ≤ τ ∧ (0 < τ ∨ 1 ≤ p.n) :=
  ⟨{ wetExample with A := 0 }, 1500, 1e9, 1e8, by constructor <;> norm_num [wetExample], rfl,
    by norm_num, by norm_num, 1, zero_le_one, Or.inl one_pos⟩

/-- "`A = 0` switches the mechanism off: [...] `compute_τII` returns `Inf` for a positive strain
rate": the stress at a given strain rate grows without bound as `A` decreases to zero. -/
theorem τII_tendsto_prefactor (hp : p.Valid) (_hT : 0 < T) (hf : 0 < f) {ε : ℝ} (hε : 0 < ε) :
    Tendsto (fun A => τII { p with A := A } ε T P f) (𝓝[>] 0) atTop := by
  have := hp.FT_pos; have := hp.FE_pos
  have hexp : -p.n⁻¹ < 0 := neg_lt_zero.2 (inv_pos.2 hp.n_pos)
  simp only [τII_def]
  exact ((((tendsto_rpow_neg_nhdsGT_zero hexp).atTop_mul_const (by positivity)).atTop_mul_const
    (by positivity)).atTop_mul_const (Real.exp_pos _)).atTop_div_const hp.FT_pos

theorem τII_tendsto_prefactor_witness :
    ∃ (p : Params ℝ) (T _P f : ℝ), p.Valid ∧ 0 < T ∧ 0 < f ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, by norm_num, by norm_num, 1, one_pos⟩

def entries : List Registry.Entry := [
  { thm := ``εII_pos, id := "dislocation-rate-positive" },
  { thm := ``εII_strictMonoOn, id := "dislocation-rate-increases-with-stress" },
  { thm := ``εII_strictMonoOn_T, id := "dislocation-rate-increases-with-temperature" },
  { thm := ``εII_τII, id := "dislocation-rate-inverts-stress" },
  { thm := ``τII_εII, id := "dislocation-stress-inverts-rate" },
  { thm := ``hasDerivAt_εII, id := "dislocation-rate-derivative" },
  { thm := ``hasDerivWithinAt_εII_zero, id := "dislocation-rate-derivative-at-zero" },
  { thm := ``hasDerivAt_τII, id := "dislocation-stress-derivative" },
  { thm := ``εII_zero_fugacity, id := "dislocation-rate-zero-without-fugacity" },
  { thm := ``τII_tendsto_fugacity, id := "dislocation-stress-unbounded-without-fugacity" },
  { thm := ``εII_zero_prefactor, id := "dislocation-rate-zero-without-prefactor" },
  { thm := ``τII_tendsto_prefactor, id := "dislocation-stress-unbounded-without-prefactor" }]

end GeoParamsSpec.Dislocation

end
