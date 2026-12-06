module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Dislocation creep

Specification of `DislocationCreep` in `src/CreepLaw/DislocationCreep.jl`:

  ε̇ = A (τ F_T)ⁿ fʳ exp(-(E + P V) / (R T)) / F_E

where `F_T`, `F_E` convert laboratory measurements to second invariants.
-/

@[expose] public section

namespace GeoParamsSpec.Dislocation

open Scalar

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

/-- Physical admissibility of the parameters. -/
structure Params.Valid (p : Params ℝ) : Prop where
  n_pos : 0 < p.n
  A_pos : 0 < p.A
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

theorem εII_pos (hp : p.Valid) (hf : 0 < f) {τ : ℝ} (hτ : 0 < τ) : 0 < εII p τ T P f := by
  have := hp.FT_pos; have := hp.A_pos; have := hp.FE_pos
  rw [εII_def]; positivity

/-- Strain rate increases strictly with stress. -/
theorem εII_strictMonoOn (hp : p.Valid) (hf : 0 < f) :
    StrictMonoOn (fun τ => εII p τ T P f) (Set.Ioi 0) := by
  intro a ha b hb hab
  simp only [εII_def]
  have := hp.FT_pos; have := hp.A_pos; have := hp.FE_pos
  have hpow : (a * p.FT) ^ p.n < (b * p.FT) ^ p.n :=
    Real.rpow_lt_rpow (by have : (0:ℝ) < a := ha; positivity)
      (mul_lt_mul_of_pos_right hab hp.FT_pos) hp.n_pos
  gcongr

/-- `compute_τII` inverts `compute_εII`. -/
theorem εII_τII (hp : p.Valid) (hf : 0 < f) {ε : ℝ} (hε : 0 < ε) :
    εII p (τII p ε T P f) T P f = ε := by
  have hn := hp.n_pos.ne'; have hA := hp.A_pos; have hFT := hp.FT_pos; have hFE := hp.FE_pos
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

/-- `compute_εII` inverts `compute_τII`. -/
theorem τII_εII (hp : p.Valid) (hf : 0 < f) {τ : ℝ} (hτ : 0 < τ) :
    τII p (εII p τ T P f) T P f = τ := by
  have hpos : 0 < τII p (εII p τ T P f) T P f := by
    have := hp.A_pos; have := hp.FT_pos; have := hp.FE_pos
    have := εII_pos hp hf (T := T) (P := P) hτ
    rw [τII_def]; positivity
  exact (εII_strictMonoOn hp hf).injOn hpos hτ (εII_τII hp hf (εII_pos hp hf hτ))

/-- `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (hp : p.Valid) {τ : ℝ} (hτ : 0 < τ) :
    HasDerivAt (fun τ => εII p τ T P f) (dεII_dτII p τ T P f) τ := by
  have hFT := hp.FT_pos
  have h := (((hasDerivAt_id' τ).mul_const p.FT).rpow_const (p := p.n)
    (Or.inl (by positivity))).const_mul p.A |>.mul_const (f ^ p.r)
    |>.mul_const (Real.exp (-(p.E + P * p.V) / (p.R * T))) |>.div_const p.FE
  simp only [εII_def, dεII_dτII_def]
  convert h using 1
  rw [mul_comm p.FT τ]; ring

/-- `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate. -/
theorem hasDerivAt_τII (hp : p.Valid) {ε : ℝ} (hε : 0 < ε) :
    HasDerivAt (fun ε => τII p ε T P f) (dτII_dεII p ε T P f) ε := by
  have hFE := hp.FE_pos; have hn := hp.n_pos.ne'
  have h := (((hasDerivAt_id' ε).mul_const p.FE).rpow_const (p := p.n⁻¹)
    (Or.inl (by positivity))).const_mul (p.A ^ (-p.n⁻¹)) |>.mul_const (f ^ (-(p.r * p.n⁻¹)))
    |>.mul_const (Real.exp ((p.E + P * p.V) / (p.n * p.R * T))) |>.div_const p.FT
  simp only [τII_def, dτII_dεII_def]
  convert h using 1
  rw [show p.R * T * p.n = p.n * p.R * T by ring]; ring

end GeoParamsSpec.Dislocation

end
