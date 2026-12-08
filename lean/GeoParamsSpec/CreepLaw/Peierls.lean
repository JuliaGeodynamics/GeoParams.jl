module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Peierls creep

Specification of `PeierlsCreep` in `src/CreepLaw/PeierlsCreep.jl`:

  ε̇ = A exp(-(E / (R T)) (1 - (F_T τ / τ_P)^o)^q) / F_E,

defined for `0 ≤ F_T τ ≤ τ_P`, and of `NonLinearPeierlsCreep` in
`src/CreepLaw/NonLinearPeierlsCreep.jl`:

  ε̇ = A (τ F_T)ⁿ exp(-(E / (R T)) max(1 - (τ F_T / τ_P)^o, 0)^q) / F_E.
-/

@[expose] public section

namespace GeoParamsSpec.Peierls

open Scalar

structure Params (α : Type) where
  n : α
  q : α
  o : α
  TauP : α
  A : α
  E : α
  R : α
  FT : α
  FE : α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::PeierlsCreep, τ; T)` -/
def εII (p : Params α) (τ T : α) : α :=
  p.A * exp (-(p.E / (p.R * T)) * rpow (1 - rpow (p.FT * τ / p.TauP) p.o) p.q) / p.FE

/-- `compute_τII(::PeierlsCreep, ε; T)` -/
def τII (p : Params α) (ε T : α) : α :=
  p.TauP * rpow (1 - rpow (-(p.R * T * log (p.FE * ε / p.A)) / p.E) p.q⁻¹) p.o⁻¹ / p.FT

/-- `compute_εII(::NonLinearPeierlsCreep, τ; T)` -/
def nonlinearεII (p : Params α) (τ T : α) : α :=
  let b := 1 - rpow (τ * p.FT / p.TauP) p.o
  p.A * rpow (τ * p.FT) p.n * exp (-(p.E / (p.R * T)) * rpow (if lt b 0 then 0 else b) p.q) /
    p.FE

end Generic

structure Params.Valid (p : Params ℝ) : Prop where
  n_pos : 0 < p.n
  q_pos : 0 < p.q
  o_pos : 0 < p.o
  TauP_pos : 0 < p.TauP
  A_pos : 0 < p.A
  E_pos : 0 < p.E
  R_pos : 0 < p.R
  FT_pos : 0 < p.FT
  FE_pos : 0 < p.FE

variable {p : Params ℝ} {T : ℝ}

theorem εII_def (τ T : ℝ) : εII p τ T =
    p.A * Real.exp (-(p.E / (p.R * T)) * (1 - (p.FT * τ / p.TauP) ^ p.o) ^ p.q) / p.FE := rfl

theorem τII_def (ε T : ℝ) : τII p ε T =
    p.TauP * (1 - (-(p.R * T * Real.log (p.FE * ε / p.A)) / p.E) ^ p.q⁻¹) ^ p.o⁻¹ / p.FT := rfl

theorem nonlinearεII_def (τ T : ℝ) : nonlinearεII p τ T =
    p.A * (τ * p.FT) ^ p.n *
      Real.exp (-(p.E / (p.R * T)) * max (1 - (τ * p.FT / p.TauP) ^ p.o) 0 ^ p.q) / p.FE := by
  simp only [nonlinearεII, Scalar.lt_real, Scalar.rpow_real, Scalar.exp_real]
  congr 4
  split_ifs with h <;> simp at h
  · rw [max_eq_right (by linarith)]
  · rw [max_eq_left (by linarith)]

/-- Stresses for which the Peierls barrier is defined. -/
noncomputable def domain (p : Params ℝ) : Set ℝ := Set.Icc 0 (p.TauP / p.FT)

private theorem scaled_mem (hp : p.Valid) {τ : ℝ} (hτ : τ ∈ domain p) :
    0 ≤ p.FT * τ / p.TauP ∧ p.FT * τ / p.TauP ≤ 1 := by
  have := hp.FT_pos; have := hp.TauP_pos
  obtain ⟨h0, h1⟩ := hτ
  refine ⟨by positivity, (div_le_one hp.TauP_pos).2 ?_⟩
  rwa [le_div_iff₀ hp.FT_pos, mul_comm] at h1

/-- `compute_τII` inverts `compute_εII` on the domain of the barrier. -/
theorem τII_εII (hp : p.Valid) (hT : 0 < T) {τ : ℝ} (hτ : τ ∈ domain p) :
    τII p (εII p τ T) T = τ := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  obtain ⟨hx0, hx1⟩ := scaled_mem hp hτ
  set x := p.FT * τ / p.TauP
  have hy : 0 ≤ 1 - x ^ p.o := sub_nonneg.2 (Real.rpow_le_one hx0 hx1 hp.o_pos.le)
  rw [τII_def, εII_def]
  have hlog : Real.log (p.FE * (p.A * Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) /
      p.FE) / p.A) = -(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q := by
    rw [show p.FE * (p.A * Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) / p.FE) / p.A =
      Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) by field_simp, Real.log_exp]
  rw [hlog, show -(p.R * T * (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q)) / p.E =
      (1 - x ^ p.o) ^ p.q by field_simp,
    Real.rpow_rpow_inv hy hp.q_pos.ne', sub_sub_cancel, Real.rpow_rpow_inv hx0 hp.o_pos.ne']
  simp only [x]; field_simp

/-- Strain rate increases strictly with stress on the domain of the barrier. -/
theorem εII_strictMonoOn (hp : p.Valid) (hT : 0 < T) :
    StrictMonoOn (fun τ => εII p τ T) (domain p) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  obtain ⟨ha0, _⟩ := scaled_mem hp ha
  obtain ⟨_, hb1⟩ := scaled_mem hp hb
  simp only [εII_def]
  have hx : p.FT * a / p.TauP < p.FT * b / p.TauP := by gcongr
  have ho : (p.FT * a / p.TauP) ^ p.o < (p.FT * b / p.TauP) ^ p.o :=
    Real.rpow_lt_rpow ha0 hx hp.o_pos
  have hb' : 0 ≤ 1 - (p.FT * b / p.TauP) ^ p.o :=
    sub_nonneg.2 (Real.rpow_le_one (by linarith) hb1 hp.o_pos.le)
  have hq : (1 - (p.FT * b / p.TauP) ^ p.o) ^ p.q < (1 - (p.FT * a / p.TauP) ^ p.o) ^ p.q :=
    Real.rpow_lt_rpow hb' (by linarith) hp.q_pos
  have hc : 0 < p.E / (p.R * T) := by positivity
  gcongr p.A * Real.exp ?_ / p.FE
  nlinarith

/-- Nonlinear Peierls strain rate increases strictly with stress for all `τ > 0`. -/
theorem nonlinearεII_strictMonoOn (hp : p.Valid) (hT : 0 < T) :
    StrictMonoOn (fun τ => nonlinearεII p τ T) (Set.Ioi 0) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  have ha0 : (0 : ℝ) < a := ha
  simp only [nonlinearεII_def]
  have hn : (a * p.FT) ^ p.n < (b * p.FT) ^ p.n :=
    Real.rpow_lt_rpow (by positivity) (by gcongr) hp.n_pos
  have ho : (a * p.FT / p.TauP) ^ p.o ≤ (b * p.FT / p.TauP) ^ p.o :=
    Real.rpow_le_rpow (by positivity) (by gcongr) hp.o_pos.le
  have hq : max (1 - (b * p.FT / p.TauP) ^ p.o) 0 ^ p.q ≤
      max (1 - (a * p.FT / p.TauP) ^ p.o) 0 ^ p.q :=
    Real.rpow_le_rpow (le_max_right _ _) (max_le_max (by linarith) le_rfl) hp.q_pos.le
  have hc : 0 < p.E / (p.R * T) := by positivity
  have he : Real.exp (-(p.E / (p.R * T)) * max (1 - (a * p.FT / p.TauP) ^ p.o) 0 ^ p.q) ≤
      Real.exp (-(p.E / (p.R * T)) * max (1 - (b * p.FT / p.TauP) ^ p.o) 0 ^ p.q) :=
    Real.exp_le_exp.2 (by nlinarith)
  have hb0 : (0 : ℝ) < b := hb
  have : 0 < (a * p.FT) ^ p.n := by positivity
  have : 0 < (b * p.FT) ^ p.n := by positivity
  calc p.A * (a * p.FT) ^ p.n * Real.exp _ / p.FE
      < p.A * (b * p.FT) ^ p.n * Real.exp
          (-(p.E / (p.R * T)) * max (1 - (a * p.FT / p.TauP) ^ p.o) 0 ^ p.q) / p.FE := by
        gcongr
    _ ≤ _ := by gcongr

end GeoParamsSpec.Peierls
