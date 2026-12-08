module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Softening laws

Specification of `LinearSoftening` and `DecaySoftening` in
`src/Softening/Softening.jl`, called as `(s)(x, max_value)` for softening
variable `x`.
-/

@[expose] public section

namespace GeoParamsSpec.Softening

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- `LinearSoftening(min_value, max_value, lo, hi)(x, maxv)` -/
def linear (minv lo hi x maxv : α) : α :=
  if le hi x then minv
  else if le x lo then maxv
  else (hi - x) * ((maxv - minv) / (hi - lo)) + minv

/-- `DecaySoftening(εref, n)(x, maxv)` -/
def decay (εref n x maxv : α) : α := maxv * (rpow (x / εref + 1) n)⁻¹

end Generic

variable {minv maxv lo hi : ℝ}

theorem linear_def (x : ℝ) : linear minv lo hi x maxv =
    if hi ≤ x then minv else if x ≤ lo then maxv
    else (hi - x) * ((maxv - minv) / (hi - lo)) + minv := by
  simp [linear]

/-- Inside `[lo, hi]` the ramp is linear; outside it is clamped to its end values. -/
theorem linear_clamp (hm : minv ≤ maxv) (hlh : lo < hi) (x : ℝ) :
    linear minv lo hi x maxv =
      max minv (min maxv ((hi - x) * ((maxv - minv) / (hi - lo)) + minv)) := by
  have hs : 0 ≤ (maxv - minv) / (hi - lo) := div_nonneg (by linarith) (by linarith)
  have key : (hi - lo) * ((maxv - minv) / (hi - lo)) = maxv - minv :=
    mul_div_cancel₀ _ (by linarith)
  rw [linear_def]
  split_ifs with h1 h2
  · have : (hi - x) * ((maxv - minv) / (hi - lo)) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (by linarith) hs
    rw [max_eq_left (min_le_of_right_le (by linarith))]
  · have : (hi - lo) * ((maxv - minv) / (hi - lo)) ≤ (hi - x) * ((maxv - minv) / (hi - lo)) :=
      mul_le_mul_of_nonneg_right (by linarith) hs
    rw [min_eq_left (by linarith), max_eq_right hm]
  · have h0 : 0 ≤ (hi - x) * ((maxv - minv) / (hi - lo)) := mul_nonneg (by linarith) hs
    have h1' : (hi - x) * ((maxv - minv) / (hi - lo)) ≤ (hi - lo) * ((maxv - minv) / (hi - lo)) :=
      mul_le_mul_of_nonneg_right (by linarith) hs
    rw [min_eq_right (by linarith), max_eq_right (by linarith)]

/-- The softened value lies between `min_value` and `max_value`. -/
theorem linear_mem (hm : minv ≤ maxv) (hlh : lo < hi) (x : ℝ) :
    linear minv lo hi x maxv ∈ Set.Icc minv maxv := by
  rw [linear_clamp hm hlh]
  exact ⟨le_max_left _ _, max_le hm (min_le_left _ _)⟩

/-- The linear ramp meets both constant ends: the law is continuous. -/
theorem linear_continuous (hm : minv ≤ maxv) (hlh : lo < hi) :
    Continuous fun x => linear minv lo hi x maxv := by
  simp only [linear_clamp hm hlh]
  fun_prop

/-- Softening never increases the value as `x` grows. -/
theorem linear_antitone (hm : minv ≤ maxv) (hlh : lo < hi) :
    Antitone fun x => linear minv lo hi x maxv := by
  have hs : 0 ≤ (maxv - minv) / (hi - lo) := div_nonneg (by linarith) (by linarith)
  intro a b hab
  simp only [linear_clamp hm hlh]
  have := mul_le_mul_of_nonneg_right (sub_le_sub_left hab hi) hs
  gcongr

variable {εref n : ℝ}

theorem decay_def (x : ℝ) : decay εref n x maxv = maxv * ((x / εref + 1) ^ n)⁻¹ := rfl

theorem decay_zero : decay εref n 0 maxv = maxv := by simp [decay_def]

/-- Decay softening never increases the value for `x ≥ 0`. -/
theorem decay_antitoneOn (hε : 0 < εref) (hn : 0 ≤ n) (hmax : 0 ≤ maxv) :
    AntitoneOn (fun x => decay εref n x maxv) (Set.Ici 0) := by
  intro a ha b hb hab
  have ha' : (0 : ℝ) ≤ a := ha
  simp only [decay_def]
  have : 0 < (a / εref + 1) ^ n := Real.rpow_pos_of_pos (by positivity) _
  gcongr

end GeoParamsSpec.Softening
