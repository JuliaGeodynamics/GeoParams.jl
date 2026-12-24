module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add

/-!
# Softening laws

Specification of `LinearSoftening` and `DecaySoftening` in
`src/Softening/Softening.jl`, called as `(s)(x, max_value)` for softening
variable `x`. `max_value` is the call argument; the stored one is not used.

The constructors throw an `ArgumentError` unless the four values of `LinearSoftening` are finite and
`lo ≤ hi`, and unless `εref` is finite and positive and `n` is finite. -/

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

/-- For `lo < hi` the law is the ramp evaluated at `x` clamped to `[lo, hi]`. -/
private theorem linear_eq_clamp (hlh : lo < hi) (x : ℝ) : linear minv lo hi x maxv =
    (hi - max lo (min hi x)) * ((maxv - minv) / (hi - lo)) + minv := by
  have key : (hi - lo) * ((maxv - minv) / (hi - lo)) = maxv - minv :=
    mul_div_cancel₀ _ (by linarith)
  rw [linear_def]
  split_ifs with h1 h2
  · rw [min_eq_left h1, max_eq_right hlh.le]; ring
  · rw [min_eq_right (h2.trans hlh.le), max_eq_left h2, key]; ring
  · rw [min_eq_right (not_le.1 h1).le, max_eq_right (not_le.1 h2).le]

/-- The softened value lies between the two end values, whichever is larger, for every accepted law,
the step `lo = hi` included; from the docstring of `LinearSoftening`: "ramps a parameter linearly
from `max_value` to `min_value` [...], holding the end values constant outside `[lo, hi]`". -/
theorem linear_mem (hlh : lo ≤ hi) (x : ℝ) : linear minv lo hi x maxv ∈ Set.uIcc minv maxv := by
  rcases hlh.eq_or_lt with rfl | hlh
  · rw [linear_def]; split_ifs with h1 h2
    exacts [Set.left_mem_uIcc, Set.right_mem_uIcc, absurd (not_le.1 h1).le h2]
  have hd : 0 < hi - lo := by linarith
  have ht0 : 0 ≤ (hi - max lo (min hi x)) / (hi - lo) :=
    div_nonneg (by linarith [max_le hlh.le (min_le_left hi x)]) hd.le
  have ht1 : (hi - max lo (min hi x)) / (hi - lo) ≤ 1 :=
    (div_le_one hd).2 (by linarith [le_max_left lo (min hi x)])
  rw [linear_eq_clamp hlh, show (hi - max lo (min hi x)) * ((maxv - minv) / (hi - lo)) + minv =
    minv + (hi - max lo (min hi x)) / (hi - lo) * (maxv - minv) by ring]
  generalize (hi - max lo (min hi x)) / (hi - lo) = t at ht0 ht1
  rcases le_total minv maxv with h | h
  · rw [Set.uIcc_of_le h]; constructor <;> nlinarith
  · rw [Set.uIcc_of_ge h]; constructor <;> nlinarith

/-- The ramp meets both constant ends: the law is continuous for `lo < hi`, from the docstring of
`LinearSoftening`: "ramps a parameter linearly from `max_value` to `min_value`". For `lo = hi`,
which the constructor accepts, the docstring says that it steps. -/
theorem linear_continuous (hlh : lo < hi) : Continuous fun x => linear minv lo hi x maxv := by
  simp only [linear_eq_clamp hlh]
  fun_prop

/-- Between `lo` and `hi` the slope is the constant `(min_value - max_value) / (hi - lo)`, from the
docstring of `LinearSoftening`: "ramps a parameter linearly from `max_value` to `min_value` as the
softening variable increases from `lo` to `hi`". -/
theorem linear_hasDerivAt {x : ℝ} (hlo : lo < x) (hhi : x < hi) :
    HasDerivAt (fun x => linear minv lo hi x maxv) ((minv - maxv) / (hi - lo)) x := by
  have h := (((hasDerivAt_id' x).const_sub hi).mul_const ((maxv - minv) / (hi - lo))).add_const minv
  refine (h.congr_deriv (by ring)).congr_of_eventuallyEq ?_
  filter_upwards [Ioo_mem_nhds hlo hhi] with y hy
  rw [linear_def, ite_eq_right (not_le.2 hy.2), ite_eq_right (not_le.2 hy.1)]

/-- With `lo = hi` the law is a step: the parameter below, `min_value` from there on, from the
docstring of `LinearSoftening`: "With `lo == hi` it steps from `max_value` to `min_value` there". -/
theorem linear_step (hlh : lo = hi) (x : ℝ) :
    (x < lo → linear minv lo hi x maxv = maxv) ∧ (lo ≤ x → linear minv lo hi x maxv = minv) := by
  subst hlh
  refine ⟨fun h => ?_, fun h => ?_⟩
  · rw [linear_def, ite_eq_right (not_le.2 h), ite_eq_left h.le]
  · rw [linear_def, ite_eq_left h]

/-- With `min_value` at most the parameter, the value never increases with the softening variable,
from the docstring of `AbstractSoftening`: "laws that reduce a material parameter [...] as a
function of accumulated strain". The step `lo = hi` is included; `linear_monotone` covers the other
order. -/
theorem linear_antitone (hm : minv ≤ maxv) (hlh : lo ≤ hi) :
    Antitone fun x => linear minv lo hi x maxv := by
  intro a b hab
  rcases hlh.eq_or_lt with rfl | hlh
  · simp only [linear_def]; split_ifs <;> linarith
  have hs : 0 ≤ (maxv - minv) / (hi - lo) := div_nonneg (by linarith) (by linarith)
  simp only [linear_eq_clamp hlh]
  gcongr

/-- With `min_value` at least the parameter, a combination the constructor accepts, the value never
decreases with the softening variable: the law hardens. -/
theorem linear_monotone (hm : maxv ≤ minv) (hlh : lo ≤ hi) :
    Monotone fun x => linear minv lo hi x maxv := by
  intro a b hab
  rcases hlh.eq_or_lt with rfl | hlh
  · simp only [linear_def]; split_ifs <;> linarith
  have hs : (maxv - minv) / (hi - lo) ≤ 0 :=
    div_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)
  simp only [linear_eq_clamp hlh]
  have hc : max lo (min hi a) ≤ max lo (min hi b) := by gcongr
  nlinarith

variable {εref n : ℝ}

theorem decay_def (x : ℝ) : decay εref n x maxv = maxv * ((x / εref + 1) ^ n)⁻¹ := rfl

/-- The parameter is not softened at `x = 0`, from the docstring of `DecaySoftening`:
"``max_value / (x/εref + 1)^n``". -/
theorem decay_zero (_hε : 0 < εref) : decay εref n 0 maxv = maxv := by simp [decay_def]

/-- With `n ≥ 0` decay softening never increases a parameter `≥ 0` with the softening variable, from
the docstring of `DecaySoftening`: "`n` the decay exponent, which is `n ≥ 0` for a value that
decays". Accumulated strain is not negative. -/
theorem decay_antitoneOn (hε : 0 < εref) (hn : 0 ≤ n) (hmax : 0 ≤ maxv) :
    AntitoneOn (fun x => decay εref n x maxv) (Set.Ici 0) := by
  intro a ha b hb hab
  have ha' : (0 : ℝ) ≤ a := ha
  simp only [decay_def]
  have : 0 < (a / εref + 1) ^ n := Real.rpow_pos_of_pos (by positivity) _
  gcongr

/-! ## Registered properties -/

theorem linear_mem_witness : ∃ (_minv _maxv lo hi : ℝ), lo ≤ hi := ⟨0, 1, 0, 1, zero_le_one⟩
theorem linear_continuous_witness : ∃ (_minv _maxv lo hi : ℝ), lo < hi := ⟨0, 1, 0, 1, one_pos⟩
theorem linear_hasDerivAt_witness : ∃ (_minv _maxv lo hi x : ℝ), lo < x ∧ x < hi :=
  ⟨0, 1, 0, 2, 1, by norm_num⟩
theorem linear_step_witness : ∃ (_minv _maxv lo hi : ℝ), lo = hi := ⟨0, 1, 0, 0, rfl⟩
theorem linear_antitone_witness : ∃ (minv maxv lo hi : ℝ), minv ≤ maxv ∧ lo ≤ hi :=
  ⟨0, 1, 0, 1, zero_le_one, zero_le_one⟩
theorem linear_monotone_witness : ∃ (minv maxv lo hi : ℝ), maxv ≤ minv ∧ lo ≤ hi :=
  ⟨1, 0, 0, 1, zero_le_one, zero_le_one⟩
theorem decay_zero_witness : ∃ (_maxv εref _n : ℝ), 0 < εref := ⟨1, 1, 1, one_pos⟩
theorem decay_antitoneOn_witness : ∃ (maxv εref n : ℝ), 0 < εref ∧ 0 ≤ n ∧ 0 ≤ maxv :=
  ⟨1, 1, 1, one_pos, zero_le_one, zero_le_one⟩

def entries : List Registry.Entry := [
  { thm := ``linear_mem, id := "softening-linear-range" },
  { thm := ``linear_continuous, id := "softening-linear-continuous" },
  { thm := ``linear_hasDerivAt, id := "softening-linear-slope" },
  { thm := ``linear_step, id := "softening-linear-step" },
  { thm := ``linear_antitone, id := "softening-linear-decreasing" },
  { thm := ``linear_monotone, id := "softening-linear-hardening" },
  { thm := ``decay_zero, id := "softening-decay-initial-value" },
  { thm := ``decay_antitoneOn, id := "softening-decay-decreasing" }]

end GeoParamsSpec.Softening
