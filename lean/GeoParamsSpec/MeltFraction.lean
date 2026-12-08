module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.Analysis.Calculus.Deriv.Inv

/-!
# Melt fraction

Specification of the melting parameterizations in
`src/MeltFraction/MeltingParameterization.jl` with `apply_bounds = true`:
`MeltingParam_Caricchi`, `MeltingParam_Smooth3rdOrder`,
`MeltingParam_Quadratic`, `MeltingParam_4thOrder`, `MeltingParam_5thOrder`
and `MeltingParam_Assimilation`, each with its `compute_dϕdT`.
-/

@[expose] public section

namespace GeoParamsSpec.MeltFraction

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- `MeltingParam_Caricchi(; a, b, c)` -/
def caricchi (a b c T : α) : α :=
  let θ := (a - (T - c)) / b
  1 / (1 + exp θ)

/-- `compute_dϕdT(::MeltingParam_Caricchi; T)` -/
def caricchi_dϕdT (a b c T : α) : α :=
  let ib := b⁻¹
  exp ((a + c - T) * ib) / (b * ((1 + exp ((a + c - T) * ib)) * (1 + exp ((a + c - T) * ib))))

/-- `evalpoly(x, (a, b, c, d))` -/
def poly3 (a b c d x : α) : α := a + x * (b + x * (c + x * d))

/-- The exponent of `MeltingParam_Smooth3rdOrder`, capped at 200. -/
def smooth3θ (a b c d T0 Tchar T : α) : α :=
  let θ := poly3 a b c d ((T - T0) / Tchar)
  if lt 200 θ then 200 else θ

/-- `MeltingParam_Smooth3rdOrder(; a, b, c, d, T0, Tchar)` -/
def smooth3 (a b c d T0 Tchar T : α) : α :=
  (1 + exp (smooth3θ a b c d T0 Tchar T))⁻¹

/-- `compute_dϕdT(::MeltingParam_Smooth3rdOrder; T)` -/
def smooth3_dϕdT (a b c d T0 Tchar T : α) : α :=
  let x := (T - T0) / Tchar
  let θ := smooth3θ a b c d T0 Tchar T
  Neg.neg (exp θ) * (1 / ((1 + exp θ) * (1 + exp θ))) *
    (b / Tchar + 3 * d * (x * x) / Tchar + 2 * (T - T0) * c / (Tchar * Tchar))

/-- Bounds applied by `apply_bounds = true`: `0` below `T_s`, `1` above `T_l`. -/
def bounded (Ts Tl T ϕ : α) : α :=
  if lt Tl T then 1 else if lt T Ts then 0 else ϕ

/-- Derivative bounds: `0` outside `[T_s, T_l]`. -/
def boundedD (Ts Tl T dϕ : α) : α :=
  if lt Tl T || lt T Ts then 0 else dϕ

/-- `MeltingParam_Quadratic(; T_s, T_l)` -/
def quadratic (Ts Tl T : α) : α :=
  let r := (Tl - T) / (Tl - Ts)
  bounded Ts Tl T (1 - r * r)

/-- `compute_dϕdT(::MeltingParam_Quadratic; T)` -/
def quadratic_dϕdT (Ts Tl T : α) : α :=
  boundedD Ts Tl T ((2 * Tl - 2 * T) / ((Tl - Ts) * (Tl - Ts)))

/-- `MeltingParam_4thOrder(; b, c, d, e, f, T_s, T_l)` -/
def poly4 (b c d e f Ts Tl T : α) : α :=
  bounded Ts Tl T (f + T * (e + T * (d + T * (c + T * b))))

/-- `compute_dϕdT(::MeltingParam_4thOrder; T)` -/
def poly4_dϕdT (b c d e Ts Tl T : α) : α :=
  boundedD Ts Tl T (e + T * (2 * d + T * (3 * c + T * (4 * b))))

/-- `MeltingParam_5thOrder(; a, b, c, d, e, f, T_s, T_l)` -/
def poly5 (a b c d e f Ts Tl T : α) : α :=
  bounded Ts Tl T (f + T * (e + T * (d + T * (c + T * (b + T * a)))))

/-- `compute_dϕdT(::MeltingParam_5thOrder; T)` -/
def poly5_dϕdT (a b c d e Ts Tl T : α) : α :=
  boundedD Ts Tl T (e + T * (2 * d + T * (3 * c + T * (4 * b + T * (5 * a)))))

/-- The exponent rate `k = 2 log(1 + 1/(2a))` of `MeltingParam_Assimilation`. -/
def assimK (a : α) : α := 2 * log (1 + 1 / (2 * a))

/-- `MeltingParam_Assimilation(; T_s, T_l, a)` -/
def assimilation (Ts Tl a T : α) : α :=
  let X := (T - Ts) / (Tl - Ts)
  let k := assimK a
  bounded Ts Tl T <|
    if le X (1 / 2) then a * (exp (k * X) - 1) else 1 - a * (exp (k * (1 - X)) - 1)

/-- `compute_dϕdT(::MeltingParam_Assimilation; T)` -/
def assimilation_dϕdT (Ts Tl a T : α) : α :=
  let X := (T - Ts) / (Tl - Ts)
  let k := assimK a
  boundedD Ts Tl T <|
    if lt (1 / 2) X then k * a * exp (k * (1 - X)) / (Tl - Ts)
    else k * a * exp (k * X) / (Tl - Ts)

end Generic

/-! ## Theorems over ℝ -/

section Real

open Filter Topology Set

variable {Ts Tl T : ℝ}

theorem bounded_of_mem (hT : T ∈ Icc Ts Tl) (ϕ : ℝ) : bounded Ts Tl T ϕ = ϕ := by
  simp [bounded, not_lt.2 hT.1, not_lt.2 hT.2]

theorem boundedD_of_mem (hT : T ∈ Icc Ts Tl) (d : ℝ) : boundedD Ts Tl T d = d := by
  simp [boundedD, not_lt.2 hT.1, not_lt.2 hT.2]

/-- Inside `(T_s, T_l)` the bounds do not change a function near `T`. -/
theorem bounded_eventuallyEq (hT : T ∈ Ioo Ts Tl) (f : ℝ → ℝ) :
    (fun T => bounded Ts Tl T (f T)) =ᶠ[𝓝 T] f := by
  filter_upwards [Ioo_mem_nhds hT.1 hT.2] with x hx
  exact bounded_of_mem (Ioo_subset_Icc_self hx) _

/-! ### `MeltingParam_Caricchi` -/

theorem caricchi_mem (a b c T : ℝ) : 0 < caricchi a b c T ∧ caricchi a b c T < 1 := by
  simp only [caricchi, Scalar.exp_real]
  have := Real.exp_pos ((a - (T - c)) / b)
  exact ⟨by positivity, by rw [div_lt_one (by positivity)]; linarith⟩

theorem caricchi_strictMono {a b c : ℝ} (hb : 0 < b) : StrictMono (caricchi a b c) := by
  intro x y hxy
  simp only [caricchi, Scalar.exp_real]
  apply one_div_lt_one_div_of_lt (by positivity)
  gcongr

theorem caricchi_hasDerivAt {a b c : ℝ} (hb : b ≠ 0) (T : ℝ) :
    HasDerivAt (caricchi a b c) (caricchi_dϕdT a b c T) T := by
  have hθ := ((hasDerivAt_const T a).sub ((hasDerivAt_id' T).sub_const c)).div_const b
  have h := (hθ.exp.const_add 1).inv (by positivity)
  have e : (a + c - T) * b⁻¹ = (a - (T - c)) / b := by ring
  simp only [caricchi_dϕdT, Scalar.exp_real, e]
  convert h using 1
  · funext x; simp [caricchi]
  · simp only [Pi.sub_apply]; field_simp; ring

/-! ### `MeltingParam_Smooth3rdOrder` -/

theorem smooth3_hasDerivAt {a b c d T0 Tchar : ℝ} (hc : Tchar ≠ 0)
    (hθ : poly3 a b c d ((T - T0) / Tchar) < 200) :
    HasDerivAt (smooth3 a b c d T0 Tchar) (smooth3_dϕdT a b c d T0 Tchar T) T := by
  set g : ℝ → ℝ := fun T => poly3 a b c d ((T - T0) / Tchar) with hg
  have hx := ((hasDerivAt_id' T).sub_const T0).div_const Tchar
  have hgd : HasDerivAt g ((1 / Tchar) * (b + 2 * c * ((T - T0) / Tchar) +
      3 * d * ((T - T0) / Tchar) * ((T - T0) / Tchar))) T := by
    have := (hx.mul ((hx.mul ((hx.mul_const d).const_add c)).const_add b)).const_add a
    convert this using 1
    · funext x; simp only [hg, poly3, Pi.mul_apply]
    · simp only [Pi.mul_apply]; ring
  have hcont : ContinuousAt g T := hgd.continuousAt
  have hev : smooth3 a b c d T0 Tchar =ᶠ[𝓝 T] fun x => (1 + Real.exp (g x))⁻¹ := by
    filter_upwards [hcont.preimage_mem_nhds (Iio_mem_nhds hθ)] with x hx
    have hx' : poly3 a b c d ((x - T0) / Tchar) < 200 := hx
    simp [smooth3, smooth3θ, not_lt.2 hx'.le, hg]
  have h := (hgd.exp.const_add 1).inv (by positivity)
  refine HasDerivAt.congr_of_eventuallyEq ?_ hev
  simp only [smooth3_dϕdT, smooth3θ, Scalar.exp_real, Scalar.lt_real]
  simp only [show ¬ (200 : ℝ) < poly3 a b c d ((T - T0) / Tchar) from not_lt.2 hθ.le,
    decide_false, Bool.false_eq_true, ↓reduceIte]
  convert h using 1
  field_simp
  ring

/-- With its default coefficients, `MeltingParam_Smooth3rdOrder` has
`dθ/dx < 0` for every `x`, so the uncapped melt fraction increases strictly
with temperature. -/
theorem smooth3_default_dθ_neg (x : ℝ) :
    (-1619 : ℝ) + 2 * 1699 * x + 3 * (-597.4) * x * x < 0 := by
  nlinarith [sq_nonneg (x - 3398 / 3584.4)]

/-! ### `MeltingParam_Quadratic` -/

theorem quadratic_mem (hs : Ts < Tl) (T : ℝ) :
    0 ≤ quadratic Ts Tl T ∧ quadratic Ts Tl T ≤ 1 := by
  have hd : 0 < Tl - Ts := sub_pos.2 hs
  simp only [quadratic, bounded, Scalar.lt_real]
  split_ifs with h1 h2
  · norm_num
  · norm_num
  · simp only [decide_eq_true_eq, not_lt] at h1 h2
    have r0 : 0 ≤ (Tl - T) / (Tl - Ts) := div_nonneg (by linarith) hd.le
    have r1 : (Tl - T) / (Tl - Ts) ≤ 1 := (div_le_one hd).2 (by linarith)
    constructor <;> nlinarith

theorem quadratic_monotone (hs : Ts < Tl) : Monotone (quadratic Ts Tl) := by
  have hd : 0 < Tl - Ts := sub_pos.2 hs
  intro x y hxy
  have key : ∀ z, Ts ≤ z → z ≤ Tl → quadratic Ts Tl z = 1 - ((Tl - z) / (Tl - Ts)) ^ 2 := by
    intro z h1 h2
    simp only [quadratic, bounded_of_mem ⟨h1, h2⟩]; ring
  have hlo : ∀ z, z < Ts → quadratic Ts Tl z = 0 := by
    intro z hz; simp [quadratic, bounded, not_lt.2 (hz.trans hs).le, hz]
  have hhi : ∀ z, Tl < z → quadratic Ts Tl z = 1 := by
    intro z hz; simp [quadratic, bounded, hz]
  have hm := quadratic_mem hs
  rcases lt_or_ge y Ts with hy | hy
  · rw [hlo x (lt_of_le_of_lt hxy hy), hlo y hy]
  rcases lt_or_ge Tl x with hx | hx
  · rw [hhi x hx, hhi y (lt_of_lt_of_le hx hxy)]
  rcases lt_or_ge x Ts with hx' | hx'
  · rw [hlo x hx']; exact (hm y).1
  rcases lt_or_ge Tl y with hy' | hy'
  · rw [hhi y hy']; exact (hm x).2
  rw [key x hx' hx, key y hy hy']
  have : (Tl - y) / (Tl - Ts) ≤ (Tl - x) / (Tl - Ts) := by gcongr
  have : 0 ≤ (Tl - y) / (Tl - Ts) := div_nonneg (by linarith) hd.le
  nlinarith

/-- The quadratic melt fraction is continuous at the solidus and liquidus. -/
theorem quadratic_endpoints (hs : Ts < Tl) :
    quadratic Ts Tl Ts = 0 ∧ quadratic Ts Tl Tl = 1 := by
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  constructor
  · simp only [quadratic, bounded_of_mem ⟨le_rfl, hs.le⟩]; field_simp; ring
  · simp only [quadratic, bounded_of_mem ⟨hs.le, le_rfl⟩]; ring

theorem quadratic_hasDerivAt (hT : T ∈ Ioo Ts Tl) :
    HasDerivAt (quadratic Ts Tl) (quadratic_dϕdT Ts Tl T) T := by
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 (hT.1.trans hT.2)).ne'
  have hr := ((hasDerivAt_const T Tl).sub (hasDerivAt_id' T)).div_const (Tl - Ts)
  have h := (hr.mul hr).const_sub 1
  refine HasDerivAt.congr_of_eventuallyEq ?_ (bounded_eventuallyEq hT _)
  rw [quadratic_dϕdT, boundedD_of_mem (Ioo_subset_Icc_self hT)]
  convert h using 1
  simp only [Pi.sub_apply]; field_simp; ring

/-! ### Polynomial fits -/

theorem poly4_hasDerivAt {b c d e f : ℝ} (hT : T ∈ Ioo Ts Tl) :
    HasDerivAt (poly4 b c d e f Ts Tl) (poly4_dϕdT b c d e Ts Tl T) T := by
  have hx := hasDerivAt_id' T
  have h := (hx.mul ((hx.mul ((hx.mul ((hx.mul_const b).const_add c)).const_add d)).const_add
    e)).const_add f
  refine HasDerivAt.congr_of_eventuallyEq ?_ (bounded_eventuallyEq hT _)
  rw [poly4_dϕdT, boundedD_of_mem (Ioo_subset_Icc_self hT)]
  convert h using 1; simp only [Pi.mul_apply]; ring

theorem poly5_hasDerivAt {a b c d e f : ℝ} (hT : T ∈ Ioo Ts Tl) :
    HasDerivAt (poly5 a b c d e f Ts Tl) (poly5_dϕdT a b c d e Ts Tl T) T := by
  have hx := hasDerivAt_id' T
  have h := (hx.mul ((hx.mul ((hx.mul ((hx.mul ((hx.mul_const a).const_add b)).const_add
    c)).const_add d)).const_add e)).const_add f
  refine HasDerivAt.congr_of_eventuallyEq ?_ (bounded_eventuallyEq hT _)
  rw [poly5_dϕdT, boundedD_of_mem (Ioo_subset_Icc_self hT)]
  convert h using 1; simp only [Pi.mul_apply]; ring

/-- The default `MeltingParam_5thOrder` coefficients. -/
noncomputable def poly5Default : ℝ → ℝ :=
  poly5 2.083291971482524e-12 (-1.239502833666574e-8) 2.938887604687626e-5
    (-0.034711533077108) 20.425403874539178 (-4.790664658179178e+3) 963.15 1388.2

/-- The default `MeltingParam_5thOrder` melt fraction decreases between
1300 K and 1330 K, inside `[T_s, T_l]`. -/
theorem poly5Default_not_monotone : poly5Default 1330 < poly5Default 1300 := by
  simp only [poly5Default, poly5]
  rw [bounded_of_mem (by norm_num), bounded_of_mem (by norm_num)]
  norm_num

/-! ### `MeltingParam_Assimilation` -/

theorem exp_assimK_half {a : ℝ} (ha : 0 < a) : Real.exp (assimK a * (1 / 2)) = 1 + 1 / (2 * a) := by
  simp only [assimK, Scalar.log_real]
  rw [show 2 * Real.log (1 + 1 / (2 * a)) * (1 / 2) = Real.log (1 + 1 / (2 * a)) by ring,
    Real.exp_log (by positivity)]

/-- Both branches equal `1/2` at `X = 1/2`, so the melt fraction is continuous there. -/
theorem assimilation_branches_at_half {a : ℝ} (ha : 0 < a) :
    a * (Real.exp (assimK a * (1 / 2)) - 1) = 1 / 2 ∧
      1 - a * (Real.exp (assimK a * (1 - 1 / 2)) - 1) = 1 / 2 := by
  rw [show (1 : ℝ) - 1 / 2 = 1 / 2 by norm_num, exp_assimK_half ha]
  constructor <;> field_simp <;> ring

/-- At the solidus the melt fraction is `0`, the value used below `T_s`. -/
theorem assimilation_at_solidus (hs : Ts < Tl) (a : ℝ) : assimilation Ts Tl a Ts = 0 := by
  simp only [assimilation, bounded_of_mem ⟨le_rfl, hs.le⟩, sub_self, zero_div, Scalar.le_real,
    Scalar.exp_real]
  norm_num

/-- At the liquidus the melt fraction is `1`, the value used above `T_l`. -/
theorem assimilation_at_liquidus (hs : Ts < Tl) (a : ℝ) : assimilation Ts Tl a Tl = 1 := by
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  simp only [assimilation, bounded_of_mem ⟨hs.le, le_rfl⟩, div_self hd, Scalar.le_real,
    Scalar.exp_real]
  norm_num

end Real

end GeoParamsSpec.MeltFraction

end
