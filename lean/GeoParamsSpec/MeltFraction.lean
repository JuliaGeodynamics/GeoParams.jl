module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.Calculus.Deriv.Polynomial
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-!
# Melt fraction

Specification of the melting parameterizations in
`src/MeltFraction/MeltingParameterization.jl`:
`MeltingParam_Caricchi`, `MeltingParam_Smooth3rdOrder`,
`MeltingParam_Quadratic`, `MeltingParam_4thOrder`, `MeltingParam_5thOrder`
and `MeltingParam_Assimilation`, each with its `compute_dϕdT` and its flag `apply_bounds`.

The constructors reject the parameters outside `ValidCaricchi`, `ValidSmooth3`,
`ValidInterval` and `ValidAssimilation` with an `ArgumentError`. They also reject parameters
that are not finite, an interval of which only one end is dimensional, and an `a` of
`MeltingParam_Assimilation` too small for `1 / a` to be finite; real numbers have none of these.
The laws with a solidus and a liquidus do not test their bounds in the same order; that would
only matter for `T_l < T < T_s`, which `ValidInterval` excludes.

`quadratic`, `poly4` and `poly5` evaluate the documented formula as it stands, so that they
follow it is not a theorem; the golden vectors compare them with Julia for both values of
`apply_bounds`.
-/

@[expose] public section

namespace GeoParamsSpec.MeltFraction

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- Bounds of `MeltingParam_Caricchi` and `MeltingParam_Smooth3rdOrder`: with
`apply_bounds`, `confine_fraction(ϕ)`. -/
def confined (applyBounds : Bool) (ϕ : α) : α :=
  if applyBounds then if lt 1 ϕ then 1 else if lt ϕ 0 then 0 else ϕ else ϕ

/-- Derivative bounds of the same two laws: with `apply_bounds`, `0` where `ϕ` leaves
`[0, 1]`. -/
def confinedD (applyBounds : Bool) (ϕ dϕ : α) : α :=
  if applyBounds && (lt ϕ 0 || lt 1 ϕ) then 0 else dϕ

/-- `sigmoid_fraction(θ)`: `1 / (1 + exp θ)`, evaluated without a positive exponent. -/
def sigmoidFraction (θ : α) : α :=
  let e := exp (if lt 0 θ then -θ else θ)
  (if lt 0 θ then e else 1) / (1 + e)

/-- `sigmoid_slope(θ)`: minus the derivative of `sigmoidFraction`. -/
def sigmoidSlope (θ : α) : α :=
  let e := exp (if lt 0 θ then -θ else θ)
  e / ((1 + e) * (1 + e))

/-- The formula of `MeltingParam_Caricchi(; a, b, c)`, without bounds. -/
def caricchi (a b c T : α) : α := sigmoidFraction ((a - (T - c)) / b)

/-- `MeltingParam_Caricchi(; a, b, c, apply_bounds)` -/
def caricchiLaw (applyBounds : Bool) (a b c T : α) : α :=
  confined applyBounds (caricchi a b c T)

/-- The formula of `compute_dϕdT(::MeltingParam_Caricchi; T)`, without bounds. -/
def caricchi_dϕdT (a b c T : α) : α := sigmoidSlope ((a - (T - c)) / b) / b

/-- `compute_dϕdT(::MeltingParam_Caricchi; T)` -/
def caricchiLaw_dϕdT (applyBounds : Bool) (a b c T : α) : α :=
  confinedD applyBounds (caricchi a b c T) (caricchi_dϕdT a b c T)

/-- `evalpoly(x, (a, b, c, d))` -/
def poly3 (a b c d x : α) : α := a + x * (b + x * (c + x * d))

/-- The exponent of `MeltingParam_Smooth3rdOrder`, capped at 200. -/
def smooth3θ (a b c d T0 Tchar T : α) : α :=
  let θ := poly3 a b c d ((T - T0) / Tchar)
  if lt 200 θ then 200 else θ

/-- The formula of `MeltingParam_Smooth3rdOrder(; a, b, c, d, T0, Tchar)`, without bounds. -/
def smooth3 (a b c d T0 Tchar T : α) : α :=
  sigmoidFraction (smooth3θ a b c d T0 Tchar T)

/-- `MeltingParam_Smooth3rdOrder(; a, b, c, d, T0, Tchar, apply_bounds)` -/
def smooth3Law (applyBounds : Bool) (a b c d T0 Tchar T : α) : α :=
  confined applyBounds (smooth3 a b c d T0 Tchar T)

/-- The formula of `compute_dϕdT(::MeltingParam_Smooth3rdOrder; T)`, without bounds. -/
def smooth3_dϕdT (a b c d T0 Tchar T : α) : α :=
  let x := (T - T0) / Tchar
  let slope := sigmoidSlope (smooth3θ a b c d T0 Tchar T)
  if lt 200 (poly3 a b c d x) || le slope 0 then 0
  else -slope * ((b + x * (2 * c + x * (3 * d))) / Tchar)

/-- `compute_dϕdT(::MeltingParam_Smooth3rdOrder; T)` -/
def smooth3Law_dϕdT (applyBounds : Bool) (a b c d T0 Tchar T : α) : α :=
  confinedD applyBounds (smooth3 a b c d T0 Tchar T) (smooth3_dϕdT a b c d T0 Tchar T)

/-- Bounds of `MeltingParam_Quadratic` and `MeltingParam_Assimilation`: with `apply_bounds`,
`1` above `T_l`, tested first, then `0` below `T_s`. -/
def bounded (applyBounds : Bool) (Ts Tl T ϕ : α) : α :=
  if applyBounds then if lt Tl T then 1 else if lt T Ts then 0 else ϕ else ϕ

/-- Bounds of `MeltingParam_4thOrder` and `MeltingParam_5thOrder`: with `apply_bounds`, `0`
below `T_s`, tested first, then `1` above `T_l`. -/
def boundedSolidusFirst (applyBounds : Bool) (Ts Tl T ϕ : α) : α :=
  if applyBounds then if lt T Ts then 0 else if lt Tl T then 1 else ϕ else ϕ

/-- Derivative bounds of all four laws: with `apply_bounds`, `0` outside `[T_s, T_l]`.
The order of the two tests in the Julia `||` does not affect the value. -/
def boundedD (applyBounds : Bool) (Ts Tl T dϕ : α) : α :=
  if applyBounds && (lt Tl T || lt T Ts) then 0 else dϕ

/-- `MeltingParam_Quadratic(; T_s, T_l, apply_bounds)` -/
def quadratic (applyBounds : Bool) (Ts Tl T : α) : α :=
  let r := (Tl - T) / (Tl - Ts)
  bounded applyBounds Ts Tl T (1 - r * r)

/-- `compute_dϕdT(::MeltingParam_Quadratic; T)` -/
def quadratic_dϕdT (applyBounds : Bool) (Ts Tl T : α) : α :=
  boundedD applyBounds Ts Tl T (2 * ((Tl - T) / (Tl - Ts)) / (Tl - Ts))

/-- `MeltingParam_4thOrder(; b, c, d, e, f, T_s, T_l, apply_bounds)` -/
def poly4 (applyBounds : Bool) (b c d e f Ts Tl T : α) : α :=
  boundedSolidusFirst applyBounds Ts Tl T (f + T * (e + T * (d + T * (c + T * b))))

/-- `compute_dϕdT(::MeltingParam_4thOrder; T)` -/
def poly4_dϕdT (applyBounds : Bool) (b c d e Ts Tl T : α) : α :=
  boundedD applyBounds Ts Tl T (e + T * (2 * d + T * (3 * c + T * (4 * b))))

/-- `MeltingParam_5thOrder(; a, b, c, d, e, f, T_s, T_l, apply_bounds)` -/
def poly5 (applyBounds : Bool) (a b c d e f Ts Tl T : α) : α :=
  boundedSolidusFirst applyBounds Ts Tl T (f + T * (e + T * (d + T * (c + T * (b + T * a)))))

/-- `compute_dϕdT(::MeltingParam_5thOrder; T)` -/
def poly5_dϕdT (applyBounds : Bool) (a b c d e Ts Tl T : α) : α :=
  boundedD applyBounds Ts Tl T (e + T * (2 * d + T * (3 * c + T * (4 * b + T * (5 * a)))))

/-- `assimilation_rate(a)`: the exponent rate `k = 2 log(1 + 1/(2a))` of
`MeltingParam_Assimilation`, evaluated with `log1p`. -/
def assimK (a : α) : α := 2 * log1p (a⁻¹ / 2)

/-- `MeltingParam_Assimilation(; T_s, T_l, a, apply_bounds)` -/
def assimilation (applyBounds : Bool) (Ts Tl a T : α) : α :=
  let X := (T - Ts) / (Tl - Ts)
  let k := assimK a
  bounded applyBounds Ts Tl T <|
    if le X (1 / 2) then a * expm1 (k * X) else 1 - a * expm1 (k * (1 - X))

/-- `compute_dϕdT(::MeltingParam_Assimilation; T)` -/
def assimilation_dϕdT (applyBounds : Bool) (Ts Tl a T : α) : α :=
  let X := (T - Ts) / (Tl - Ts)
  let k := assimK a
  boundedD applyBounds Ts Tl T (k * a * exp (k * (if lt (1 - X) X then 1 - X else X)) / (Tl - Ts))

end Generic

/-! ## Theorems over ℝ -/

section Real

open Filter Topology Set

variable {Ts Tl T : ℝ}

/-- `MeltingParam_Caricchi` accepts these parameters: `b` divides. -/
abbrev ValidCaricchi (b : ℝ) : Prop := b ≠ 0

/-- `MeltingParam_Smooth3rdOrder` accepts these parameters: `Tchar` divides. -/
abbrev ValidSmooth3 (Tchar : ℝ) : Prop := Tchar ≠ 0

/-- `MeltingParam_Quadratic`, `MeltingParam_4thOrder` and `MeltingParam_5thOrder` accept
these parameters: the solidus is below the liquidus. -/
abbrev ValidInterval (Ts Tl : ℝ) : Prop := Ts < Tl

/-- `MeltingParam_Assimilation` accepts these parameters. -/
abbrev ValidAssimilation (Ts Tl a : ℝ) : Prop := Ts < Tl ∧ 0 < a

theorem sigmoidFraction_eq (θ : ℝ) : sigmoidFraction θ = 1 / (1 + Real.exp θ) := by
  simp only [sigmoidFraction, Scalar.exp_real, Scalar.lt_real, decide_eq_true_eq]
  split_ifs with h
  · have := Real.exp_pos θ
    rw [Real.exp_neg]; field_simp; ring
  · rfl

theorem sigmoidSlope_eq (θ : ℝ) : sigmoidSlope θ = Real.exp θ / (1 + Real.exp θ) ^ 2 := by
  simp only [sigmoidSlope, Scalar.exp_real, Scalar.lt_real, decide_eq_true_eq]
  split_ifs with h
  · have := Real.exp_pos θ
    rw [Real.exp_neg]; field_simp; ring
  · ring

theorem sigmoidSlope_pos (θ : ℝ) : 0 < sigmoidSlope θ := by
  rw [sigmoidSlope_eq]; positivity

/-- Over `ℝ` the slope never vanishes, so where the cap is inactive the underflow branch is not
taken. -/
theorem smooth3_dϕdT_eq {a b c d T0 Tchar T : ℝ} (h : poly3 a b c d ((T - T0) / Tchar) ≤ 200) :
    smooth3_dϕdT a b c d T0 Tchar T = -sigmoidSlope (smooth3θ a b c d T0 Tchar T) *
      ((b + (T - T0) / Tchar * (2 * c + (T - T0) / Tchar * (3 * d))) / Tchar) := by
  simp [smooth3_dϕdT, not_lt.2 h, not_le.2 (sigmoidSlope_pos _)]

theorem confined_of_mem {ϕ : ℝ} (h : 0 < ϕ ∧ ϕ < 1) (ab : Bool) : confined ab ϕ = ϕ := by
  simp [confined, h.1.not_gt, h.2.not_gt]

theorem confinedD_of_mem {ϕ : ℝ} (h : 0 < ϕ ∧ ϕ < 1) (ab : Bool) (d : ℝ) :
    confinedD ab ϕ d = d := by
  simp [confinedD, h.1.not_gt, h.2.not_gt]

theorem bounded_of_mem (hT : T ∈ Icc Ts Tl) (ab : Bool) (ϕ : ℝ) : bounded ab Ts Tl T ϕ = ϕ := by
  simp [bounded, not_lt.2 hT.1, not_lt.2 hT.2]

theorem boundedSolidusFirst_of_mem (hT : T ∈ Icc Ts Tl) (ab : Bool) (ϕ : ℝ) :
    boundedSolidusFirst ab Ts Tl T ϕ = ϕ := by
  simp [boundedSolidusFirst, not_lt.2 hT.1, not_lt.2 hT.2]

theorem boundedD_of_mem (hT : T ∈ Icc Ts Tl) (ab : Bool) (d : ℝ) : boundedD ab Ts Tl T d = d := by
  simp [boundedD, not_lt.2 hT.1, not_lt.2 hT.2]

/-- Without `apply_bounds`, or inside `(T_s, T_l)`, the bounds do not change a derivative. -/
theorem boundedD_of_inactive {ab : Bool} (h : ab = false ∨ T ∈ Ioo Ts Tl) (d : ℝ) :
    boundedD ab Ts Tl T d = d := by
  rcases h with rfl | hT
  · simp [boundedD]
  · exact boundedD_of_mem (Ioo_subset_Icc_self hT) ab d

/-- Without `apply_bounds`, or inside `(T_s, T_l)`, the bounds do not change a function near
`T`. -/
theorem bounded_eventuallyEq {ab : Bool} (h : ab = false ∨ T ∈ Ioo Ts Tl) (f : ℝ → ℝ) :
    (fun T => bounded ab Ts Tl T (f T)) =ᶠ[𝓝 T] f := by
  rcases h with rfl | hT
  · simp [bounded]
  filter_upwards [Ioo_mem_nhds hT.1 hT.2] with x hx
  exact bounded_of_mem (Ioo_subset_Icc_self hx) _ _

theorem boundedSolidusFirst_eventuallyEq {ab : Bool} (h : ab = false ∨ T ∈ Ioo Ts Tl)
    (f : ℝ → ℝ) : (fun T => boundedSolidusFirst ab Ts Tl T (f T)) =ᶠ[𝓝 T] f := by
  rcases h with rfl | hT
  · simp [boundedSolidusFirst]
  filter_upwards [Ioo_mem_nhds hT.1 hT.2] with x hx
  exact boundedSolidusFirst_of_mem (Ioo_subset_Icc_self hx) _ _

/-- A law that reaches `0` at `T_s` and `1` at `T_l` is its own value at the clamped
temperature. -/
private theorem bounded_eq_clamp {f : ℝ → ℝ} (hs : Ts ≤ Tl) (h0 : f Ts = 0) (h1 : f Tl = 1) :
    (fun T => bounded true Ts Tl T (f T)) = fun T => f (max Ts (min T Tl)) := by
  funext T
  simp only [bounded, Scalar.lt_real, decide_eq_true_eq, ↓reduceIte]
  split_ifs with h h'
  · rw [min_eq_right h.le, max_eq_right hs, h1]
  · rw [min_eq_left (h'.le.trans hs), max_eq_left h'.le, h0]
  · rw [min_eq_left (not_lt.1 h), max_eq_right (not_lt.1 h')]

/-- The docstrings of `MeltingParam_Quadratic`, `MeltingParam_4thOrder`,
`MeltingParam_5thOrder` and `MeltingParam_Assimilation` all promise, "With `apply_bounds = true`
(the default)", "ϕ = 1 if T > T_l" and "ϕ = 0 if T < T_s", and that "`compute_dϕdT` is 0 outside
[T_s, T_l]". With `apply_bounds = false` the formulas are used there instead. -/
theorem bounded_laws_outside (a b c d e f : ℝ) {A : ℝ} (hv : ValidAssimilation Ts Tl A) :
    (Tl < T → quadratic true Ts Tl T = 1 ∧ poly4 true b c d e f Ts Tl T = 1 ∧
      poly5 true a b c d e f Ts Tl T = 1 ∧ assimilation true Ts Tl A T = 1) ∧
    (T < Ts → quadratic true Ts Tl T = 0 ∧ poly4 true b c d e f Ts Tl T = 0 ∧
      poly5 true a b c d e f Ts Tl T = 0 ∧ assimilation true Ts Tl A T = 0) ∧
    (Tl < T ∨ T < Ts → quadratic_dϕdT true Ts Tl T = 0 ∧ poly4_dϕdT true b c d e Ts Tl T = 0 ∧
      poly5_dϕdT true a b c d e Ts Tl T = 0 ∧ assimilation_dϕdT true Ts Tl A T = 0) := by
  have hs := hv.1
  refine ⟨fun h => ?_, fun h => ?_, fun h => ?_⟩
  · have h' : ¬ T < Ts := (hs.trans h).not_gt
    simp [quadratic, poly4, poly5, assimilation, bounded, boundedSolidusFirst, h, h']
  · have h' : ¬ Tl < T := (h.trans hs).not_gt
    simp [quadratic, poly4, poly5, assimilation, bounded, boundedSolidusFirst, h, h']
  · simp [quadratic_dϕdT, poly4_dϕdT, poly5_dϕdT, assimilation_dϕdT, boundedD, h]

theorem bounded_laws_outside_witness :
    ∃ Ts Tl _T _a _b _c _d _e _f A : ℝ, ValidAssimilation Ts Tl A :=
  ⟨1000, 1300, 1100, 0, 0, 0, 0, 0, 0, 0.005, by norm_num, by norm_num⟩

/-! ### `MeltingParam_Caricchi` -/

private theorem caricchi_mem_raw (a b c T : ℝ) : 0 < caricchi a b c T ∧ caricchi a b c T < 1 := by
  simp only [caricchi, sigmoidFraction_eq]
  have := Real.exp_pos ((a - (T - c)) / b)
  exact ⟨by positivity, by rw [div_lt_one (by positivity)]; linarith⟩

private theorem caricchiLaw_eq (ab : Bool) (a b c : ℝ) : caricchiLaw ab a b c = caricchi a b c :=
  funext fun T => confined_of_mem (caricchi_mem_raw a b c T) ab

private theorem caricchiLaw_dϕdT_eq (ab : Bool) (a b c : ℝ) :
    caricchiLaw_dϕdT ab a b c = caricchi_dϕdT a b c := by
  funext T
  rw [caricchiLaw_dϕdT, confinedD_of_mem (caricchi_mem_raw a b c T)]

/-- The docstring: with `apply_bounds = true` "ϕ is confined to [0, 1]". The melt fraction is a
fraction for either value of the flag. -/
theorem caricchi_mem {a b c : ℝ} (_hb : ValidCaricchi b) (ab : Bool) (T : ℝ) :
    0 < caricchiLaw ab a b c T ∧ caricchiLaw ab a b c T < 1 := by
  rw [caricchiLaw_eq]; exact caricchi_mem_raw a b c T

theorem caricchi_mem_witness : ∃ _a b _c : ℝ, ValidCaricchi b :=
  ⟨800, 23, 273.15, by norm_num⟩

/-- The docstring: "θ = (a - (T - c)) / b" and "ϕ = 1 / (1 + e^θ)". The law evaluates this
without a positive exponent. -/
theorem caricchi_formula {a b c : ℝ} (_hb : ValidCaricchi b) (ab : Bool) (T : ℝ) :
    caricchiLaw ab a b c T = 1 / (1 + Real.exp ((a - (T - c)) / b)) := by
  rw [caricchiLaw_eq, caricchi, sigmoidFraction_eq]

theorem caricchi_formula_witness : ∃ _a b _c : ℝ, ValidCaricchi b :=
  ⟨800, 23, 273.15, by norm_num⟩

/-- "The formula never leaves this range, so `apply_bounds = false` gives the same values": the
bounds change neither the melt fraction nor its derivative. -/
theorem caricchi_bounds_inactive {a b c : ℝ} (_hb : ValidCaricchi b) (ab : Bool) (T : ℝ) :
    caricchiLaw ab a b c T = caricchi a b c T ∧
      caricchiLaw_dϕdT ab a b c T = caricchi_dϕdT a b c T := by
  rw [caricchiLaw_eq, caricchiLaw_dϕdT_eq]; exact ⟨rfl, rfl⟩

theorem caricchi_bounds_inactive_witness : ∃ _a b _c : ℝ, ValidCaricchi b :=
  ⟨800, 23, 273.15, by norm_num⟩

/-- Invariant: melt fraction increases with temperature for a positive width `b`
(default 23 K). The constructor also accepts `b < 0`, which "reverses the curve", so `0 < b` is
the physical range and not the accepted one. -/
theorem caricchi_strictMono {a b c : ℝ} (hb : 0 < b) (ab : Bool) :
    StrictMono (caricchiLaw ab a b c) := by
  rw [caricchiLaw_eq]
  intro x y hxy
  simp only [caricchi, sigmoidFraction_eq]
  apply one_div_lt_one_div_of_lt (by positivity)
  gcongr

theorem caricchi_strictMono_witness : ∃ _a b _c : ℝ, 0 < b :=
  ⟨800, 23, 273.15, by norm_num⟩

/-- "A negative `b` is accepted and reverses the curve: ϕ then decreases with temperature." -/
theorem caricchi_strictAnti {a b c : ℝ} (hb : b < 0) (ab : Bool) :
    StrictAnti (caricchiLaw ab a b c) := by
  rw [caricchiLaw_eq]
  intro x y hxy
  simp only [caricchi, sigmoidFraction_eq]
  apply one_div_lt_one_div_of_lt (by positivity)
  have : (a - (x - c)) / b < (a - (y - c)) / b := (div_lt_div_right_of_neg hb).2 (by linarith)
  gcongr

theorem caricchi_strictAnti_witness : ∃ _a b _c : ℝ, b < 0 :=
  ⟨800, -23, 273.15, by norm_num⟩

/-- Invariant: `compute_dϕdT` ("derivative of melt fraction versus" temperature) is the
derivative of the law. -/
theorem caricchi_hasDerivAt {a b c : ℝ} (hb : ValidCaricchi b) (ab : Bool) (T : ℝ) :
    HasDerivAt (caricchiLaw ab a b c) (caricchiLaw_dϕdT ab a b c T) T := by
  rw [caricchiLaw_eq, caricchiLaw_dϕdT_eq]
  have hθ := ((hasDerivAt_const T a).sub ((hasDerivAt_id' T).sub_const c)).div_const b
  have h := (hθ.exp.const_add 1).inv (by positivity)
  simp only [caricchi_dϕdT, sigmoidSlope_eq]
  convert h using 1
  · funext x; simp [caricchi, sigmoidFraction_eq]
  · simp only [Pi.sub_apply]; field_simp; ring

theorem caricchi_hasDerivAt_witness : ∃ _a b _c : ℝ, ValidCaricchi b :=
  ⟨800, 23, 273.15, by norm_num⟩

/-! ### `MeltingParam_Smooth3rdOrder` -/

private theorem smooth3_mem_raw (a b c d T0 Tchar T : ℝ) :
    0 < smooth3 a b c d T0 Tchar T ∧ smooth3 a b c d T0 Tchar T < 1 := by
  simp only [smooth3, sigmoidFraction_eq, one_div]
  have := Real.exp_pos (smooth3θ a b c d T0 Tchar T)
  exact ⟨by positivity, inv_lt_one_of_one_lt₀ (by linarith)⟩

private theorem smooth3Law_eq (ab : Bool) (a b c d T0 Tchar : ℝ) :
    smooth3Law ab a b c d T0 Tchar = smooth3 a b c d T0 Tchar :=
  funext fun T => confined_of_mem (smooth3_mem_raw a b c d T0 Tchar T) ab

private theorem smooth3Law_dϕdT_eq (ab : Bool) (a b c d T0 Tchar : ℝ) :
    smooth3Law_dϕdT ab a b c d T0 Tchar = smooth3_dϕdT a b c d T0 Tchar :=
  funext fun T => confinedD_of_mem (smooth3_mem_raw a b c d T0 Tchar T) ab _

/-- The docstring: with `apply_bounds = true` "ϕ is confined to [0, 1]". The melt fraction is a
fraction for either value of the flag. -/
theorem smooth3_mem {a b c d T0 Tchar : ℝ} (_hc : ValidSmooth3 Tchar) (ab : Bool) (T : ℝ) :
    0 < smooth3Law ab a b c d T0 Tchar T ∧ smooth3Law ab a b c d T0 Tchar T < 1 := by
  rw [smooth3Law_eq]; exact smooth3_mem_raw a b c d T0 Tchar T

theorem smooth3_mem_witness : ∃ _a _b _c _d _T0 Tchar : ℝ, ValidSmooth3 Tchar :=
  ⟨517.9, -1619, 1699, -597.4, 273.15, 1000, by norm_num⟩

/-- "The formula never leaves this range, so `apply_bounds = false` gives the same values": the
bounds change neither the melt fraction nor its derivative. -/
theorem smooth3_bounds_inactive {a b c d T0 Tchar : ℝ} (_hc : ValidSmooth3 Tchar) (ab : Bool)
    (T : ℝ) : smooth3Law ab a b c d T0 Tchar T = smooth3 a b c d T0 Tchar T ∧
      smooth3Law_dϕdT ab a b c d T0 Tchar T = smooth3_dϕdT a b c d T0 Tchar T := by
  rw [smooth3Law_eq, smooth3Law_dϕdT_eq]; exact ⟨rfl, rfl⟩

theorem smooth3_bounds_inactive_witness : ∃ _a _b _c _d _T0 Tchar : ℝ, ValidSmooth3 Tchar :=
  ⟨517.9, -1619, 1699, -597.4, 273.15, 1000, by norm_num⟩

/-- The docstring gives "ϕ = 1 / (1 + e^θ)" with "θ = a + b x + c x² + d x³", and "θ is capped at
200, which changes ϕ by at most e^{-200}". -/
theorem smooth3_cap_error {a b c d T0 Tchar : ℝ} (_hc : ValidSmooth3 Tchar) (ab : Bool) (T : ℝ) :
    |smooth3Law ab a b c d T0 Tchar T -
      1 / (1 + Real.exp (a + b * ((T - T0) / Tchar) + c * ((T - T0) / Tchar) ^ 2 +
        d * ((T - T0) / Tchar) ^ 3))| ≤ Real.exp (-200) := by
  rw [smooth3Law_eq, show a + b * ((T - T0) / Tchar) + c * ((T - T0) / Tchar) ^ 2 +
    d * ((T - T0) / Tchar) ^ 3 = poly3 a b c d ((T - T0) / Tchar) by simp only [poly3]; ring]
  simp only [smooth3, sigmoidFraction_eq, one_div, smooth3θ, Scalar.lt_real, decide_eq_true_eq]
  set θ := poly3 a b c d ((T - T0) / Tchar)
  split_ifs with h
  · have h1 : Real.exp 200 ≤ Real.exp θ := Real.exp_le_exp.2 h.le
    have h0 := Real.exp_pos 200
    have h2 : (1 + Real.exp θ)⁻¹ ≤ (1 + Real.exp 200)⁻¹ := by gcongr
    have h3 : (1 + Real.exp 200)⁻¹ ≤ (Real.exp 200)⁻¹ := by gcongr; linarith
    have h4 : 0 ≤ (1 + Real.exp θ)⁻¹ := by positivity
    rw [abs_of_nonneg (by linarith), Real.exp_neg]
    linarith
  · rw [sub_self, abs_zero]; exact (Real.exp_pos _).le

theorem smooth3_cap_error_witness : ∃ _a _b _c _d _T0 Tchar : ℝ, ValidSmooth3 Tchar :=
  ⟨517.9, -1619, 1699, -597.4, 273.15, 1000, by norm_num⟩

/-- Invariant: `compute_dϕdT` is the derivative of the law on both sides of the cap on `θ`:
"Where the cap is active ϕ is constant and `compute_dϕdT` returns 0." At `θ = 200` the law has a
kink, so no value is its derivative there in general. -/
theorem smooth3_hasDerivAt {a b c d T0 Tchar : ℝ} (hc : ValidSmooth3 Tchar)
    (hθ : poly3 a b c d ((T - T0) / Tchar) ≠ 200) (ab : Bool) :
    HasDerivAt (smooth3Law ab a b c d T0 Tchar) (smooth3Law_dϕdT ab a b c d T0 Tchar T) T := by
  rw [smooth3Law_eq, smooth3Law_dϕdT_eq]
  set g : ℝ → ℝ := fun T => poly3 a b c d ((T - T0) / Tchar) with hg
  have hx := ((hasDerivAt_id' T).sub_const T0).div_const Tchar
  have hgd : HasDerivAt g ((1 / Tchar) * (b + 2 * c * ((T - T0) / Tchar) +
      3 * d * ((T - T0) / Tchar) * ((T - T0) / Tchar))) T := by
    have := (hx.mul ((hx.mul ((hx.mul_const d).const_add c)).const_add b)).const_add a
    convert this using 1
    · funext x; simp only [hg, poly3, Pi.mul_apply]
    · simp only [Pi.mul_apply]; ring
  have hcont : ContinuousAt g T := hgd.continuousAt
  rcases hθ.lt_or_gt with hθ | hθ
  swap
  · have hev : smooth3 a b c d T0 Tchar =ᶠ[𝓝 T] fun _ => sigmoidFraction 200 := by
      filter_upwards [hcont.preimage_mem_nhds (Ioi_mem_nhds hθ)] with x hx
      have hx' : 200 < poly3 a b c d ((x - T0) / Tchar) := hx
      simp [smooth3, smooth3θ, hx']
    have h0 : smooth3_dϕdT a b c d T0 Tchar T = 0 := by simp [smooth3_dϕdT, hθ]
    rw [h0]
    exact (hasDerivAt_const T _).congr_of_eventuallyEq hev
  have hev : smooth3 a b c d T0 Tchar =ᶠ[𝓝 T] fun x => (1 + Real.exp (g x))⁻¹ := by
    filter_upwards [hcont.preimage_mem_nhds (Iio_mem_nhds hθ)] with x hx
    have hx' : poly3 a b c d ((x - T0) / Tchar) < 200 := hx
    simp [smooth3, sigmoidFraction_eq, smooth3θ, not_lt.2 hx'.le, hg]
  have h := (hgd.exp.const_add 1).inv (by positivity)
  refine HasDerivAt.congr_of_eventuallyEq ?_ hev
  simp only [smooth3_dϕdT_eq hθ.le, sigmoidSlope_eq, smooth3θ, Scalar.lt_real]
  simp only [show ¬ (200 : ℝ) < poly3 a b c d ((T - T0) / Tchar) from not_lt.2 hθ.le,
    decide_false, Bool.false_eq_true, ↓reduceIte]
  convert h using 1
  field_simp
  ring

theorem smooth3_hasDerivAt_witness : ∃ T a b c d T0 Tchar : ℝ,
    ValidSmooth3 Tchar ∧ poly3 a b c d ((T - T0) / Tchar) ≠ 200 :=
  ⟨1273.15, 517.9, -1619, 1699, -597.4, 273.15, 1000, by norm_num, by norm_num [poly3]⟩

/-- A cubic exponent with `d < 0` and `c² < 3 b d` decreases strictly. -/
private theorem poly3_strictAnti {a b c d : ℝ} (hd : d < 0) (h : c ^ 2 < 3 * b * d) :
    StrictAnti (poly3 a b c d) := by
  intro x y hxy
  have hq : b + c * (x + y) + 3 / 4 * d * (x + y) ^ 2 < 0 := by
    by_contra hn
    nlinarith [sq_nonneg (3 / 2 * d * (x + y) + c), mul_nonneg_of_nonpos_of_nonpos hd.le
      (neg_nonpos.2 (not_lt.1 hn)), mul_nonneg (neg_nonneg.2 hd.le) (not_lt.1 hn)]
  have hb : b + c * (x + y) + d * (x ^ 2 + x * y + y ^ 2) < 0 := by
    nlinarith [mul_nonneg (neg_nonneg.2 hd.le) (sq_nonneg (x - y))]
  have : poly3 a b c d y - poly3 a b c d x =
      (y - x) * (b + c * (x + y) + d * (x ^ 2 + x * y + y ^ 2)) := by simp only [poly3]; ring
  nlinarith [mul_neg_of_pos_of_neg (sub_pos.2 hxy) hb]

private theorem smooth3_monotone {a b c d T0 Tchar : ℝ} (hc : 0 < Tchar) (hd : d < 0)
    (h : c ^ 2 < 3 * b * d) :
    Monotone (smooth3 a b c d T0 Tchar) ∧
      StrictMonoOn (smooth3 a b c d T0 Tchar) {T | poly3 a b c d ((T - T0) / Tchar) < 200} := by
  have hθ : StrictAnti fun T => poly3 a b c d ((T - T0) / Tchar) := fun x y hxy =>
    poly3_strictAnti hd h (by gcongr)
  constructor
  · intro x y hxy
    have := hθ.antitone hxy
    simp only [smooth3, sigmoidFraction_eq, one_div, smooth3θ, Scalar.lt_real, decide_eq_true_eq]
    apply inv_anti₀ (by positivity)
    gcongr
    split_ifs <;> linarith
  · intro x hx y hy hxy
    have := hθ hxy
    simp only [mem_ofPred_eq] at hx hy this
    simp only [smooth3, sigmoidFraction_eq, one_div, smooth3θ, Scalar.lt_real, decide_eq_true_eq,
      ite_eq_right hx.not_gt, ite_eq_right hy.not_gt]
    apply inv_strictAnti₀ (by positivity)
    gcongr

/-- `MeltingParam_Smooth3rdOrder()`, the documented fit for basalt. -/
noncomputable def smooth3Basalt : ℝ → ℝ :=
  smooth3Law true 517.9 (-1619) 1699 (-597.4) 273.15 1000

/-- The coefficients the docstring gives for rhyolite. -/
noncomputable def smooth3Rhyolite : ℝ → ℝ :=
  smooth3Law true 3043 (-10552) 12204.9 (-4709) 273.15 1000

/-- Invariant of the default coefficients, "a reasonable fit to experimental data for
basalt": melt fraction never decreases with temperature, and increases strictly wherever the
cap on `θ` is inactive. -/
theorem smooth3Basalt_monotone : Monotone smooth3Basalt ∧ StrictMonoOn smooth3Basalt
    {T | poly3 517.9 (-1619) 1699 (-597.4) ((T - 273.15) / 1000) < 200} := by
  simp only [smooth3Basalt, smooth3Law_eq]
  exact smooth3_monotone (by norm_num) (by norm_num) (by norm_num)

/-- As `smooth3Basalt_monotone`, for the docstring's "data for rhyolite". -/
theorem smooth3Rhyolite_monotone : Monotone smooth3Rhyolite ∧ StrictMonoOn smooth3Rhyolite
    {T | poly3 3043 (-10552) 12204.9 (-4709) ((T - 273.15) / 1000) < 200} := by
  simp only [smooth3Rhyolite, smooth3Law_eq]
  exact smooth3_monotone (by norm_num) (by norm_num) (by norm_num)

/-! ### `MeltingParam_Quadratic` -/

/-- Invariant: with `apply_bounds = true`, the default, the melt fraction is a fraction. -/
theorem quadratic_mem (hs : ValidInterval Ts Tl) (T : ℝ) :
    0 ≤ quadratic true Ts Tl T ∧ quadratic true Ts Tl T ≤ 1 := by
  have hd : 0 < Tl - Ts := sub_pos.2 hs
  simp only [quadratic, bounded, Scalar.lt_real, ↓reduceIte]
  split_ifs with h1 h2
  · norm_num
  · norm_num
  · simp only [decide_eq_true_eq, not_lt] at h1 h2
    have r0 : 0 ≤ (Tl - T) / (Tl - Ts) := div_nonneg (by linarith) hd.le
    have r1 : (Tl - T) / (Tl - Ts) ≤ 1 := (div_le_one hd).2 (by linarith)
    constructor <;> nlinarith

theorem quadratic_mem_witness : ∃ Ts Tl : ℝ, ValidInterval Ts Tl :=
  ⟨963.15, 1273.15, by norm_num⟩

/-- Invariant: with `apply_bounds = true`, the default, the melt fraction never decreases with
temperature. -/
theorem quadratic_monotone (hs : ValidInterval Ts Tl) : Monotone (quadratic true Ts Tl) := by
  have hd : 0 < Tl - Ts := sub_pos.2 hs
  intro x y hxy
  have key : ∀ z, Ts ≤ z → z ≤ Tl → quadratic true Ts Tl z = 1 - ((Tl - z) / (Tl - Ts)) ^ 2 := by
    intro z h1 h2
    simp only [quadratic, bounded_of_mem ⟨h1, h2⟩]; ring
  have hlo : ∀ z, z < Ts → quadratic true Ts Tl z = 0 := by
    intro z hz; simp [quadratic, bounded, not_lt.2 (hz.trans hs).le, hz]
  have hhi : ∀ z, Tl < z → quadratic true Ts Tl z = 1 := by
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

theorem quadratic_monotone_witness : ∃ Ts Tl : ℝ, ValidInterval Ts Tl :=
  ⟨963.15, 1273.15, by norm_num⟩

/-- "With `apply_bounds = false` the parabola is used at every temperature: ϕ is negative below T_s
and decreases again above T_l." -/
theorem quadratic_unbounded (hs : ValidInterval Ts Tl) :
    (∀ T < Ts, quadratic false Ts Tl T < 0) ∧ StrictAntiOn (quadratic false Ts Tl) (Ici Tl) := by
  have hd : 0 < Tl - Ts := sub_pos.2 hs
  have key : ∀ z, quadratic false Ts Tl z = 1 - ((z - Tl) / (Tl - Ts)) ^ 2 := by
    intro z; simp [quadratic, bounded]; ring
  refine ⟨fun T hT => ?_, fun x hx y _ hxy => ?_⟩
  · rw [key]
    have : (T - Tl) / (Tl - Ts) < -1 := by rw [div_lt_iff₀ hd]; linarith
    nlinarith
  · rw [key, key]
    have h0 : 0 ≤ (x - Tl) / (Tl - Ts) := div_nonneg (sub_nonneg.2 hx) hd.le
    have h1 : (x - Tl) / (Tl - Ts) < (y - Tl) / (Tl - Ts) := by gcongr
    nlinarith

theorem quadratic_unbounded_witness : ∃ Ts Tl : ℝ, ValidInterval Ts Tl :=
  ⟨963.15, 1273.15, by norm_num⟩

/-- The formula of the docstring, "ϕ = 1 - ((T_l - T) / (T_l - T_s))²", reaches at the
solidus and liquidus the values "0 if T < T_s" and "1 if T > T_l" used outside them. -/
theorem quadratic_endpoints (hs : ValidInterval Ts Tl) (ab : Bool) :
    quadratic ab Ts Tl Ts = 0 ∧ quadratic ab Ts Tl Tl = 1 := by
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  constructor
  · simp only [quadratic, bounded_of_mem ⟨le_rfl, hs.le⟩]; field_simp; ring
  · simp only [quadratic, bounded_of_mem ⟨hs.le, le_rfl⟩]; ring

theorem quadratic_endpoints_witness : ∃ Ts Tl : ℝ, ValidInterval Ts Tl :=
  ⟨963.15, 1273.15, by norm_num⟩

/-- Invariant: the melt fraction has no jump, also at the solidus and liquidus. -/
theorem quadratic_continuous (hs : ValidInterval Ts Tl) (ab : Bool) :
    Continuous (quadratic ab Ts Tl) := by
  cases ab
  · change Continuous fun T => 1 - (Tl - T) / (Tl - Ts) * ((Tl - T) / (Tl - Ts)); fun_prop
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  have := bounded_eq_clamp (f := fun T => 1 - (Tl - T) / (Tl - Ts) * ((Tl - T) / (Tl - Ts)))
    hs.le (by simp [div_self hd]) (by simp)
  change Continuous fun T =>
    bounded true Ts Tl T (1 - (Tl - T) / (Tl - Ts) * ((Tl - T) / (Tl - Ts)))
  rw [this]
  fun_prop

theorem quadratic_continuous_witness : ∃ Ts Tl : ℝ, ValidInterval Ts Tl :=
  ⟨963.15, 1273.15, by norm_num⟩

/-- Invariant: `compute_dϕdT` is the derivative of the law between solidus and liquidus, and with
`apply_bounds = false` at every temperature. -/
theorem quadratic_hasDerivAt (hs : ValidInterval Ts Tl) (ab : Bool) (T : ℝ)
    (h : ab = false ∨ T ∈ Ioo Ts Tl) :
    HasDerivAt (quadratic ab Ts Tl) (quadratic_dϕdT ab Ts Tl T) T := by
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  have hr := ((hasDerivAt_const T Tl).sub (hasDerivAt_id' T)).div_const (Tl - Ts)
  have hd' := (hr.mul hr).const_sub 1
  refine HasDerivAt.congr_of_eventuallyEq ?_ (bounded_eventuallyEq h _)
  rw [quadratic_dϕdT, boundedD_of_inactive h]
  convert hd' using 1
  simp only [Pi.sub_apply]; field_simp; ring

theorem quadratic_hasDerivAt_witness : ∃ Ts Tl : ℝ, ValidInterval Ts Tl ∧
    ∃ (ab : Bool) (T : ℝ), ab = false ∨ T ∈ Ioo Ts Tl :=
  ⟨963.15, 1273.15, by norm_num, true, 1000, .inr (by norm_num)⟩

/-! ### Polynomial fits -/

/-- Invariant: `compute_dϕdT` is the derivative of the law between solidus and liquidus, and with
`apply_bounds = false` at every temperature. -/
theorem poly4_hasDerivAt {b c d e f : ℝ} (_hs : ValidInterval Ts Tl) (ab : Bool) (T : ℝ)
    (h : ab = false ∨ T ∈ Ioo Ts Tl) :
    HasDerivAt (poly4 ab b c d e f Ts Tl) (poly4_dϕdT ab b c d e Ts Tl T) T := by
  have hx := hasDerivAt_id' T
  have hd := (hx.mul ((hx.mul ((hx.mul ((hx.mul_const b).const_add c)).const_add d)).const_add
    e)).const_add f
  refine HasDerivAt.congr_of_eventuallyEq ?_ (boundedSolidusFirst_eventuallyEq h _)
  rw [poly4_dϕdT, boundedD_of_inactive h]
  convert hd using 1; simp only [Pi.mul_apply]; ring

theorem poly4_hasDerivAt_witness : ∃ Ts Tl _b _c _d _e _f : ℝ, ValidInterval Ts Tl ∧
    ∃ (ab : Bool) (T : ℝ), ab = false ∨ T ∈ Ioo Ts Tl :=
  ⟨963.15, 1270.15, 0, 0, 0, 0, 0, by norm_num, true, 1000, .inr (by norm_num)⟩

/-- Invariant: `compute_dϕdT` is the derivative of the law between solidus and liquidus, and with
`apply_bounds = false` at every temperature. -/
theorem poly5_hasDerivAt {a b c d e f : ℝ} (_hs : ValidInterval Ts Tl) (ab : Bool) (T : ℝ)
    (h : ab = false ∨ T ∈ Ioo Ts Tl) :
    HasDerivAt (poly5 ab a b c d e f Ts Tl) (poly5_dϕdT ab a b c d e Ts Tl T) T := by
  have hx := hasDerivAt_id' T
  have hd := (hx.mul ((hx.mul ((hx.mul ((hx.mul ((hx.mul_const a).const_add b)).const_add
    c)).const_add d)).const_add e)).const_add f
  refine HasDerivAt.congr_of_eventuallyEq ?_ (boundedSolidusFirst_eventuallyEq h _)
  rw [poly5_dϕdT, boundedD_of_inactive h]
  convert hd using 1; simp only [Pi.mul_apply]; ring

theorem poly5_hasDerivAt_witness : ∃ Ts Tl _a _b _c _d _e _f : ℝ, ValidInterval Ts Tl ∧
    ∃ (ab : Bool) (T : ℝ), ab = false ∨ T ∈ Ioo Ts Tl :=
  ⟨963.15, 1388.2, 0, 0, 0, 0, 0, 0, by norm_num, true, 1000, .inr (by norm_num)⟩

/-- `MeltingParam_4thOrder()` -/
noncomputable def poly4Default : ℝ → ℝ :=
  poly4 true (-7.594512597174117e-10) 3.469192091489447e-6 (-0.00592352980926)
    4.482855645604745 (-1.268730161921053e+3) 963.15 1270.15

/-- The docstring warns: "The default fit gives ϕ ≈ 0.0097 at T_s and ϕ ≈ 0.9978 at T_l, so
with `apply_bounds = true` ϕ jumps to 0 below T_s and to 1 above T_l." The values hold to the
quoted digits, and the law is `0` and `1` outside. -/
theorem poly4Default_jumps :
    |poly4Default 963.15 - 0.0097| < 5e-5 ∧ |poly4Default 1270.15 - 0.9978| < 5e-5 ∧
      (∀ T < 963.15, poly4Default T = 0) ∧ ∀ T > 1270.15, poly4Default T = 1 := by
  refine ⟨?_, ?_, fun T hT => ?_, fun T hT => ?_⟩
  · simp only [poly4Default, poly4]
    rw [boundedSolidusFirst_of_mem (by norm_num), abs_lt]; norm_num
  · simp only [poly4Default, poly4]
    rw [boundedSolidusFirst_of_mem (by norm_num), abs_lt]; norm_num
  · exact ((bounded_laws_outside (A := 1) 0 _ _ _ _ _ ⟨by norm_num, one_pos⟩).2.1 hT).2.1
  · exact ((bounded_laws_outside (A := 1) 0 _ _ _ _ _ ⟨by norm_num, one_pos⟩).1 hT).2.1

/-- `MeltingParam_5thOrder()` -/
noncomputable def poly5Default : ℝ → ℝ :=
  poly5 true 2.083291971482524e-12 (-1.239502833666574e-8) 2.938887604687626e-5
    (-0.034711533077108) 20.425403874539178 (-4.790664658179178e+3) 963.15 1388.2

/-- `compute_dϕdT(::MeltingParam_5thOrder(); T)` -/
noncomputable def poly5Default_dϕdT : ℝ → ℝ :=
  poly5_dϕdT true 2.083291971482524e-12 (-1.239502833666574e-8) 2.938887604687626e-5
    (-0.034711533077108) 20.425403874539178 963.15 1388.2

/-- The docstring warns: "ϕ decreases from 0.9070 to 0.9006 between about 1298 K and 1337 K,
where `compute_dϕdT` is negative." The values hold to the quoted digits, and the derivative is
negative on `[1299, 1336]` and positive at 1298 K and 1337 K. -/
theorem poly5Default_decrease :
    |poly5Default 1298 - 0.9070| < 5e-5 ∧ |poly5Default 1337 - 0.9006| < 5e-5 ∧
      (∀ T ∈ Icc (1299 : ℝ) 1336, poly5Default_dϕdT T < 0) ∧
      0 < poly5Default_dϕdT 1298 ∧ 0 < poly5Default_dϕdT 1337 := by
  refine ⟨?_, ?_, fun T hT => ?_, ?_, ?_⟩
  · simp only [poly5Default, poly5]
    rw [boundedSolidusFirst_of_mem (by norm_num), abs_lt]; norm_num
  · simp only [poly5Default, poly5]
    rw [boundedSolidusFirst_of_mem (by norm_num), abs_lt]; norm_num
  · obtain ⟨h1, h2⟩ := hT
    simp only [poly5Default_dϕdT, poly5_dϕdT]
    rw [boundedD_of_mem ⟨by linarith, by linarith⟩]
    obtain ⟨s, rfl⟩ : ∃ s, T = 1299 + s := ⟨T - 1299, by ring⟩
    have hs0 : 0 ≤ s := by linarith
    have hs1 : 0 ≤ 37 - s := by linarith
    norm_num
    nlinarith [mul_nonneg hs0 hs1, mul_nonneg (mul_nonneg hs0 hs1) hs0,
      mul_nonneg (mul_nonneg hs0 hs1) hs1, mul_nonneg (mul_nonneg hs0 hs1) (sq_nonneg s)]
  · simp only [poly5Default_dϕdT, poly5_dϕdT]
    rw [boundedD_of_mem (by norm_num)]; norm_num
  · simp only [poly5Default_dϕdT, poly5_dϕdT]
    rw [boundedD_of_mem (by norm_num)]; norm_num

/-! ### `MeltingParam_Assimilation` -/

theorem assimK_eq (a : ℝ) : assimK a = 2 * Real.log (1 + 1 / (2 * a)) := by
  rw [assimK, Scalar.log1p_real, show a⁻¹ / 2 = 1 / (2 * a) by rw [one_div, mul_inv]; ring]

theorem exp_assimK_half {a : ℝ} (ha : 0 < a) : Real.exp (assimK a * (1 / 2)) = 1 + 1 / (2 * a) := by
  rw [assimK_eq, show 2 * Real.log (1 + 1 / (2 * a)) * (1 / 2) = Real.log (1 + 1 / (2 * a)) by ring,
    Real.exp_log (by positivity)]

/-- Both branches equal `1/2` at `X = 1/2`, so the melt fraction is continuous there. -/
theorem assimilation_branches_at_half {a : ℝ} (ha : 0 < a) :
    a * (Real.exp (assimK a * (1 / 2)) - 1) = 1 / 2 ∧
      1 - a * (Real.exp (assimK a * (1 - 1 / 2)) - 1) = 1 / 2 := by
  rw [show (1 : ℝ) - 1 / 2 = 1 / 2 by norm_num, exp_assimK_half ha]
  constructor <;> field_simp <;> ring

/-- The law between the bounds, as a function of `X`. -/
private noncomputable def assimX (a X : ℝ) : ℝ :=
  if X ≤ 1 / 2 then a * (Real.exp (assimK a * X) - 1)
  else 1 - a * (Real.exp (assimK a * (1 - X)) - 1)

private theorem assimilation_eq (ab : Bool) (Ts Tl a : ℝ) :
    assimilation ab Ts Tl a = fun T => bounded ab Ts Tl T (assimX a ((T - Ts) / (Tl - Ts))) := by
  funext T; simp [assimilation, assimX]

private theorem assimK_pos {a : ℝ} (ha : 0 < a) : 0 < assimK a := by
  have : 0 < 1 / (2 * a) := by positivity
  have := Real.log_pos (show 1 < 1 + 1 / (2 * a) by linarith)
  rw [assimK_eq]; positivity

private theorem assimX_zero (a : ℝ) : assimX a 0 = 0 := by simp [assimX]

private theorem assimX_one (a : ℝ) : assimX a 1 = 1 := by norm_num [assimX]

private theorem assimX_half {a : ℝ} (ha : 0 < a) : assimX a (1 / 2) = 1 / 2 := by
  rw [assimX, ite_eq_left le_rfl]; exact (assimilation_branches_at_half ha).1

private theorem assimX_symm {a : ℝ} (ha : 0 < a) (X : ℝ) : assimX a (1 - X) = 1 - assimX a X := by
  rcases lt_trichotomy X (1 / 2) with h | rfl | h
  · rw [assimX, ite_eq_right (by linarith), assimX, ite_eq_left h.le, sub_sub_cancel]
  · rw [show (1 : ℝ) - 1 / 2 = 1 / 2 by norm_num, assimX_half ha]; norm_num
  · rw [assimX, ite_eq_left (by linarith), assimX, ite_eq_right (by linarith)]; ring

private theorem assimX_hasDerivAt {a : ℝ} (ha : 0 < a) (X : ℝ) :
    HasDerivAt (assimX a) (assimK a * a * Real.exp (assimK a * min X (1 - X))) X := by
  have d1 : HasDerivAt (fun X => a * (Real.exp (assimK a * X) - 1))
      (assimK a * a * Real.exp (assimK a * X)) X := by
    convert ((((hasDerivAt_id' X).const_mul (assimK a)).exp.sub_const 1).const_mul a) using 1
    ring
  have d2 : HasDerivAt (fun X => 1 - a * (Real.exp (assimK a * (1 - X)) - 1))
      (assimK a * a * Real.exp (assimK a * (1 - X))) X := by
    convert (((((hasDerivAt_id' X).const_sub 1).const_mul (assimK a)).exp.sub_const 1).const_mul
      a).const_sub 1 using 1
    ring
  rcases lt_trichotomy X (1 / 2) with h | h | h
  · rw [min_eq_left (by linarith)]
    refine d1.congr_of_eventuallyEq ?_
    filter_upwards [Iio_mem_nhds h] with x hx
    rw [assimX, ite_eq_left (le_of_lt hx)]
  · have e : 1 - X = X := by linarith
    rw [e] at d2 ⊢
    rw [min_self, ← hasDerivWithinAt_univ, ← Iic_union_Ici (a := X)]
    refine (d1.hasDerivWithinAt.congr (fun x hx => ?_) ?_).union
      (d2.hasDerivWithinAt.congr (fun x hx => ?_) ?_)
    · rw [assimX, ite_eq_left (h ▸ hx)]
    · rw [assimX, ite_eq_left h.le]
    · rcases (mem_Ici.1 hx).eq_or_lt with rfl | hx
      · rw [h, assimX_half ha, (assimilation_branches_at_half ha).2]
      · rw [assimX, ite_eq_right (by linarith)]
    · rw [h, assimX_half ha, (assimilation_branches_at_half ha).2]
  · rw [min_eq_right (by linarith)]
    refine d2.congr_of_eventuallyEq ?_
    filter_upwards [Ioi_mem_nhds h] with x hx
    rw [assimX, ite_eq_right (not_le.2 hx)]

private theorem assimX_strictMono {a : ℝ} (ha : 0 < a) : StrictMono (assimX a) :=
  strictMono_of_deriv_pos fun X => by
    have := assimK_pos ha
    rw [(assimX_hasDerivAt ha X).deriv]; positivity

private theorem assimilation_eq_clamp {a : ℝ} (hs : Ts < Tl) :
    assimilation true Ts Tl a = fun T => assimX a ((max Ts (min T Tl) - Ts) / (Tl - Ts)) := by
  rw [assimilation_eq]
  exact bounded_eq_clamp (f := fun T => assimX a ((T - Ts) / (Tl - Ts))) hs.le
    (by simp [assimX_zero]) (by simp [div_self (sub_pos.2 hs).ne', assimX_one])

/-- The docstring: between the bounds, and with `apply_bounds = false` everywhere, "X = (T - T_s) /
(T_l - T_s)", "k = 2 ln(1 + 1/(2a))", "ϕ = a (e^{kX} - 1) if X ≤ 0.5" and
"ϕ = 1 - a (e^{k(1-X)} - 1) if X > 0.5". The law evaluates this with `log1p` and `expm1`. -/
theorem assimilation_formula {a : ℝ} (_hv : ValidAssimilation Ts Tl a) (ab : Bool) (T : ℝ)
    (h : ab = false ∨ T ∈ Icc Ts Tl) :
    let X := (T - Ts) / (Tl - Ts)
    let k := 2 * Real.log (1 + 1 / (2 * a))
    assimilation ab Ts Tl a T =
      if X ≤ 1 / 2 then a * (Real.exp (k * X) - 1) else 1 - a * (Real.exp (k * (1 - X)) - 1) := by
  have hb : ∀ ϕ : ℝ, bounded ab Ts Tl T ϕ = ϕ := by
    rcases h with rfl | h
    · simp [bounded]
    · exact bounded_of_mem h ab
  simp only [assimilation_eq, hb, assimX, assimK_eq]

theorem assimilation_formula_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a ∧
    ∃ (ab : Bool) (T : ℝ), ab = false ∨ T ∈ Icc Ts Tl :=
  ⟨973.15, 1173.15, 0.005, ⟨by norm_num, by norm_num⟩, true, 1000, .inr (by norm_num)⟩

/-- "ϕ = 0 at T_s", the value used below it, "for any a > 0". -/
theorem assimilation_at_solidus {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) :
    assimilation ab Ts Tl a Ts = 0 := by
  have hs := hv.1
  simp only [assimilation, bounded_of_mem ⟨le_rfl, hs.le⟩, sub_self, zero_div, Scalar.le_real]
  norm_num

theorem assimilation_at_solidus_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- "ϕ = 1 at T_l", the value used above it, "for any a > 0". -/
theorem assimilation_at_liquidus {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) :
    assimilation ab Ts Tl a Tl = 1 := by
  have hs := hv.1
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  simp only [assimilation, bounded_of_mem ⟨hs.le, le_rfl⟩, div_self hd, Scalar.le_real]
  norm_num

theorem assimilation_at_liquidus_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- "ϕ = 1/2 at X = 1/2", halfway between solidus and liquidus, for any `a > 0`. -/
theorem assimilation_at_midpoint {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) :
    assimilation ab Ts Tl a ((Ts + Tl) / 2) = 1 / 2 := by
  obtain ⟨hs, ha⟩ := hv
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  simp only [assimilation_eq]
  rw [bounded_of_mem ⟨by linarith, by linarith⟩,
    show ((Ts + Tl) / 2 - Ts) / (Tl - Ts) = 1 / 2 by field_simp; ring, assimX_half ha]

theorem assimilation_at_midpoint_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- "The choice of k gives ϕ(1 - X) = 1 - ϕ(X)": reflecting `T` about the middle of
`[T_s, T_l]` exchanges melt and solid, also outside it and for either value of
`apply_bounds`. -/
theorem assimilation_symm {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) (T : ℝ) :
    assimilation ab Ts Tl a (Ts + Tl - T) = 1 - assimilation ab Ts Tl a T := by
  obtain ⟨hs, ha⟩ := hv
  have hd : Tl - Ts ≠ 0 := (sub_pos.2 hs).ne'
  have hX : assimX a ((Ts + Tl - T - Ts) / (Tl - Ts)) = 1 - assimX a ((T - Ts) / (Tl - Ts)) := by
    rw [← assimX_symm ha]; congr 1; field_simp; ring
  simp only [assimilation_eq]
  cases ab
  · simpa [bounded] using hX
  rcases lt_or_ge T Ts with h | h
  · simp [bounded, h, not_lt.2 (h.trans hs).le, show Tl < Ts + Tl - T by linarith]
  rcases lt_or_ge Tl T with h' | h'
  · simp [bounded, h', show Ts + Tl - T < Ts by linarith,
      show ¬ Tl < Ts + Tl - T by linarith]
  rw [bounded_of_mem ⟨by linarith, by linarith⟩, bounded_of_mem ⟨h, h'⟩, hX]

theorem assimilation_symm_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- "with ϕ continuous [...] for any a > 0": at `X = 1/2`, where the branches meet, and at the
solidus and liquidus. -/
theorem assimilation_continuous {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) :
    Continuous (assimilation ab Ts Tl a) := by
  obtain ⟨hs, ha⟩ := hv
  have : Continuous (assimX a) :=
    continuous_iff_continuousAt.2 fun X => (assimX_hasDerivAt ha X).continuousAt
  cases ab
  · simp only [assimilation_eq, bounded, Bool.false_eq_true, ↓reduceIte]; fun_prop
  rw [assimilation_eq_clamp hs]
  fun_prop

theorem assimilation_continuous_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

private theorem assimilation_dϕdT_eq {ab : Bool} (h : ∀ d, boundedD ab Ts Tl T d = d) (a : ℝ) :
    assimilation_dϕdT ab Ts Tl a T = assimK a * a * Real.exp (assimK a *
      min ((T - Ts) / (Tl - Ts)) (1 - (T - Ts) / (Tl - Ts))) / (Tl - Ts) := by
  simp only [assimilation_dϕdT, h, Scalar.exp_real, Scalar.lt_real,
    decide_eq_true_eq]
  congr 4
  split_ifs with h
  · rw [min_eq_right h.le]
  · rw [min_eq_left (not_lt.1 h)]

/-- "dϕ/dT continuous between T_s and T_l, for any a > 0", in particular at `X = 1/2`, where the
branches of `ϕ` meet. -/
theorem assimilation_dϕdT_continuousOn {a : ℝ} (_hv : ValidAssimilation Ts Tl a) (ab : Bool) :
    ContinuousOn (assimilation_dϕdT ab Ts Tl a) (Icc Ts Tl) := by
  refine ContinuousOn.congr (f := fun T => assimK a * a * Real.exp (assimK a *
    min ((T - Ts) / (Tl - Ts)) (1 - (T - Ts) / (Tl - Ts))) / (Tl - Ts)) (by fun_prop) ?_
  intro T hT
  exact assimilation_dϕdT_eq (boundedD_of_mem hT ab) a

theorem assimilation_dϕdT_continuousOn_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- "With `apply_bounds = true` (the default) [...] `compute_dϕdT` is 0 outside
[T_s, T_l] and jumps to k a / (T_l - T_s) at both ends." The jump is positive. -/
theorem assimilation_dϕdT_jumps {a : ℝ} (hv : ValidAssimilation Ts Tl a) :
    (∀ T ∉ Icc Ts Tl, assimilation_dϕdT true Ts Tl a T = 0) ∧
      assimilation_dϕdT true Ts Tl a Ts = assimK a * a / (Tl - Ts) ∧
      assimilation_dϕdT true Ts Tl a Tl = assimK a * a / (Tl - Ts) ∧
      0 < assimK a * a / (Tl - Ts) := by
  obtain ⟨hs, ha⟩ := hv
  have hd := sub_pos.2 hs
  have hk := assimK_pos ha
  refine ⟨fun T hT => ?_, ?_, ?_, by positivity⟩
  · have : Tl < T ∨ T < Ts := by
      by_contra h
      push Not at h
      exact hT ⟨h.2, h.1⟩
    simp [assimilation_dϕdT, boundedD, this]
  · rw [assimilation_dϕdT_eq (boundedD_of_mem ⟨le_rfl, hs.le⟩ true)]; simp
  · rw [assimilation_dϕdT_eq (boundedD_of_mem ⟨hs.le, le_rfl⟩ true), div_self hd.ne']; simp

theorem assimilation_dϕdT_jumps_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- Invariant: `compute_dϕdT` is the derivative of the law between solidus and liquidus, and with
`apply_bounds = false` at every temperature, including `X = 1/2`, where the branches meet. -/
theorem assimilation_hasDerivAt {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) (T : ℝ)
    (h : ab = false ∨ T ∈ Ioo Ts Tl) :
    HasDerivAt (assimilation ab Ts Tl a) (assimilation_dϕdT ab Ts Tl a T) T := by
  have ha := hv.2
  rw [assimilation_eq, assimilation_dϕdT_eq (boundedD_of_inactive h)]
  refine HasDerivAt.congr_of_eventuallyEq ?_ (bounded_eventuallyEq h _)
  have hd := (assimX_hasDerivAt ha ((T - Ts) / (Tl - Ts))).comp T
    (((hasDerivAt_id' T).sub_const Ts).div_const (Tl - Ts))
  rwa [mul_one_div] at hd

theorem assimilation_hasDerivAt_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a ∧
    ∃ (ab : Bool) (T : ℝ), ab = false ∨ T ∈ Ioo Ts Tl :=
  ⟨973.15, 1173.15, 0.005, ⟨by norm_num, by norm_num⟩, true, 1000, .inr (by norm_num)⟩

/-- Invariant: the melt fraction never decreases with temperature. -/
theorem assimilation_monotone {a : ℝ} (hv : ValidAssimilation Ts Tl a) (ab : Bool) :
    Monotone (assimilation ab Ts Tl a) := by
  obtain ⟨hs, ha⟩ := hv
  have hd := sub_pos.2 hs
  cases ab
  · intro x y hxy
    simp only [assimilation_eq, bounded, Bool.false_eq_true, ↓reduceIte]
    apply (assimX_strictMono ha).monotone
    gcongr
  rw [assimilation_eq_clamp hs]
  intro x y hxy
  apply (assimX_strictMono ha).monotone
  gcongr

theorem assimilation_monotone_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- Invariant: with `apply_bounds = true`, the default, the melt fraction is a fraction. -/
theorem assimilation_mem {a : ℝ} (hv : ValidAssimilation Ts Tl a) (T : ℝ) :
    0 ≤ assimilation true Ts Tl a T ∧ assimilation true Ts Tl a T ≤ 1 := by
  obtain ⟨hs, ha⟩ := hv
  have hd := sub_pos.2 hs
  rw [assimilation_eq_clamp hs]
  have hm := (assimX_strictMono ha).monotone
  refine ⟨?_, ?_⟩
  · rw [← assimX_zero a]; exact hm (div_nonneg (sub_nonneg.2 (le_max_left _ _)) hd.le)
  · rw [← assimX_one a]
    exact hm ((div_le_one hd).2 (sub_le_sub_right (max_le hs.le (min_le_right _ _)) _))

theorem assimilation_mem_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

/-- "With `apply_bounds = false` the two exponentials are used at every temperature: ϕ is negative
below T_s and exceeds 1 above T_l." -/
theorem assimilation_unbounded {a : ℝ} (hv : ValidAssimilation Ts Tl a) :
    (∀ T < Ts, assimilation false Ts Tl a T < 0) ∧ ∀ T > Tl, 1 < assimilation false Ts Tl a T := by
  obtain ⟨hs, ha⟩ := hv
  have hd := sub_pos.2 hs
  simp only [assimilation_eq, bounded, Bool.false_eq_true, ↓reduceIte]
  refine ⟨fun T hT => ?_, fun T hT => ?_⟩
  · rw [← assimX_zero a]
    exact assimX_strictMono ha (div_neg_of_neg_of_pos (sub_neg.2 hT) hd)
  · nth_rw 1 [← assimX_one a]
    exact assimX_strictMono ha ((one_lt_div hd).2 (sub_lt_sub_right hT _))

theorem assimilation_unbounded_witness : ∃ Ts Tl a : ℝ, ValidAssimilation Ts Tl a :=
  ⟨973.15, 1173.15, 0.005, by norm_num, by norm_num⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``bounded_laws_outside, id := "meltfraction-bounds-outside" },
  { thm := ``caricchi_mem, id := "meltfraction-caricchi-range" },
  { thm := ``caricchi_formula, id := "meltfraction-caricchi-formula" },
  { thm := ``caricchi_bounds_inactive, id := "meltfraction-caricchi-bounds-inactive" },
  { thm := ``caricchi_strictMono, id := "meltfraction-caricchi-increasing" },
  { thm := ``caricchi_strictAnti, id := "meltfraction-caricchi-decreasing" },
  { thm := ``caricchi_hasDerivAt, id := "meltfraction-caricchi-derivative" },
  { thm := ``smooth3_mem, id := "meltfraction-smooth3-range" },
  { thm := ``smooth3_bounds_inactive, id := "meltfraction-smooth3-bounds-inactive" },
  { thm := ``smooth3_cap_error, id := "meltfraction-smooth3-cap-error" },
  { thm := ``smooth3_hasDerivAt, id := "meltfraction-smooth3-derivative" },
  { thm := ``smooth3Basalt_monotone, id := "meltfraction-smooth3-basalt-increasing" },
  { thm := ``smooth3Rhyolite_monotone, id := "meltfraction-smooth3-rhyolite-increasing" },
  { thm := ``quadratic_mem, id := "meltfraction-quadratic-range" },
  { thm := ``quadratic_monotone, id := "meltfraction-quadratic-monotone" },
  { thm := ``quadratic_unbounded, id := "meltfraction-quadratic-unbounded" },
  { thm := ``quadratic_endpoints, id := "meltfraction-quadratic-endpoints" },
  { thm := ``quadratic_continuous, id := "meltfraction-quadratic-continuous" },
  { thm := ``quadratic_hasDerivAt, id := "meltfraction-quadratic-derivative" },
  { thm := ``poly4_hasDerivAt, id := "meltfraction-poly4-derivative" },
  { thm := ``poly4Default_jumps, id := "meltfraction-poly4-default-jumps" },
  { thm := ``poly5_hasDerivAt, id := "meltfraction-poly5-derivative" },
  { thm := ``poly5Default_decrease, id := "meltfraction-poly5-default-decrease" },
  { thm := ``assimilation_formula, id := "meltfraction-assimilation-formula" },
  { thm := ``assimilation_at_solidus, id := "meltfraction-assimilation-solidus" },
  { thm := ``assimilation_at_liquidus, id := "meltfraction-assimilation-liquidus" },
  { thm := ``assimilation_at_midpoint, id := "meltfraction-assimilation-midpoint" },
  { thm := ``assimilation_symm, id := "meltfraction-assimilation-symmetry" },
  { thm := ``assimilation_continuous, id := "meltfraction-assimilation-continuous" },
  { thm := ``assimilation_dϕdT_continuousOn,
    id := "meltfraction-assimilation-derivative-continuous" },
  { thm := ``assimilation_dϕdT_jumps, id := "meltfraction-assimilation-derivative-jumps" },
  { thm := ``assimilation_hasDerivAt, id := "meltfraction-assimilation-derivative" },
  { thm := ``assimilation_monotone, id := "meltfraction-assimilation-monotone" },
  { thm := ``assimilation_mem, id := "meltfraction-assimilation-range" },
  { thm := ``assimilation_unbounded, id := "meltfraction-assimilation-unbounded" }]

end GeoParamsSpec.MeltFraction

end
