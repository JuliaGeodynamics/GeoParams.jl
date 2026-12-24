module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Algebra.BigOperators.Field
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Slope
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
public import Mathlib.Topology.Order.IntermediateValue

/-!
# Equations of state

Specification of `IdealGas_Density`, `RedlichKwong_Density`, `HalbachChatterjee_Density` and
`Melt_DensityX` in `src/Density/Density.jl`.

The constructors reject the parameters outside `ValidScales`, `0 < Rs` and `ValidOxides` with an
`ArgumentError`. They also reject parameters that are not finite; real numbers have none of these.

Where Julia returns `NaN` for a pressure or temperature outside the domain of a gas law, or for a
negative water content of `Melt_DensityX`, the definitions return `0 / 0`: that is `NaN` in `Float`
and a meaningless `0` in `ℝ`, so every theorem about these laws assumes a state inside the domain.
-/

@[expose] public section

namespace GeoParamsSpec.EquationOfState

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- `IdealGas_Density(; Rs)` -/
def idealGas (Rs P T : α) : α := P / (Rs * T)

/-- `RedlichKwong_Density(; coeffs = (a1, a2, a3), T0, Tref, Pref, ρref)` -/
def redlichKwong (a1 a2 a3 T0 Tref Pref ρref P T : α) : α :=
  let τ := (T - T0) / Tref
  let ω := P / Pref
  if lt 0 τ && lt 0 ω then
    (a1 * rpow τ (-(381 / 1000)) + a2 * rpow ω (-(1135 / 1000)) +
      a3 * rpow τ (-(411 / 1000)) * rpow ω (33 / 1000)) * ρref
  else 0 / 0

/-- `clamp(x, -1, 1)` -/
def clamp1 (x : α) : α := if lt 1 x then 1 else if lt x (-1) then -1 else x

/-- `largest_cubic_root(c, d)`: the largest real root of `Z³ - Z² + c Z - d`. -/
def largestCubicRoot (c d : α) : α :=
  let s := c - 1 / 3
  let q := c / 3 - d - 2 / 27
  let Δ := q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3)
  let t :=
    if lt 0 Δ then
      let h := -q / 2
      let u := cbrt (h + if lt h 0 then -sqrt Δ else sqrt Δ)
      u - s / (3 * u)
    else if isZero s then 0
    else
      let r := sqrt (-s / 3)
      2 * r * cos (acos (clamp1 (-q / (2 * (r * r * r)))) / 3)
  t + 1 / 3

/-- The partial derivative that `largest_cubic_root(c, d)` returns for dual numbers with values
`c`, `d` and partials `c'`, `d'`. -/
def largestCubicRootD (c d c' d' : α) : α :=
  let Z := largestCubicRoot c d
  (d' - Z * c') / (3 * (Z * Z) - 2 * Z + c)

/-- `a(T)` of `HalbachChatterjee_Density`, with `θ` in K. -/
def hcAttraction (θ : α) : α := 161600000 - 49890 * θ - 7358000000 / θ

/-- `b(P)` of `HalbachChatterjee_Density`, with `p` in bar. -/
def hcCovolume (p : α) : α :=
  (1 + p * (34505 / 100000000 + p * (3898 / 1000000000000 - 27756 / 10000000000000000000 * p))) /
    (63944 / 1000000 + p * (23776 / 1000000000 + 45717 / 100000000000000 * p))

/-- The gas constant `R` of `HalbachChatterjee_Density`, in cm³ bar/(mol K). -/
def hcR : α := 83143 / 1000

/-- The molar mass `M` of `HalbachChatterjee_Density`, in g/mol. -/
def hcM : α := 180153 / 10000

/-- `A = aP/(R²T^{2.5})` of `HalbachChatterjee_Density` -/
def hcA (θ p : α) : α := hcAttraction θ * p / (hcR * hcR * (θ * θ) * sqrt θ)

/-- `B = bP/(RT)` of `HalbachChatterjee_Density` -/
def hcB (θ p : α) : α := hcCovolume p * p / (hcR * θ)

/-- The compressibility `Z` of `HalbachChatterjee_Density` -/
def hcZ (θ p : α) : α :=
  let A := hcA θ p
  let B := hcB θ p
  largestCubicRoot (A - B - B * B) (A * B)

/-- `HalbachChatterjee_Density(; Tref, Pref, ρref)` -/
def halbachChatterjee (Tref Pref ρref P T : α) : α :=
  let θ := T / Tref
  let p := P / Pref
  if lt 0 θ && lt 0 p then ρref * (hcM * p / (hcZ θ p * hcR * θ)) else 0 / 0

/-- `sum(x)` of a 9-element tuple, one entry per oxide. -/
def sum9 (x : Fin 9 → α) : α := x 0 + x 1 + x 2 + x 3 + x 4 + x 5 + x 6 + x 7 + x 8

/-- `norm_MP` of `compute_XMW_norm_MP(w, MW)`: the mole fractions of the oxides. -/
def moleFraction (w MW : Fin 9 → α) (i : Fin 9) : α :=
  let part := fun i => w i / sum9 w * 100 / MW i
  part i / sum9 part

/-- `sum_XMW` of `compute_XMW_norm_MP(w, MW)`: the mean molar mass. -/
def meanMolarMass (w MW : Fin 9 → α) : α := sum9 fun i => moleFraction w MW i * MW i

/-- The oxide data of `Melt_DensityX`. -/
structure Oxides (α : Type) where
  MW : Fin 9 → α
  MV : Fin 9 → α
  dVdT : Fin 9 → α
  dVdP : Fin 9 → α
  Tref : Fin 9 → α
  P0 : α

/-- Partial molar volume of oxide `i` in `Melt_DensityX`. -/
def Oxides.volume (o : Oxides α) (P T : α) (i : Fin 9) : α :=
  o.MV i + o.dVdT i * (T - o.Tref i) + o.dVdP i * (P - o.P0)

/-- `sum_XMW / sum_Vliq` for the oxide contents `w`. -/
def meltDensity (o : Oxides α) (w : Fin 9 → α) (P T : α) : α :=
  meanMolarMass w o.MW / sum9 fun i => o.volume P T i * moleFraction w o.MW i

/-- `(oxd_wt[1:8]..., 100 * mH2O)` -/
def withWater (w : Fin 9 → α) (mH2O : α) (i : Fin 9) : α := if i = 8 then 100 * mH2O else w i

/-- `Melt_DensityX(; oxd_wt = w, ...)(; P, T, mH2O)` -/
def melt (o : Oxides α) (w : Fin 9 → α) (P T mH2O : α) : α :=
  if lt mH2O 0 then 0 / 0
  else if isZero (mH2O - w 8 / 100) then meltDensity o w P T
  else meltDensity o (withWater w mH2O) P T

/-- `Melt_DensityX(; oxd_wt = w, ...)(; P, T)`, with the default `mH2O = oxd_wt[9] / 100`. -/
def meltDefaultWater (o : Oxides α) (w : Fin 9 → α) (P T : α) : α := melt o w P T (w 8 / 100)

/-- The oxide data that `Melt_DensityX` uses by default. -/
def defaultOxides : Oxides α where
  MW := ![600855 / 10000000, 7988 / 100000, 10196 / 100000, 7185 / 100000, 403 / 10000,
    5608 / 100000, 6198 / 100000, 942 / 10000, 1802 / 100000]
  MV := ![2686 / 100000000, 2832 / 100000000, 3742 / 100000000, 1268 / 100000000,
    1202 / 100000000, 1690 / 100000000, 2965 / 100000000, 4728 / 100000000, 2290 / 100000000]
  dVdT := ![0, 724 / 100000000000, 262 / 100000000000, 369 / 100000000000, 327 / 100000000000,
    374 / 100000000000, 768 / 100000000000, 1208 / 100000000000, 950 / 100000000000]
  dVdP := ![-(189 / 100000000000000000), -(231 / 100000000000000000),
    -(226 / 100000000000000000), -(45 / 100000000000000000), 27 / 100000000000000000,
    34 / 100000000000000000, -(240 / 100000000000000000), -(675 / 100000000000000000),
    -(320 / 100000000000000000)]
  Tref := ![177315 / 100, 177315 / 100, 177315 / 100, 172315 / 100, 177315 / 100, 177315 / 100,
    177315 / 100, 177315 / 100, 127315 / 100]
  P0 := 100000

/-- The composition that `Melt_DensityX` uses by default, a hydrous N-MORB. -/
def defaultComposition : Fin 9 → α :=
  ![5042 / 100, 153 / 100, 1513 / 100, 981 / 100, 776 / 100, 1135 / 100, 283 / 100, 14 / 100, 1]

end Generic

/-! ## Theorems over ℝ -/

section Real

open Filter Topology Set

/-- `RedlichKwong_Density` and `HalbachChatterjee_Density` accept these reference scales. -/
abbrev ValidScales (Tref Pref ρref : ℝ) : Prop := 0 < Tref ∧ 0 < Pref ∧ 0 < ρref

/-- `Melt_DensityX` accepts these oxide contents, molar weights and partial molar volumes. -/
abbrev ValidOxides (w : Fin 9 → ℝ) (o : Oxides ℝ) : Prop :=
  (∀ i, 0 ≤ w i) ∧ 0 < sum9 w ∧ (∀ i, 0 < o.MW i) ∧ ∀ i, 0 < o.MV i

/-! ### The cubic -/

/-- The cubic of the `HalbachChatterjee_Density` docstring, with `c = A - B - B²`, `d = AB`. -/
def cubic (c d Z : ℝ) : ℝ := Z ^ 3 - Z ^ 2 + c * Z - d

private theorem cubic_shift (c d t : ℝ) :
    cubic c d (t + 1 / 3) = t ^ 3 + (c - 1 / 3) * t + (c / 3 - d - 2 / 27) := by
  simp only [cubic]; ring

/-- One real root: the Cardano branch solves the depressed cubic and every root equals it. -/
private theorem cardano {s q : ℝ} (h : 0 < q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3)) {u : ℝ}
    (hu : u ^ 3 = -q / 2 + if -q / 2 < 0 then -√(q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3))
      else √(q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3))) :
    (u - s / (3 * u)) ^ 3 + s * (u - s / (3 * u)) + q = 0 ∧
      ∀ x, x ^ 3 + s * x + q = 0 → x = u - s / (3 * u) := by
  set D := q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3) with hD
  have hr := Real.sq_sqrt h.le
  have hr0 := Real.sqrt_pos.2 h
  set r := √D
  have hu0 : u ≠ 0 := by
    rintro rfl
    split_ifs at hu with hq <;> nlinarith
  have hq : (u ^ 3 + q / 2) ^ 2 = D := by
    rw [hu, ← hr]; split_ifs <;> ring
  have hq' : u ^ 6 + q * u ^ 3 = (s / 3) ^ 3 := by rw [hD] at hq; linarith [hq]
  have hroot : (u - s / (3 * u)) ^ 3 + s * (u - s / (3 * u)) + q = 0 := by
    field_simp
    linear_combination 27 * hq'
  refine ⟨hroot, fun x hx => ?_⟩
  set t := u - s / (3 * u) with ht
  by_contra hne
  have hfac : x ^ 2 + x * t + t ^ 2 + s = 0 := by
    have : (x - t) * (x ^ 2 + x * t + t ^ 2 + s) = 0 := by linear_combination hx - hroot
    exact (mul_eq_zero.1 this).resolve_left (sub_ne_zero.2 hne)
  -- the discriminant of the remaining quadratic has the opposite sign of `D`
  have h1 : 4 * s = -(3 * t ^ 2 + (2 * x + t) ^ 2) := by linear_combination 4 * hfac
  have h2 : q = -(t ^ 3 + s * t) := by linear_combination hroot
  have h3 : 108 * D = -((2 * x + t) ^ 2 * (9 * t ^ 2 - (2 * x + t) ^ 2) ^ 2) / 16 := by
    rw [hD, h2]
    have hs : s = -(3 * t ^ 2 + (2 * x + t) ^ 2) / 4 := by linarith
    rw [hs]; ring
  have : 0 ≤ (2 * x + t) ^ 2 * (9 * t ^ 2 - (2 * x + t) ^ 2) ^ 2 := by positivity
  linarith

/-- Three real roots, counted with multiplicity: the trigonometric branch gives the largest. -/
private theorem trigonometric {s q : ℝ} (h : q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3) ≤ 0)
    (hs : s ≠ 0) :
    let r := √(-s / 3)
    let t := 2 * r * Real.cos (Real.arccos (clamp1 (-q / (2 * (r * r * r)))) / 3)
    t ^ 3 + s * t + q = 0 ∧ ∀ x, x ^ 3 + s * x + q = 0 → x ≤ t := by
  intro r t
  have hs' : s < 0 := by
    by_contra hn
    have : 0 < s := lt_of_le_of_ne (not_lt.1 hn) hs.symm
    have : 0 < s / 3 * (s / 3) * (s / 3) := by positivity
    nlinarith [mul_self_nonneg (q / 2)]
  have hr : 0 < r := Real.sqrt_pos.2 (by linarith)
  have hr2 : r ^ 2 = -s / 3 := Real.sq_sqrt (by linarith)
  have hsr : s = -3 * r ^ 2 := by linarith
  have hq : (q / 2) ^ 2 ≤ (r ^ 3) ^ 2 := by
    rw [hsr] at h; nlinarith [h]
  have hq' := abs_le.1 (abs_le_of_sq_le_sq hq (by positivity))
  have hy1 : -1 ≤ -q / (2 * (r * r * r)) := by
    rw [le_div_iff₀ (by positivity)]; nlinarith [hq'.2]
  have hy2 : -q / (2 * (r * r * r)) ≤ 1 := by
    rw [div_le_iff₀ (by positivity)]; nlinarith [hq'.1]
  have hc : clamp1 (-q / (2 * (r * r * r))) = -q / (2 * (r * r * r)) := by
    simp [clamp1, not_lt.2 hy1, not_lt.2 hy2]
  set φ := Real.arccos (-q / (2 * (r * r * r))) / 3 with hφ
  have ht : t = 2 * r * Real.cos φ := by simp only [t, hc, hφ]
  have h3 : 4 * Real.cos φ ^ 3 - 3 * Real.cos φ = -q / (2 * (r * r * r)) := by
    rw [← Real.cos_three_mul, hφ, mul_div_cancel₀ _ (by norm_num : (3 : ℝ) ≠ 0),
      Real.cos_arccos hy1 hy2]
  have hroot : t ^ 3 + s * t + q = 0 := by
    have : 2 * (r * r * r) * (4 * Real.cos φ ^ 3 - 3 * Real.cos φ) = -q := by
      rw [h3]; field_simp
    rw [ht, hsr]; linear_combination this
  refine ⟨hroot, fun x hx => ?_⟩
  have hcos : 1 / 2 ≤ Real.cos φ := by
    rw [← Real.cos_pi_div_three]
    apply Real.cos_le_cos_of_nonneg_of_le_pi
    · have := Real.arccos_nonneg (-q / (2 * (r * r * r))); positivity
    · linarith [Real.pi_pos]
    · have := Real.arccos_le_pi (-q / (2 * (r * r * r))); rw [hφ]; linarith
  have htr : r ≤ t := by rw [ht]; nlinarith
  by_contra hlt
  have hlt := not_le.1 hlt
  have : (x - t) * (x ^ 2 + x * t + t ^ 2 + s) = 0 := by linear_combination hx - hroot
  have := (mul_eq_zero.1 this).resolve_left (sub_pos.2 hlt).ne'
  nlinarith

private theorem largestCubicRoot_spec (c d : ℝ) :
    cubic c d (largestCubicRoot c d) = 0 ∧
      ∀ Z, cubic c d Z = 0 → Z ≤ largestCubicRoot c d := by
  suffices h : ∃ t : ℝ, largestCubicRoot c d = t + 1 / 3 ∧
      t ^ 3 + (c - 1 / 3) * t + (c / 3 - d - 2 / 27) = 0 ∧
      ∀ x, x ^ 3 + (c - 1 / 3) * x + (c / 3 - d - 2 / 27) = 0 → x ≤ t by
    obtain ⟨t, ht, h0, hmax⟩ := h
    rw [ht]
    refine ⟨by rw [cubic_shift]; exact h0, fun Z hZ => ?_⟩
    have := hmax (Z - 1 / 3) (by rw [← cubic_shift]; simpa using hZ)
    linarith
  refine ⟨_, rfl, ?_⟩
  simp only [Scalar.lt_real, Scalar.isZero_real, decide_eq_true_eq, Scalar.sqrt_real,
    Scalar.cos_real, Scalar.acos_real]
  set s := c - 1 / 3
  set q := c / 3 - d - 2 / 27
  split_ifs with h1 h2 h3
  · have := cardano h1 (u := cbrt (-q / 2 + -√(q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3))))
      (by rw [Scalar.cbrt_real_pow, ite_eq_left h2])
    exact ⟨this.1, fun x hx => (this.2 x hx).le⟩
  · have := cardano h1 (u := cbrt (-q / 2 + √(q / 2 * (q / 2) + s / 3 * (s / 3) * (s / 3))))
      (by rw [Scalar.cbrt_real_pow, ite_eq_right h2])
    exact ⟨this.1, fun x hx => (this.2 x hx).le⟩
  · have hq : q = 0 := by
      rw [h3] at h1
      nlinarith [mul_self_nonneg (q / 2)]
    rw [h3, hq]
    refine ⟨by norm_num, fun x hx => ?_⟩
    have : x ^ 3 = 0 := by linarith
    exact (pow_eq_zero_iff three_ne_zero).1 this |>.le
  · exact trigonometric (not_lt.1 h1) h3

/-- The docstring of `HalbachChatterjee_Density`: "The equation is solved in closed form as the
cubic Z³ - Z² + (A - B - B²) Z - A B = 0". The returned value is a root in the Cardano branch, at
the triple root and in the trigonometric branch, for all coefficients. -/
theorem largestCubicRoot_root (c d : ℝ) :
    largestCubicRoot c d ^ 3 - largestCubicRoot c d ^ 2 + c * largestCubicRoot c d - d = 0 :=
  (largestCubicRoot_spec c d).1

/-- "The largest root is taken": no real root of the cubic exceeds the returned one. -/
theorem largestCubicRoot_largest (c d Z : ℝ) (hZ : Z ^ 3 - Z ^ 2 + c * Z - d = 0) :
    Z ≤ largestCubicRoot c d := (largestCubicRoot_spec c d).2 Z hZ

theorem largestCubicRoot_largest_witness : ∃ c d Z : ℝ, Z ^ 3 - Z ^ 2 + c * Z - d = 0 :=
  ⟨0, 0, 1, by norm_num⟩

/-- The cubic is positive for large `Z`. -/
private theorem cubic_pos_of_large {c d C D z : ℝ} (hc : |c| ≤ C) (hd : |d| ≤ D)
    (hz : 2 + C + D ≤ z) : 0 < cubic c d z := by
  have hc' := abs_le.1 hc
  have hd' := abs_le.1 hd
  have hC : 0 ≤ C := (abs_nonneg c).trans hc
  have hD : 0 ≤ D := (abs_nonneg d).trans hd
  have h1 : 1 + D ≤ z * (z - 1) + c := by nlinarith
  have h2 : 1 + D ≤ z * (z * (z - 1) + c) := by nlinarith
  simp only [cubic]; nlinarith

private theorem cubic_continuous (c d : ℝ) : Continuous (cubic c d) := by
  unfold cubic; fun_prop

/-- Where the cubic is not positive, a root lies at or above. -/
private theorem le_largestCubicRoot {c d z : ℝ} (h : cubic c d z ≤ 0) :
    z ≤ largestCubicRoot c d := by
  set y := max z (2 + |c| + |d|)
  have hy : 0 ≤ cubic c d y := (cubic_pos_of_large le_rfl le_rfl (le_max_right _ _)).le
  obtain ⟨x, hx, hx0⟩ := intermediate_value_Icc (le_max_left z (2 + |c| + |d|))
    (cubic_continuous c d).continuousOn ⟨h, hy⟩
  exact hx.1.trans ((largestCubicRoot_spec c d).2 x hx0)

private theorem largestCubicRoot_lt {c d z : ℝ} (h : ∀ x, z ≤ x → 0 < cubic c d x) :
    largestCubicRoot c d < z := by
  by_contra hn
  exact (h _ (not_lt.1 hn)).ne' (largestCubicRoot_spec c d).1

private theorem cubic_pos_of_gt {c d z : ℝ} (h : largestCubicRoot c d < z) :
    0 < cubic c d z := by
  by_contra hn
  exact (le_largestCubicRoot (not_lt.1 hn)).not_gt h

/-- At a simple root the slope of the cubic is positive. -/
private theorem slope_pos {c d : ℝ}
    (h : 3 * largestCubicRoot c d ^ 2 - 2 * largestCubicRoot c d + c ≠ 0) :
    0 < 3 * largestCubicRoot c d ^ 2 - 2 * largestCubicRoot c d + c := by
  set Z := largestCubicRoot c d
  refine lt_of_le_of_ne ?_ h.symm
  by_contra hn
  have hn := not_le.1 hn
  set m := 3 * Z ^ 2 - 2 * Z + c
  have hm : 0 < -m := neg_pos.2 hn
  -- a small step to the right of `Z` would make the cubic negative
  obtain ⟨t, ht0, ht⟩ : ∃ t : ℝ, 0 < t ∧ t * (t + |3 * Z - 1|) < -m := by
    refine ⟨min 1 (-m / (2 * (1 + |3 * Z - 1|))), by positivity, ?_⟩
    set k := |3 * Z - 1|
    have hk : 0 ≤ k := abs_nonneg _
    set t := min 1 (-m / (2 * (1 + k)))
    have h1 : t ≤ 1 := min_le_left _ _
    have h2 : t ≤ -m / (2 * (1 + k)) := min_le_right _ _
    have h0 : 0 < t := by positivity
    rw [le_div_iff₀ (by positivity)] at h2
    nlinarith
  have hp : 0 < cubic c d (Z + t) := cubic_pos_of_gt (by linarith)
  have h0 : cubic c d Z = 0 := (largestCubicRoot_spec c d).1
  have : cubic c d (Z + t) = cubic c d Z + t * (m + t * (t + (3 * Z - 1))) := by
    simp only [cubic, m]; ring
  rw [this, h0, zero_add] at hp
  have := (mul_pos_iff_of_pos_left ht0).1 hp
  nlinarith [le_abs_self (3 * Z - 1)]

/-- The largest root is continuous where it is simple. -/
private theorem largestCubicRoot_tendsto {c d : ℝ → ℝ} {x : ℝ} (hc : ContinuousAt c x)
    (hd : ContinuousAt d x)
    (h : 3 * largestCubicRoot (c x) (d x) ^ 2 - 2 * largestCubicRoot (c x) (d x) + c x ≠ 0) :
    ContinuousAt (fun y => largestCubicRoot (c y) (d y)) x := by
  have hm := slope_pos h
  set Z := largestCubicRoot (c x) (d x) with hZ
  have hcont : ∀ z, ContinuousAt (fun y => cubic (c y) (d y) z) x := fun z => by
    unfold cubic; fun_prop
  refine tendsto_order.2 ⟨fun l hl => ?_, fun u hu => ?_⟩
  · -- the cubic is negative just below `Z`
    obtain ⟨z, hlz, hz⟩ : ∃ z, l < z ∧ cubic (c x) (d x) z < 0 := by
      have hder : HasDerivAt (cubic (c x) (d x)) (3 * Z ^ 2 - 2 * Z + c x) Z := by
        unfold cubic
        convert (((hasDerivAt_pow 3 Z).sub (hasDerivAt_pow 2 Z)).add
          ((hasDerivAt_id' Z).const_mul (c x))).sub_const (d x) using 1
        norm_num
      have h0 : cubic (c x) (d x) Z = 0 := (largestCubicRoot_spec _ _).1
      have hs := (hasDerivAt_iff_tendsto_slope.1 hder).eventually (lt_mem_nhds hm)
      have hs' := hs.filter_mono (nhdsWithin_mono Z (fun y (hy : y ∈ Iio Z) => ne_of_lt hy))
      obtain ⟨z, hz, hz'⟩ := (hs'.and (Ioo_mem_nhdsLT hl)).exists
      refine ⟨z, hz'.1, ?_⟩
      rw [slope_def_field, h0, sub_zero] at hz
      by_contra hn
      exact (div_nonpos_of_nonneg_of_nonpos (not_lt.1 hn) (sub_neg.2 hz'.2).le).not_gt hz
    filter_upwards [(hcont z).eventually (gt_mem_nhds hz)] with y hy
    exact hlz.trans_le (le_largestCubicRoot hy.le)
  · -- the cubic stays positive on `[u, ∞)`
    set K := 2 + (|c x| + 1) + (|d x| + 1)
    have hK : ∀ᶠ y in 𝓝 x, ∀ z ∈ Icc u K, 0 < cubic (c y) (d y) z := by
      refine isCompact_Icc.eventually_forall_of_forall_eventually fun z hz => ?_
      have : ContinuousAt (fun p : ℝ × ℝ => cubic (c p.1) (d p.1) p.2) (x, z) := by
        have h1 : ContinuousAt (fun p : ℝ × ℝ => c p.1) (x, z) :=
          ContinuousAt.comp (f := Prod.fst) hc continuousAt_fst
        have h2 : ContinuousAt (fun p : ℝ × ℝ => d p.1) (x, z) :=
          ContinuousAt.comp (f := Prod.fst) hd continuousAt_fst
        unfold cubic; fun_prop
      exact this.eventually (lt_mem_nhds (cubic_pos_of_gt (hu.trans_le hz.1)))
    filter_upwards [hK, hc.abs.eventually (gt_mem_nhds (lt_add_one |c x|)),
      hd.abs.eventually (gt_mem_nhds (lt_add_one |d x|))] with y h1 h2 h3
    refine largestCubicRoot_lt fun z hz => ?_
    rcases le_total z K with hzK | hzK
    · exact h1 z ⟨hz, hzK⟩
    · exact cubic_pos_of_large h2.le h3.le hzK

/-- Invariant: for coefficients that depend on pressure or temperature, the partial returned for
dual numbers is the derivative of the root, wherever the root is simple. The derivative is infinite
at a double root, where the density of `HalbachChatterjee_Density` jumps. -/
theorem largestCubicRoot_hasDerivAt {c d : ℝ → ℝ} {c' d' x : ℝ} (hc : HasDerivAt c c' x)
    (hd : HasDerivAt d d' x)
    (h : 3 * largestCubicRoot (c x) (d x) ^ 2 - 2 * largestCubicRoot (c x) (d x) + c x ≠ 0) :
    HasDerivAt (fun y => largestCubicRoot (c y) (d y)) (largestCubicRootD (c x) (d x) c' d') x := by
  have hcont := largestCubicRoot_tendsto hc.continuousAt hd.continuousAt h
  set Z := fun y => largestCubicRoot (c y) (d y) with hZ
  have h0 : ∀ y, Z y ^ 3 - Z y ^ 2 + c y * Z y - d y = 0 := fun y =>
    (largestCubicRoot_spec _ _).1
  set Q := fun y => Z y ^ 2 + Z y * Z x + Z x ^ 2 - (Z y + Z x) + c x with hQ
  have hQt : Tendsto Q (𝓝[≠] x) (𝓝 (3 * Z x ^ 2 - 2 * Z x + c x)) := by
    have hz : Tendsto Z (𝓝[≠] x) (𝓝 (Z x)) := hcont.tendsto.mono_left nhdsWithin_le_nhds
    have := ((((hz.pow 2).add (hz.mul_const (Z x))).add_const (Z x ^ 2)).sub
      (hz.add_const (Z x))).add_const (c x)
    convert this using 2
    ring
  rw [hasDerivAt_iff_tendsto_slope] at hc hd ⊢
  have hz : Tendsto Z (𝓝[≠] x) (𝓝 (Z x)) := hcont.tendsto.mono_left nhdsWithin_le_nhds
  have hlim : Tendsto (fun y => (slope d x y - Z y * slope c x y) / Q y) (𝓝[≠] x)
      (𝓝 ((d' - Z x * c') / (3 * Z x ^ 2 - 2 * Z x + c x))) := (hd.sub (hz.mul hc)).div hQt h
  have hD : largestCubicRootD (c x) (d x) c' d' =
      (d' - Z x * c') / (3 * Z x ^ 2 - 2 * Z x + c x) := by
    simp only [largestCubicRootD, hZ, pow_two]
  rw [hD]
  refine hlim.congr' ?_
  filter_upwards [hQt.eventually_ne h, self_mem_nhdsWithin] with y hy hyx
  have hyx' : y - x ≠ 0 := sub_ne_zero.2 hyx
  simp only [slope_def_field]
  rw [div_eq_iff hy]
  field_simp
  simp only [hQ]
  linear_combination h0 x - h0 y

theorem largestCubicRoot_hasDerivAt_witness : ∃ (c d : ℝ → ℝ) (c' d' x : ℝ),
    HasDerivAt c c' x ∧ HasDerivAt d d' x ∧
      3 * largestCubicRoot (c x) (d x) ^ 2 - 2 * largestCubicRoot (c x) (d x) + c x ≠ 0 := by
  refine ⟨fun _ => 1, fun _ => 1, 0, 0, 0, hasDerivAt_const _ _, hasDerivAt_const _ _, ?_⟩
  nlinarith [sq_nonneg (3 * largestCubicRoot (1 : ℝ) 1 - 1)]

/-! ### `HalbachChatterjee_Density` -/

private theorem hcR_real : (hcR : ℝ) = 83.143 := by norm_num [hcR]

private theorem hcM_real : (hcM : ℝ) = 18.0153 := by norm_num [hcM]

/-- `b(P)` is positive up to 140 GPa, far above the 5 GPa of the fitted data. -/
private theorem hcCovolume_pos {p : ℝ} (hp : 0 < p) (hp' : p ≤ 1400000) : 0 < hcCovolume p := by
  have h : (0 : ℝ) ≤ 3898 / 1000000000000 - 27756 / 10000000000000000000 * p := by
    linarith
  simp only [hcCovolume]
  positivity

private theorem hcB_lt_hcZ {θ p : ℝ} (hθ : 0 < θ) (hp : 0 < p) (hp' : p ≤ 1400000) :
    0 < hcB θ p ∧ hcB θ p < hcZ θ p := by
  have hB : 0 < hcB θ p := by
    have := hcCovolume_pos hp hp'
    simp only [hcB, hcR_real]; positivity
  have h : cubic (hcA θ p - hcB θ p - hcB θ p * hcB θ p) (hcA θ p * hcB θ p) (hcB θ p) < 0 := by
    have : 0 < hcB θ p ^ 2 := by positivity
    simp only [cubic]; nlinarith
  refine ⟨hB, lt_of_le_of_ne (le_largestCubicRoot h.le) fun he => ?_⟩
  have h0 := (largestCubicRoot_spec (hcA θ p - hcB θ p - hcB θ p * hcB θ p)
    (hcA θ p * hcB θ p)).1
  rw [hcZ] at he
  rw [← he] at h0
  exact h.ne h0

private theorem halbachChatterjee_eq {Tref Pref ρref P T : ℝ} (hv : ValidScales Tref Pref ρref)
    (hP : 0 < P) (hT : 0 < T) : halbachChatterjee Tref Pref ρref P T =
      ρref * (hcM * (P / Pref) / (hcZ (T / Tref) (P / Pref) * hcR * (T / Tref))) := by
  obtain ⟨h1, h2, -⟩ := hv
  simp [halbachChatterjee, show 0 < T / Tref by positivity, show 0 < P / Pref by positivity]

/-- The docstring: "P = RT / (V - b(P)) - a(T) / (√T V (V + b(P)))" with "T in K, P in bar, V in
cm³/mol" and `ρ = M/V`, and "The largest root is taken". The molar volume `M/ρ` solves this
equation, exceeds the volume `b` of the molecules, and is the largest such solution. The bound on
the pressure, 140 GPa, keeps `b(P)` positive; the docstring gives 5 GPa for the fitted data. -/
theorem halbachChatterjee_state_equation {Tref Pref ρref P T : ℝ}
    (hv : ValidScales Tref Pref ρref) (hP : 0 < P) (hT : 0 < T) (hP' : P / Pref ≤ 1400000) :
    let θ := T / Tref
    let p := P / Pref
    let b := (1 + 3.4505e-4 * p + 3.8980e-9 * p ^ 2 - 2.7756e-15 * p ^ 3) /
      (6.3944e-2 + 2.3776e-5 * p + 4.5717e-10 * p ^ 2)
    let a := 1.616e8 - 4.989e4 * θ - 7.358e9 / θ
    IsGreatest {V | b < V ∧ p = 83.143 * θ / (V - b) - a / (√θ * V * (V + b))}
      (18.0153 / (halbachChatterjee Tref Pref ρref P T / ρref)) := by
  intro θ p b a
  have hθ : 0 < θ := div_pos hT hv.1
  have hp : 0 < p := div_pos hP hv.2.1
  have hρ := hv.2.2
  have hb : hcCovolume p = b := by simp only [hcCovolume, b]; congr 1 <;> ring
  have ha : hcAttraction θ = a := by simp only [hcAttraction, a]; norm_num
  obtain ⟨hB, hZ⟩ := hcB_lt_hcZ hθ hp hP'
  have hroot := largestCubicRoot_root (hcA θ p - hcB θ p - hcB θ p * hcB θ p) (hcA θ p * hcB θ p)
  have hmax := largestCubicRoot_largest (hcA θ p - hcB θ p - hcB θ p * hcB θ p)
    (hcA θ p * hcB θ p)
  change hcZ θ p ^ 3 - hcZ θ p ^ 2 + _ * hcZ θ p - _ = 0 at hroot
  change ∀ Z, _ → Z ≤ hcZ θ p at hmax
  have hs : 0 < √θ := Real.sqrt_pos.2 hθ
  set k := 83.143 * θ / p with hk
  have hk0 : 0 < k := by positivity
  have hbk : b = hcB θ p * k := by
    rw [← hb, hcB, hcR_real, hk]; field_simp
  have hak : a / √θ = hcA θ p * k ^ 2 * p := by
    rw [← ha, hcA, hcR_real, hk, Scalar.sqrt_real]; field_simp
  set A := hcA θ p
  set B := hcB θ p
  -- in units of `k` the equation of state is the cubic
  have key : ∀ Z, B < Z → (p = 83.143 * θ / (Z * k - b) - a / (√θ * (Z * k) * (Z * k + b)) ↔
      Z ^ 3 - Z ^ 2 + (A - B - B * B) * Z - A * B = 0) := by
    intro Z hBZ
    have h1 : 0 < Z - B := sub_pos.2 hBZ
    have h2 : 0 < Z := hB.trans hBZ
    have e1 : 83.143 * θ / (Z * k - b) = p / (Z - B) := by
      rw [hbk, show 83.143 * θ = k * p by rw [hk]; field_simp, ← sub_mul]; field_simp
    have e2 : a / (√θ * (Z * k) * (Z * k + b)) = p * A / (Z * (Z + B)) := by
      rw [show a / (√θ * (Z * k) * (Z * k + b)) = a / √θ / (Z * k * (Z * k + b)) by
        rw [div_div]; ring_nf, hak, hbk, ← add_mul]
      field_simp
    rw [e1, e2, div_sub_div _ _ h1.ne' (by positivity), eq_div_iff (by positivity)]
    constructor
    · intro h
      have : p * (Z ^ 3 - Z ^ 2 + (A - B - B * B) * Z - A * B) = 0 := by linear_combination h
      exact (mul_eq_zero.1 this).resolve_left hp.ne'
    · intro h; linear_combination p * h
  have hV : 18.0153 / (halbachChatterjee Tref Pref ρref P T / ρref) = hcZ θ p * k := by
    have hZ0 := hB.trans hZ
    rw [halbachChatterjee_eq hv hP hT, hcM_real, hcR_real]
    change 18.0153 / (ρref * (18.0153 * p / (hcZ θ p * 83.143 * θ)) / ρref) = _
    rw [hk]; field_simp
  rw [hV]
  refine ⟨⟨by rw [hbk]; gcongr, (key _ hZ).2 hroot⟩, fun V hV' => ?_⟩
  obtain ⟨h1, h2⟩ := hV'
  have hVk : V = V / k * k := by field_simp
  have h3 : B < V / k := by rw [lt_div_iff₀ hk0, ← hbk]; exact h1
  rw [hVk] at h2 ⊢
  gcongr
  exact hmax _ ((key _ h3).1 h2)

theorem halbachChatterjee_state_equation_witness : ∃ Tref Pref ρref P T : ℝ,
    ValidScales Tref Pref ρref ∧ 0 < P ∧ 0 < T ∧ P / Pref ≤ 1400000 :=
  ⟨1, 100000, 1000, 1e8, 1100, ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num, by norm_num,
    by norm_num⟩

/-- Invariant: the gas density is positive, for either sign of `a(T)`, which is negative below
46 K and above 3193 K. The bound on the pressure is that of
`halbachChatterjee_state_equation`. -/
theorem halbachChatterjee_pos {Tref Pref ρref P T : ℝ} (hv : ValidScales Tref Pref ρref)
    (hP : 0 < P) (hT : 0 < T) (hP' : P / Pref ≤ 1400000) :
    0 < halbachChatterjee Tref Pref ρref P T := by
  have hθ : 0 < T / Tref := div_pos hT hv.1
  have hp : 0 < P / Pref := div_pos hP hv.2.1
  obtain ⟨hB, hZ⟩ := hcB_lt_hcZ hθ hp hP'
  have := hB.trans hZ
  have := hv.2.2
  rw [halbachChatterjee_eq hv hP hT, hcM_real, hcR_real]
  positivity

theorem halbachChatterjee_pos_witness : ∃ Tref Pref ρref P T : ℝ,
    ValidScales Tref Pref ρref ∧ 0 < P ∧ 0 < T ∧ P / Pref ≤ 1400000 :=
  halbachChatterjee_state_equation_witness

private theorem hcZ_tendsto (θ : ℝ) : Tendsto (hcZ θ) (𝓝 0) (𝓝 1) := by
  have hZ : largestCubicRoot (0 : ℝ) 0 = 1 := by
    have h1 := largestCubicRoot_largest 0 0 1 (by norm_num)
    have h2 := largestCubicRoot_root 0 0
    have h3 : largestCubicRoot (0 : ℝ) 0 ^ 2 * (largestCubicRoot (0 : ℝ) 0 - 1) = 0 := by
      linear_combination h2
    have h4 : largestCubicRoot (0 : ℝ) 0 ^ 2 ≠ 0 := by positivity
    linarith [(mul_eq_zero.1 h3).resolve_left h4]
  have hb : ContinuousAt (hcCovolume : ℝ → ℝ) 0 := by
    unfold hcCovolume
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (by norm_num)
  have hA : ContinuousAt (hcA θ) 0 := by unfold hcA; fun_prop
  have hB : ContinuousAt (hcB θ) 0 := by unfold hcB; fun_prop
  have hA0 : hcA θ 0 = 0 := by simp [hcA]
  have hB0 : hcB θ 0 = 0 := by simp [hcB]
  have := largestCubicRoot_tendsto (c := fun p => hcA θ p - hcB θ p - hcB θ p * hcB θ p)
    (d := fun p => hcA θ p * hcB θ p) (x := 0) (by fun_prop) (by fun_prop)
    (by simp only [hA0, hB0, mul_zero, sub_zero, hZ]; norm_num)
  have h := this.tendsto
  simp only [hA0, hB0, mul_zero, sub_zero, hZ] at h
  exact h

/-- The docstring: "it tends to the ideal-gas density as P → 0". The ratio to `IdealGas_Density`
tends to 1, for the specific gas constant `R/M` of the fit, converted from its units. -/
theorem halbachChatterjee_ideal_limit {Tref Pref ρref T : ℝ} (hv : ValidScales Tref Pref ρref)
    (hT : 0 < T) :
    Tendsto (fun P => halbachChatterjee Tref Pref ρref P T /
      idealGas (83.143 / 18.0153 * Pref / (ρref * Tref)) P T) (𝓝[>] 0) (𝓝 1) := by
  obtain ⟨h1, h2, h3⟩ := hv
  have hθ : 0 < T / Tref := div_pos hT h1
  have hlim : Tendsto (fun P : ℝ => P / Pref) (𝓝[>] 0) (𝓝 0) := by
    have : Tendsto (fun P : ℝ => P / Pref) (𝓝 0) (𝓝 (0 / Pref)) :=
      (continuous_id.div_const Pref).tendsto 0
    rw [zero_div] at this
    exact this.mono_left nhdsWithin_le_nhds
  have hZ := ((hcZ_tendsto (T / Tref)).comp hlim).inv₀ one_ne_zero
  rw [inv_one] at hZ
  refine hZ.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with P hP
  have hP : 0 < P := hP
  rw [halbachChatterjee_eq ⟨h1, h2, h3⟩ hP hT, hcM_real, hcR_real, idealGas, Function.comp]
  by_cases hz : hcZ (T / Tref) (P / Pref) = 0
  · simp [hz]
  · field_simp

theorem halbachChatterjee_ideal_limit_witness : ∃ Tref Pref ρref T : ℝ,
    ValidScales Tref Pref ρref ∧ 0 < T :=
  ⟨1, 100000, 1000, 1100, ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num⟩

/-- The docstring: "The fit's units enter through the reference quantities [...], so the law
nondimensionalizes": dividing the scales, the pressure and the temperature by characteristic
values divides the density by the characteristic density. The bound on the pressure is that of
`halbachChatterjee_state_equation`; it excludes the zero of `b(P)`, where the density diverges. -/
theorem halbachChatterjee_homogeneous {Tref Pref ρref P T σT σP σρ : ℝ}
    (hv : ValidScales Tref Pref ρref) (hP : 0 < P) (hT : 0 < T) (_hP' : P / Pref ≤ 1400000)
    (hσ : ValidScales σT σP σρ) :
    halbachChatterjee (Tref / σT) (Pref / σP) (ρref / σρ) (P / σP) (T / σT) =
      halbachChatterjee Tref Pref ρref P T / σρ := by
  obtain ⟨h1, h2, h3⟩ := hv
  obtain ⟨s1, s2, s3⟩ := hσ
  rw [halbachChatterjee_eq ⟨h1, h2, h3⟩ hP hT, halbachChatterjee_eq
    ⟨div_pos h1 s1, div_pos h2 s2, div_pos h3 s3⟩ (div_pos hP s2) (div_pos hT s1),
    div_div_div_cancel_right₀ s1.ne', div_div_div_cancel_right₀ s2.ne']
  ring

theorem halbachChatterjee_homogeneous_witness : ∃ Tref Pref ρref P T σT σP σρ : ℝ,
    ValidScales Tref Pref ρref ∧ 0 < P ∧ 0 < T ∧ P / Pref ≤ 1400000 ∧ ValidScales σT σP σρ :=
  ⟨1, 100000, 1000, 1e8, 1100, 1273, 1e7, 3000, ⟨by norm_num, by norm_num, by norm_num⟩,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

/-- Bounds on `hcZ` from the sign of the cubic, for coefficients known to lie in an interval. -/
private theorem density_of_hcZ {p z1 z2 lo hi : ℝ} (hp : 0 < p) (h1 : z1 < hcZ 673 p)
    (h2 : hcZ 673 p < z2) (hz : 0 < z1) (hlo : lo * (z2 * 83.143 * 673) ≤ 1000 * (18.0153 * p))
    (hhi : 1000 * (18.0153 * p) ≤ hi * (z1 * 83.143 * 673)) (hl : 0 < lo) :
    lo < halbachChatterjee 1 100000 1000 (p * 100000) 673 ∧
      halbachChatterjee 1 100000 1000 (p * 100000) 673 < hi := by
  have hZ : 0 < hcZ 673 p := hz.trans h1
  have hhi0 : 0 < hi := by
    by_contra hn
    have : 0 < z1 * 83.143 * 673 := by positivity
    nlinarith
  rw [halbachChatterjee_eq ⟨by norm_num, by norm_num, by norm_num⟩ (by positivity) (by norm_num),
    hcM_real, hcR_real, div_one, mul_div_cancel_right₀ _ (by norm_num : (100000 : ℝ) ≠ 0),
    ← mul_div_assoc, lt_div_iff₀ (by positivity), div_lt_iff₀ (by positivity)]
  constructor
  · refine lt_of_lt_of_le ?_ hlo
    gcongr
  · refine lt_of_le_of_lt hhi ?_
    gcongr

private theorem density_at_ends :
    (|halbachChatterjee 1 100000 1000 (277 * 100000) 673 - 208| < (0.5 : ℝ) ∧
      |halbachChatterjee 1 100000 1000 (278 * 100000) 673 - 481| < (0.5 : ℝ)) ∧
      0.3 < hcZ 673 (277 : ℝ) ∧ hcZ 673 (278 : ℝ) < 0.3 := by
  have hs1 : (25.942243 : ℝ) < √673 := Real.lt_sqrt_of_sq_lt (by norm_num)
  have hs2 : √673 < (25.942244 : ℝ) := (Real.sqrt_lt' (by norm_num)).2 (by norm_num)
  have hA : ∀ p : ℝ, hcA 673 p = hcAttraction 673 * p / (83.143 * 83.143 * (673 * 673)) / √673 := by
    intro p; rw [hcA, hcR_real, Scalar.sqrt_real, div_div]
  have hs0 : 0 < √(673 : ℝ) := by positivity
  have hfac : ∀ A B Z : ℝ, cubic (A - B - B * B) (A * B) Z =
      A * (Z - B) + (Z ^ 3 - Z ^ 2 - (B + B * B) * Z) := by
    intro A B Z; simp only [cubic]; ring
  rw [and_and_and_comm]
  constructor
  · have a1 : (0.3993131 : ℝ) < hcA 673 277 := by
      rw [hA, lt_div_iff₀ hs0]; norm_num [hcAttraction]; nlinarith
    have a2 : hcA 673 277 < (0.3993136 : ℝ) := by
      rw [hA, div_lt_iff₀ hs0]; norm_num [hcAttraction]; nlinarith
    have b1 : (0.0768796 : ℝ) < hcB 673 277 := by norm_num [hcB, hcCovolume, hcR]
    have b2 : hcB 673 277 < (0.0768798 : ℝ) := by norm_num [hcB, hcCovolume, hcR]
    have h1 : (0.4278 : ℝ) ≤ hcZ 673 277 := by
      refine le_largestCubicRoot ?_
      rw [hfac]; nlinarith
    have h2 : hcZ 673 277 < (0.4297 : ℝ) := by
      refine largestCubicRoot_lt fun x hx => ?_
      rw [hfac]
      obtain ⟨t, ht, rfl⟩ : ∃ t, 0 ≤ t ∧ x = 0.4297 + t := ⟨x - 0.4297, by linarith, by ring⟩
      have h3 : 0.3993131 * (0.4297 + t - hcB 673 277) ≤
          hcA 673 277 * (0.4297 + t - hcB 673 277) := by gcongr; linarith
      have h4 : (hcB 673 277 + hcB 673 277 * hcB 673 277) * (0.4297 + t) ≤
          (0.0768798 + 0.0768798 * 0.0768798) * (0.4297 + t) := by gcongr
      have h5 : 0 ≤ t * (t * t) := by positivity
      nlinarith [mul_nonneg ht ht]
    have h := density_of_hcZ (p := 277) (z1 := 0.42779) (z2 := 0.4297) (lo := 207.5) (hi := 208.5)
      (by norm_num) (by linarith) h2 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    refine ⟨?_, by linarith⟩
    rw [abs_lt]; constructor <;> linarith [h.1, h.2]
  · have a1 : (0.4007547 : ℝ) < hcA 673 278 := by
      rw [hA, lt_div_iff₀ hs0]; norm_num [hcAttraction]; nlinarith
    have a2 : hcA 673 278 < (0.4007552 : ℝ) := by
      rw [hA, div_lt_iff₀ hs0]; norm_num [hcAttraction]; nlinarith
    have b1 : (0.0771553 : ℝ) < hcB 673 278 := by norm_num [hcB, hcCovolume, hcR]
    have b2 : hcB 673 278 < (0.0771555 : ℝ) := by norm_num [hcB, hcCovolume, hcR]
    have h1 : (0.1859 : ℝ) ≤ hcZ 673 278 := by
      refine le_largestCubicRoot ?_
      rw [hfac]; nlinarith
    have h2 : hcZ 673 278 < (0.18626 : ℝ) := by
      refine largestCubicRoot_lt fun x hx => ?_
      rw [hfac]
      obtain ⟨t, ht, rfl⟩ : ∃ t, 0 ≤ t ∧ x = 0.18626 + t := ⟨x - 0.18626, by linarith, by ring⟩
      have h3 : 0.4007547 * (0.18626 + t - hcB 673 278) ≤
          hcA 673 278 * (0.18626 + t - hcB 673 278) := by gcongr; linarith
      have h4 : (hcB 673 278 + hcB 673 278 * hcB 673 278) * (0.18626 + t) ≤
          (0.0771555 + 0.0771555 * 0.0771555) * (0.18626 + t) := by gcongr
      have h5 : 0 ≤ t * (t - 0.2206) ^ 2 := by positivity
      nlinarith
    have h := density_of_hcZ (p := 278) (z1 := 0.18589) (z2 := 0.18626) (lo := 480.5) (hi := 481.5)
      (by norm_num) (by linarith) h2 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    refine ⟨?_, by linarith⟩
    rw [abs_lt]; constructor <;> linarith [h.1, h.2]

/-- Between 277 and 278 bar no root of the cubic at 673 K has the value 0.3: the vapor-like root
stays above it and the liquid-like root below. -/
private theorem hcZ_ne {p : ℝ} (hp : p ∈ Icc 277 278) : hcZ 673 p ≠ 0.3 := by
  obtain ⟨p1, p2⟩ := hp
  have hs2 : √673 < (25.942244 : ℝ) := (Real.sqrt_lt' (by norm_num)).2 (by norm_num)
  have hs0 : 0 < √(673 : ℝ) := by positivity
  have hA : (0.3993 : ℝ) < hcA 673 p := by
    rw [hcA, hcR_real, Scalar.sqrt_real, ← div_div, lt_div_iff₀ hs0]
    norm_num [hcAttraction]; nlinarith
  have hb : hcCovolume p ≤ 15.6 := by
    rw [hcCovolume, div_le_iff₀ (by positivity)]
    nlinarith [mul_nonneg (sub_nonneg.2 p1) (sub_nonneg.2 p2), pow_pos (by linarith : 0 < p) 3]
  have hB : hcB 673 p < 0.0776 := by
    rw [hcB, hcR_real, div_lt_iff₀ (by norm_num)]; nlinarith
  have hB0 : 0 < hcB 673 p := (hcB_lt_hcZ (by norm_num) (by linarith) (by linarith)).1
  intro he
  have h0 := (largestCubicRoot_spec (hcA 673 p - hcB 673 p - hcB 673 p * hcB 673 p)
    (hcA 673 p * hcB 673 p)).1
  rw [hcZ] at he
  rw [he] at h0
  simp only [cubic] at h0
  nlinarith [mul_pos (sub_pos.2 hA) (sub_pos.2 hB), mul_pos hB0 (sub_pos.2 hB)]

/-- The docstring warns: "the density jumps where the vapor-like root vanishes (at 673 K from 208 to
481 kg/m³ between 27.7 and 27.8 MPa)". The two values hold to the quoted digits, and at some
pressure between them the density, as a function of pressure, is discontinuous. -/
theorem halbachChatterjee_jump :
    |halbachChatterjee 1 100000 1000 (277 * 100000) 673 - 208| < (0.5 : ℝ) ∧
      |halbachChatterjee 1 100000 1000 (278 * 100000) 673 - 481| < (0.5 : ℝ) ∧
      ∃ P ∈ Icc (277 * 100000 : ℝ) (278 * 100000),
        ¬ ContinuousAt (fun P => halbachChatterjee 1 100000 1000 P 673) P := by
  obtain ⟨⟨h1, h2⟩, z1, z2⟩ := density_at_ends
  refine ⟨h1, h2, ?_⟩
  by_contra! hc
  have hv : ValidScales 1 100000 1000 := ⟨by norm_num, by norm_num, by norm_num⟩
  -- a continuous density would make the compressibility `Mp/(ρRT)` continuous
  have hZ : ∀ p ∈ Icc (277 : ℝ) 278, hcZ 673 p =
      1000 * (18.0153 * p) / (halbachChatterjee 1 100000 1000 (p * 100000) 673 * 83.143 * 673) := by
    intro p hp
    have hp0 : 0 < p := by linarith [hp.1]
    have hz : 0 < hcZ 673 p := by
      have := hcB_lt_hcZ (θ := 673) (by norm_num) hp0 (by linarith [hp.2])
      exact this.1.trans this.2
    rw [halbachChatterjee_eq hv (by positivity) (by norm_num), hcM_real, hcR_real, div_one,
      mul_div_cancel_right₀ _ (by norm_num : (100000 : ℝ) ≠ 0)]
    field_simp
  have hcont : ContinuousOn (hcZ 673) (Icc (277 : ℝ) 278) := by
    refine ContinuousOn.congr (fun p hp => ContinuousAt.continuousWithinAt ?_) hZ
    have hp0 : 0 < p := by linarith [hp.1]
    have hρ := halbachChatterjee_pos (P := p * 100000) (T := 673) hv (by positivity) (by norm_num)
      (by rw [mul_div_cancel_right₀ _ (by norm_num : (100000 : ℝ) ≠ 0)]; linarith [hp.2])
    have h := hc (p * 100000) ⟨by linarith [hp.1], by linarith [hp.2]⟩
    have h' : ContinuousAt (fun p => halbachChatterjee 1 100000 1000 (p * 100000) 673) p :=
      ContinuousAt.comp (f := fun p : ℝ => p * 100000) h (by fun_prop)
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (by positivity)
  obtain ⟨p, hp, h⟩ := intermediate_value_Icc' (by norm_num) hcont ⟨z2.le, z1.le⟩
  exact hcZ_ne hp h

/-! ### `IdealGas_Density` -/

/-- The docstring: "Like `RedlichKwong_Density` this is dimensionally homogeneous, so it
nondimensionalizes cleanly", with the gas constant scaled by its own units. -/
theorem idealGas_homogeneous {Rs P T σT σP σρ : ℝ} (hR : 0 < Rs) (hT : 0 < T)
    (hσ : ValidScales σT σP σρ) :
    idealGas (Rs / (σP / (σρ * σT))) (P / σP) (T / σT) = idealGas Rs P T / σρ := by
  obtain ⟨s1, s2, s3⟩ := hσ
  simp only [idealGas]; field_simp

theorem idealGas_homogeneous_witness : ∃ Rs _P T σT σP σρ : ℝ,
    0 < Rs ∧ 0 < T ∧ ValidScales σT σP σρ :=
  ⟨461.5, 1e8, 1100, 1273, 1e7, 3000, by norm_num, by norm_num, by norm_num, by norm_num,
    by norm_num⟩

/-- Invariant: the ideal-gas density increases with pressure and decreases with temperature. -/
theorem idealGas_monotone {Rs : ℝ} (hR : 0 < Rs) :
    (∀ T > 0, StrictMono fun P => idealGas Rs P T) ∧
      ∀ P > 0, StrictAntiOn (fun T => idealGas Rs P T) (Ioi 0) := by
  refine ⟨fun T hT x y h => ?_, fun P hP x hx y hy h => ?_⟩
  · simp only [idealGas]; gcongr
  · have hx : 0 < x := hx
    simp only [idealGas]; gcongr

theorem idealGas_monotone_witness : ∃ Rs : ℝ, 0 < Rs := ⟨461.5, by norm_num⟩

/-! ### `RedlichKwong_Density` -/

private theorem redlichKwong_eq {a1 a2 a3 T0 Tref Pref ρref P T : ℝ}
    (hτ : 0 < (T - T0) / Tref) (hω : 0 < P / Pref) :
    redlichKwong a1 a2 a3 T0 Tref Pref ρref P T =
      (a1 * ((T - T0) / Tref) ^ (-(381 / 1000) : ℝ) + a2 * (P / Pref) ^ (-(1135 / 1000) : ℝ) +
        a3 * ((T - T0) / Tref) ^ (-(411 / 1000) : ℝ) * (P / Pref) ^ (33 / 1000 : ℝ)) * ρref := by
  simp [redlichKwong, hτ, hω]

/-- The docstring: "the expression is dimensionally homogeneous and nondimensionalizes cleanly: only
the reference `GeoUnit`s scale, the fitted dimensionless `coeffs` do not." -/
theorem redlichKwong_homogeneous (a1 a2 a3 : ℝ) {T0 Tref Pref ρref P T σT σP σρ : ℝ}
    (hv : ValidScales Tref Pref ρref) (hP : 0 < P) (hT : T0 < T) (hσ : ValidScales σT σP σρ) :
    redlichKwong a1 a2 a3 (T0 / σT) (Tref / σT) (Pref / σP) (ρref / σρ) (P / σP) (T / σT) =
      redlichKwong a1 a2 a3 T0 Tref Pref ρref P T / σρ := by
  obtain ⟨h1, h2, h3⟩ := hv
  obtain ⟨s1, s2, s3⟩ := hσ
  have e1 : (T / σT - T0 / σT) / (Tref / σT) = (T - T0) / Tref := by field_simp
  have e2 : P / σP / (Pref / σP) = P / Pref := by field_simp
  have hτ : 0 < (T - T0) / Tref := div_pos (sub_pos.2 hT) h1
  have hω : 0 < P / Pref := div_pos hP h2
  rw [redlichKwong_eq hτ hω, redlichKwong_eq (by rwa [e1]) (by rwa [e2]), e1, e2]
  ring

theorem redlichKwong_homogeneous_witness : ∃ _a1 _a2 _a3 T0 Tref Pref ρref P T σT σP σρ : ℝ,
    ValidScales Tref Pref ρref ∧ 0 < P ∧ T0 < T ∧ ValidScales σT σP σρ :=
  ⟨-112.528, 127.811, 112.04, 273.15, 1, 100000, 1000, 1e8, 1100, 1273, 1e7, 3000,
    ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num, by norm_num, by norm_num, by norm_num,
    by norm_num⟩

/-- The docstring warns: the density "grows without bound as P → 0". This holds at every
temperature above `T0` for a positive `a2`; the fitted value is 127.811. -/
theorem redlichKwong_unbounded (a1 a3 : ℝ) {a2 T0 Tref Pref ρref T : ℝ} (ha : 0 < a2)
    (hv : ValidScales Tref Pref ρref) (hT : T0 < T) :
    Tendsto (fun P => redlichKwong a1 a2 a3 T0 Tref Pref ρref P T) (𝓝[>] 0) atTop := by
  obtain ⟨h1, h2, h3⟩ := hv
  have hτ : 0 < (T - T0) / Tref := div_pos (sub_pos.2 hT) h1
  have hω : Tendsto (fun P : ℝ => P / Pref) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun P : ℝ => P / Pref) (𝓝 0) (𝓝 (0 / Pref)) :=
        (continuous_id.div_const Pref).tendsto 0
      rw [zero_div] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with P hP using div_pos hP h2
  have l1 : Tendsto (fun P : ℝ => a2 * (P / Pref) ^ (-(1135 / 1000) : ℝ)) (𝓝[>] 0) atTop :=
    ((tendsto_rpow_neg_nhdsGT_zero (by norm_num)).comp hω).const_mul_atTop ha
  have l2 : Tendsto (fun P : ℝ => a3 * ((T - T0) / Tref) ^ (-(411 / 1000) : ℝ) *
      (P / Pref) ^ (33 / 1000 : ℝ)) (𝓝[>] 0) (𝓝 (a3 * ((T - T0) / Tref) ^ (-(411 / 1000) : ℝ) *
        0 ^ (33 / 1000 : ℝ))) :=
    (((Real.continuousAt_rpow_const 0 _ (.inr (by norm_num))).tendsto.comp
      (hω.mono_right nhdsWithin_le_nhds))).const_mul _
  refine (((tendsto_atTop_add_const_left _ (a1 * ((T - T0) / Tref) ^ (-(381 / 1000) : ℝ))
    l1).atTop_add l2).atTop_mul_const h3).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with P hP
  rw [redlichKwong_eq hτ (div_pos hP h2)]

theorem redlichKwong_unbounded_witness : ∃ _a1 _a3 a2 T0 Tref Pref ρref T : ℝ,
    0 < a2 ∧ ValidScales Tref Pref ρref ∧ T0 < T :=
  ⟨-112.528, 112.04, 127.811, 273.15, 1, 100000, 1000, 1100, by norm_num,
    ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num⟩

private theorem rpow_le_of_pow {x y : ℝ} (n d : ℕ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hd : d ≠ 0)
    (h : x ^ n ≤ y ^ d) : x ^ ((n : ℝ) / d) ≤ y := by
  rw [div_eq_mul_inv, Real.rpow_mul hx, Real.rpow_natCast]
  calc (x ^ n) ^ (d : ℝ)⁻¹ ≤ (y ^ d) ^ (d : ℝ)⁻¹ := by gcongr
    _ = y := Real.pow_rpow_inv_natCast hy hd

private theorem le_rpow_of_pow {x y : ℝ} (n d : ℕ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hd : d ≠ 0)
    (h : y ^ d ≤ x ^ n) : y ≤ x ^ ((n : ℝ) / d) := by
  rw [div_eq_mul_inv, Real.rpow_mul hx, Real.rpow_natCast]
  calc y = (y ^ d) ^ (d : ℝ)⁻¹ := (Real.pow_rpow_inv_natCast hy hd).symm
    _ ≤ (x ^ n) ^ (d : ℝ)⁻¹ := by gcongr

/-- `RedlichKwong_Density(; T0, Tref, Pref, ρref)` with the default `coeffs`. -/
noncomputable def redlichKwongFit : ℝ → ℝ → ℝ → ℝ → ℝ → ℝ → ℝ :=
  redlichKwong (-112.528) 127.811 112.04

private theorem fit_eq {T0 Tref Pref ρref P T : ℝ} (hτ : 0 < (T - T0) / Tref)
    (hω : 0 < P / Pref) : redlichKwongFit T0 Tref Pref ρref P T =
      (-112.528 * ((T - T0) / Tref) ^ (-(381 / 1000) : ℝ) +
        127.811 * (P / Pref) ^ (-(1135 / 1000) : ℝ) +
        112.04 * ((T - T0) / Tref) ^ (-(411 / 1000) : ℝ) * (P / Pref) ^ (33 / 1000 : ℝ)) * ρref :=
  redlichKwong_eq hτ hω

/-- Invariant: within the range for which the fit is stated, "600–900 °C and 30–400 MPa", the
density increases with pressure. In that range `(T - T0)/Tref` is the temperature in °C and
`P/Pref` the pressure in bar. -/
theorem redlichKwongFit_strictMonoOn {T0 Tref Pref ρref T : ℝ} (hv : ValidScales Tref Pref ρref)
    (hT : (T - T0) / Tref ∈ Icc 600 900) :
    StrictMonoOn (fun P => redlichKwongFit T0 Tref Pref ρref P T)
      {P | P / Pref ∈ Icc 300 4000} := by
  obtain ⟨-, hP, hρ⟩ := hv
  set τ := (T - T0) / Tref with hτd
  have hτ : 0 < τ := by linarith [hT.1]
  have hK : 1 / 17.2 ≤ τ ^ (-(411 / 1000) : ℝ) := by
    rw [Real.rpow_neg hτ.le, ← one_div]
    apply one_div_le_one_div_of_le (by positivity)
    calc τ ^ (411 / 1000 : ℝ) ≤ τ ^ (((5 : ℕ) : ℝ) / (12 : ℕ)) :=
          Real.rpow_le_rpow_of_exponent_le (by linarith [hT.1]) (by norm_num)
      _ ≤ 900 ^ (((5 : ℕ) : ℝ) / (12 : ℕ)) := Real.rpow_le_rpow hτ.le hT.2 (by positivity)
      _ ≤ 17.2 := rpow_le_of_pow 5 12 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  set K := τ ^ (-(411 / 1000) : ℝ)
  have hg : StrictMonoOn (fun ω : ℝ => 127.811 * ω ^ (-(1135 / 1000) : ℝ) +
      112.04 * K * ω ^ (33 / 1000 : ℝ)) (Icc 300 4000) := by
    have hd : ∀ ω : ℝ, 0 < ω → HasDerivAt (fun ω : ℝ => 127.811 * ω ^ (-(1135 / 1000) : ℝ) +
        112.04 * K * ω ^ (33 / 1000 : ℝ))
        (127.811 * (-(1135 / 1000) * ω ^ (-(1135 / 1000) - 1 : ℝ)) +
          112.04 * K * (33 / 1000 * ω ^ (33 / 1000 - 1 : ℝ))) ω := fun ω h =>
      ((Real.hasDerivAt_rpow_const (.inl h.ne')).const_mul _).add
        ((Real.hasDerivAt_rpow_const (.inl h.ne')).const_mul _)
    refine strictMonoOn_of_deriv_pos (convex_Icc _ _) (fun ω h => ?_) (fun ω h => ?_)
    · exact (hd ω (by linarith [h.1])).continuousAt.continuousWithinAt
    · rw [interior_Icc] at h
      have h0 : 0 < ω := by linarith [h.1]
      rw [(hd ω h0).deriv, show (33 / 1000 - 1 : ℝ) = (-(1135 / 1000) - 1) + 1168 / 1000 by
        norm_num, Real.rpow_add h0]
      have h1 : 750 ≤ ω ^ (1168 / 1000 : ℝ) := by
        calc (750 : ℝ) ≤ 300 ^ (((7 : ℕ) : ℝ) / (6 : ℕ)) :=
              le_rpow_of_pow 7 6 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
          _ ≤ ω ^ (((7 : ℕ) : ℝ) / (6 : ℕ)) :=
              Real.rpow_le_rpow (by norm_num) h.1.le (by positivity)
          _ ≤ ω ^ (1168 / 1000 : ℝ) :=
              Real.rpow_le_rpow_of_exponent_le (by linarith [h.1]) (by norm_num)
      have h2 : 0 < ω ^ (-(1135 / 1000) - 1 : ℝ) := by positivity
      have h3 : 1 / 17.2 * 750 ≤ K * ω ^ (1168 / 1000 : ℝ) := by gcongr
      have : 0 < ω ^ (-(1135 / 1000) - 1 : ℝ) *
          (112.04 * 33 / 1000 * (K * ω ^ (1168 / 1000 : ℝ)) - 127.811 * 1135 / 1000) :=
        mul_pos h2 (by linarith)
      linarith
  intro x hx y hy hxy
  have h := hg hx hy (show x / Pref < y / Pref by gcongr)
  have h0 : 0 < x / Pref := by linarith [hx.1]
  have h1 : 0 < y / Pref := by linarith [hy.1]
  simp only [fit_eq hτ h0, fit_eq hτ h1]
  simp only at h
  gcongr ?_ * _
  linarith

theorem redlichKwongFit_strictMonoOn_witness : ∃ T0 Tref Pref ρref T : ℝ,
    ValidScales Tref Pref ρref ∧ (T - T0) / Tref ∈ Icc 600 900 :=
  ⟨273.15, 1, 100000, 1000, 1100, ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num⟩

/-- Invariant: within the range for which the fit is stated, the density decreases with
temperature. -/
theorem redlichKwongFit_strictAntiOn {T0 Tref Pref ρref P : ℝ} (hv : ValidScales Tref Pref ρref)
    (hP : P / Pref ∈ Icc 300 4000) :
    StrictAntiOn (fun T => redlichKwongFit T0 Tref Pref ρref P T)
      {T | (T - T0) / Tref ∈ Icc 600 900} := by
  obtain ⟨hT, -, hρ⟩ := hv
  set ω := P / Pref
  have hω : 0 < ω := by linarith [hP.1]
  have hW : 1.18 ≤ ω ^ (33 / 1000 : ℝ) := by
    calc (1.18 : ℝ) ≤ 300 ^ (((1 : ℕ) : ℝ) / (32 : ℕ)) :=
          le_rpow_of_pow 1 32 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      _ ≤ ω ^ (((1 : ℕ) : ℝ) / (32 : ℕ)) := Real.rpow_le_rpow (by norm_num) hP.1 (by positivity)
      _ ≤ ω ^ (33 / 1000 : ℝ) :=
          Real.rpow_le_rpow_of_exponent_le (by linarith [hP.1]) (by norm_num)
  set W := ω ^ (33 / 1000 : ℝ)
  have hg : StrictAntiOn (fun τ : ℝ => -112.528 * τ ^ (-(381 / 1000) : ℝ) +
      112.04 * W * τ ^ (-(411 / 1000) : ℝ)) (Icc 600 900) := by
    have hd : ∀ τ : ℝ, 0 < τ → HasDerivAt (fun τ : ℝ => -112.528 * τ ^ (-(381 / 1000) : ℝ) +
        112.04 * W * τ ^ (-(411 / 1000) : ℝ))
        (-112.528 * (-(381 / 1000) * τ ^ (-(381 / 1000) - 1 : ℝ)) +
          112.04 * W * (-(411 / 1000) * τ ^ (-(411 / 1000) - 1 : ℝ))) τ := fun τ h =>
      ((Real.hasDerivAt_rpow_const (.inl h.ne')).const_mul _).add
        ((Real.hasDerivAt_rpow_const (.inl h.ne')).const_mul _)
    refine strictAntiOn_of_deriv_neg (convex_Icc _ _) (fun τ h => ?_) (fun τ h => ?_)
    · exact (hd τ (by linarith [h.1])).continuousAt.continuousWithinAt
    · rw [interior_Icc] at h
      have h0 : 0 < τ := by linarith [h.1]
      rw [(hd τ h0).deriv, show (-(381 / 1000) - 1 : ℝ) = (-(411 / 1000) - 1) + 30 / 1000 by
        norm_num, Real.rpow_add h0]
      have h1 : τ ^ (30 / 1000 : ℝ) ≤ 1.25 := by
        calc τ ^ (30 / 1000 : ℝ) ≤ 900 ^ (30 / 1000 : ℝ) :=
              Real.rpow_le_rpow h0.le h.2.le (by norm_num)
          _ = 900 ^ (((3 : ℕ) : ℝ) / (100 : ℕ)) := by norm_num
          _ ≤ 1.25 := rpow_le_of_pow 3 100 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      have h2 : 0 < τ ^ (-(411 / 1000) - 1 : ℝ) := by positivity
      have : 0 < τ ^ (-(411 / 1000) - 1 : ℝ) *
          (112.04 * 411 / 1000 * W - 112.528 * 381 / 1000 * τ ^ (30 / 1000 : ℝ)) :=
        mul_pos h2 (by linarith)
      linarith
  intro x hx y hy hxy
  have h := hg hx hy (show (x - T0) / Tref < (y - T0) / Tref by gcongr)
  have h0 : 0 < (x - T0) / Tref := by linarith [hx.1]
  have h1 : 0 < (y - T0) / Tref := by linarith [hy.1]
  simp only [fit_eq h0 hω, fit_eq h1 hω]
  simp only at h
  gcongr ?_ * _
  linarith

theorem redlichKwongFit_strictAntiOn_witness : ∃ _T0 Tref Pref ρref P : ℝ,
    ValidScales Tref Pref ρref ∧ P / Pref ∈ Icc 300 4000 :=
  ⟨273.15, 1, 100000, 1000, 1e8, ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num⟩

set_option exponentiation.threshold 1200 in
private theorem corner_pos : 0 < -112.528 * (900 : ℝ) ^ (-(381 / 1000) : ℝ) +
    127.811 * (300 : ℝ) ^ (-(1135 / 1000) : ℝ) +
    112.04 * (900 : ℝ) ^ (-(411 / 1000) : ℝ) * (300 : ℝ) ^ (33 / 1000 : ℝ) := by
  have h1 : (900 : ℝ) ^ (((3 : ℕ) : ℝ) / (100 : ℕ)) ≤ 1.2266 :=
    rpow_le_of_pow 3 100 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h2 : (1.2069 : ℝ) ≤ 300 ^ (((33 : ℕ) : ℝ) / (1000 : ℕ)) :=
    le_rpow_of_pow 33 1000 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h3 : (300 : ℝ) ^ (((227 : ℕ) : ℝ) / (200 : ℕ)) ≤ 650 :=
    rpow_le_of_pow 227 200 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h4 : (16.34 : ℝ) ≤ 900 ^ (((411 : ℕ) : ℝ) / (1000 : ℕ)) :=
    le_rpow_of_pow 411 1000 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have e1 : (900 : ℝ) ^ (-(381 / 1000) : ℝ) =
      900 ^ (-(411 / 1000) : ℝ) * 900 ^ (((3 : ℕ) : ℝ) / (100 : ℕ)) := by
    rw [← Real.rpow_add (by norm_num)]; norm_num
  have e2 : 1 / 650 ≤ (300 : ℝ) ^ (-(1135 / 1000) : ℝ) := by
    rw [Real.rpow_neg (by norm_num), ← one_div]
    apply one_div_le_one_div_of_le (by positivity)
    convert h3 using 2; norm_num
  have e3 : (900 : ℝ) ^ (-(411 / 1000) : ℝ) ≤ 1 / 16.34 := by
    rw [Real.rpow_neg (by norm_num), ← one_div]
    exact one_div_le_one_div_of_le (by norm_num) (by convert h4 using 2)
  have e4 : (0 : ℝ) < 900 ^ (-(411 / 1000) : ℝ) := by positivity
  have h2' : (1.2069 : ℝ) ≤ 300 ^ (33 / 1000 : ℝ) := by convert h2 using 2
  rw [e1]
  nlinarith [mul_le_mul_of_nonneg_left h1 e4.le, mul_le_mul_of_nonneg_left h2' e4.le]

/-- Invariant: within the range for which the fit is stated, the density is positive. Outside it
the fit can be negative, see `redlichKwongFit_negative`. -/
theorem redlichKwongFit_pos {T0 Tref Pref ρref P T : ℝ} (hv : ValidScales Tref Pref ρref)
    (hP : P / Pref ∈ Icc 300 4000) (hT : (T - T0) / Tref ∈ Icc 600 900) :
    0 < redlichKwongFit T0 Tref Pref ρref P T := by
  have h1 := hv.1.ne'
  have h2 := hv.2.1.ne'
  have eT : (T0 + 900 * Tref - T0) / Tref = 900 := by field_simp; ring
  have eP : 300 * Pref / Pref = 300 := by field_simp
  have hT' : T ≤ T0 + 900 * Tref := by have := (div_le_iff₀ hv.1).1 hT.2; linarith
  have hP' : 300 * Pref ≤ P := (le_div_iff₀ hv.2.1).1 hP.1
  have m1 := (redlichKwongFit_strictAntiOn (T0 := T0) hv hP).antitoneOn hT
    (show _ ∈ Icc _ _ by rw [eT]; norm_num) hT'
  have m2 := (redlichKwongFit_strictMonoOn (T0 := T0) (T := T0 + 900 * Tref) hv
    (by rw [eT]; norm_num)).monotoneOn (show _ ∈ Icc _ _ by rw [eP]; norm_num) hP hP'
  refine lt_of_lt_of_le ?_ (m2.trans m1)
  rw [fit_eq (by rw [eT]; norm_num) (by rw [eP]; norm_num), eT, eP]
  exact mul_pos corner_pos hv.2.2

theorem redlichKwongFit_pos_witness : ∃ T0 Tref Pref ρref P T : ℝ,
    ValidScales Tref Pref ρref ∧ P / Pref ∈ Icc 300 4000 ∧ (T - T0) / Tref ∈ Icc 600 900 :=
  ⟨273.15, 1, 100000, 1000, 1e8, 1100, ⟨by norm_num, by norm_num, by norm_num⟩, by norm_num,
    by norm_num⟩

set_option exponentiation.threshold 1200 in
/-- The docstring warns that at 30 MPa the default law is "negative at 1200 °C". -/
theorem redlichKwongFit_negative : redlichKwongFit 273.15 1 100000 1000 30000000 1473.15 < 0 := by
  have eT : ((1473.15 : ℝ) - 273.15) / 1 = 1200 := by norm_num
  have eP : (30000000 : ℝ) / 100000 = 300 := by norm_num
  rw [fit_eq (by rw [eT]; norm_num) (by rw [eP]; norm_num), eT, eP]
  refine mul_neg_of_neg_of_pos ?_ (by norm_num)
  have h1 : (1.2369 : ℝ) ≤ 1200 ^ (((3 : ℕ) : ℝ) / (100 : ℕ)) :=
    le_rpow_of_pow 3 100 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h2 : (300 : ℝ) ^ (((33 : ℕ) : ℝ) / (1000 : ℕ)) ≤ 1.2073 :=
    rpow_le_of_pow 33 1000 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h3 : (647 : ℝ) ≤ 300 ^ (((227 : ℕ) : ℝ) / (200 : ℕ)) :=
    le_rpow_of_pow 227 200 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h4 : (1200 : ℝ) ^ (((411 : ℕ) : ℝ) / (1000 : ℕ)) ≤ 18.45 :=
    rpow_le_of_pow 411 1000 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have e1 : (1200 : ℝ) ^ (-(381 / 1000) : ℝ) =
      1200 ^ (-(411 / 1000) : ℝ) * 1200 ^ (((3 : ℕ) : ℝ) / (100 : ℕ)) := by
    rw [← Real.rpow_add (by norm_num)]; norm_num
  have e2 : (300 : ℝ) ^ (-(1135 / 1000) : ℝ) ≤ 1 / 647 := by
    rw [Real.rpow_neg (by norm_num), ← one_div]
    exact one_div_le_one_div_of_le (by norm_num) (by convert h3 using 2; norm_num)
  have e3 : 1 / 18.45 ≤ (1200 : ℝ) ^ (-(411 / 1000) : ℝ) := by
    rw [Real.rpow_neg (by norm_num), ← one_div]
    apply one_div_le_one_div_of_le (by positivity)
    convert h4 using 2
  have e4 : (0 : ℝ) < 1200 ^ (-(411 / 1000) : ℝ) := by positivity
  have h2' : (300 : ℝ) ^ (33 / 1000 : ℝ) ≤ 1.2073 := by convert h2 using 2
  rw [e1]
  nlinarith [mul_le_mul_of_nonneg_left h1 e4.le, mul_le_mul_of_nonneg_left h2' e4.le]

/-! ### `Melt_DensityX` -/

private theorem sum9_eq (x : Fin 9 → ℝ) : sum9 x = ∑ i, x i := by
  simp [sum9, Fin.sum_univ_castSucc]

private theorem meltDensity_eq {o : Oxides ℝ} {w : Fin 9 → ℝ} (hw : ValidOxides w o) (P T : ℝ) :
    meltDensity o w P T = (∑ i, w i) / ∑ i, w i * (o.volume P T i / o.MW i) := by
  obtain ⟨h0, hs, hM, -⟩ := hw
  rw [sum9_eq] at hs
  have hS : 0 < ∑ i, w i / (∑ i, w i) * 100 / o.MW i := by
    obtain ⟨i, -, hi⟩ := Finset.exists_lt_of_sum_lt (s := Finset.univ) (f := fun _ => (0 : ℝ))
      (g := w) (by simpa using hs)
    refine Finset.sum_pos' (fun i _ => ?_) ⟨i, Finset.mem_univ _, ?_⟩
    · have := h0 i; have := hM i; positivity
    · have := hM i; positivity
  simp only [meltDensity, meanMolarMass, moleFraction, sum9_eq]
  set W := ∑ i, w i
  set S := ∑ i, w i / W * 100 / o.MW i
  have e1 : ∑ i, w i / W * 100 / o.MW i / S * o.MW i = 100 / S := by
    calc _ = ∑ i, w i * (100 / W / S) := by
          refine Finset.sum_congr rfl fun i _ => ?_
          have := (hM i).ne'; field_simp
      _ = 100 / S := by
          rw [← Finset.sum_mul]
          change W * (100 / W / S) = _
          field_simp
  have e2 : ∑ i, o.volume P T i * (w i / W * 100 / o.MW i / S) =
      (∑ i, w i * (o.volume P T i / o.MW i)) * (100 / W / S) := by
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    ring
  rw [e1, e2]
  by_cases h : ∑ i, w i * (o.volume P T i / o.MW i) = 0
  · simp [h]
  · field_simp

private theorem melt_eq (o : Oxides ℝ) (w : Fin 9 → ℝ) (P T : ℝ) {m : ℝ} (hm : 0 ≤ m) :
    melt o w P T m = meltDensity o (withWater w m) P T := by
  simp only [melt, Scalar.lt_real, Scalar.isZero_real, decide_eq_true_eq, not_lt.2 hm, ite_false]
  split_ifs with h
  · congr 1
    funext i
    simp only [withWater]
    split_ifs with hi
    · rw [hi]; linarith
    · rfl
  · rfl

/-! The contents of the nine oxides are normalized by their sum, so the density is the total mass
over the total volume. -/

private theorem withWater_sum (w : Fin 9 → ℝ) (m : ℝ) (f : Fin 9 → ℝ) :
    ∑ i, withWater w m i * f i = ∑ i ∈ Finset.univ.erase 8, w i * f i + 100 * m * f 8 := by
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ (8 : Fin 9))]
  refine congrArg₂ (· + ·) (Finset.sum_congr rfl fun i hi => ?_) ?_
  · simp [withWater, Finset.ne_of_mem_erase hi]
  · simp [withWater]

private theorem withWater_valid {o : Oxides ℝ} {w : Fin 9 → ℝ} {m : ℝ} (hv : ValidOxides w o)
    (hm : 0 ≤ m) (hd : 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m) :
    ValidOxides (withWater w m) o := by
  refine ⟨fun i => ?_, ?_, hv.2.2⟩
  · simp only [withWater]; split_ifs
    · positivity
    · exact hv.1 i
  · have := withWater_sum w m (fun _ => 1)
    simp only [mul_one] at this
    rw [sum9_eq, this]; exact hd

private theorem melt_eq_ratio {o : Oxides ℝ} {w : Fin 9 → ℝ} {P T m : ℝ}
    (hv : ValidOxides w o) (hm : 0 ≤ m) (hd : 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m) :
    melt o w P T m = (∑ i ∈ Finset.univ.erase 8, w i + 100 * m) /
      (∑ i ∈ Finset.univ.erase 8, w i * (o.volume P T i / o.MW i) +
        100 * m * (o.volume P T 8 / o.MW 8)) := by
  have h := withWater_sum w m (fun _ => 1)
  simp only [mul_one] at h
  rw [melt_eq _ _ _ _ hm, meltDensity_eq (withWater_valid hv hm hd), withWater_sum, h]

/-- The docstring: "`100 * mH2O` takes the place of `oxd_wt[9]`, in the units of the other contents,
and the nine contents are then normalized by their sum", with a water mass fraction of
`mH2O / (sum(oxd_wt[1:8]) / 100 + mH2O)`. The specific volume of the melt is the mean of those of
the oxides, `V/MW`, weighted by the mass fractions of such a melt. The call that recomputes the
aggregates and the call that uses the stored ones, at `mH2O = oxd_wt[9] / 100`, both follow this. -/
theorem melt_specific_volume {o : Oxides ℝ} {w : Fin 9 → ℝ} {P T m : ℝ}
    (hv : ValidOxides w o) (hm : 0 ≤ m) (hd : 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m)
    (hV : ∀ i, 0 < o.volume P T i) :
    let total := ∑ i ∈ Finset.univ.erase 8, w i + 100 * m
    0 < melt o w P T m ∧ 1 / melt o w P T m =
      ∑ i ∈ Finset.univ.erase 8, w i / total * (o.volume P T i / o.MW i) +
        100 * m / total * (o.volume P T 8 / o.MW 8) := by
  intro total
  have hw := withWater_valid hv hm hd
  have hden : 0 < ∑ i ∈ Finset.univ.erase 8, w i * (o.volume P T i / o.MW i) +
      100 * m * (o.volume P T 8 / o.MW 8) := by
    rw [← withWater_sum]
    have hs := hw.2.1
    rw [sum9_eq] at hs
    obtain ⟨i, -, hi⟩ := Finset.exists_lt_of_sum_lt (s := Finset.univ) (f := fun _ => (0 : ℝ))
      (g := withWater w m) (by simpa using hs)
    refine Finset.sum_pos' (fun i _ => ?_) ⟨i, Finset.mem_univ _, ?_⟩
    · exact mul_nonneg (hw.1 i) (div_pos (hV i) (hw.2.2.1 i)).le
    · exact mul_pos hi (div_pos (hV i) (hw.2.2.1 i))
  rw [melt_eq_ratio hv hm hd]
  refine ⟨div_pos hd hden, ?_⟩
  rw [one_div_div, add_div, Finset.sum_div]
  congr 1
  · exact Finset.sum_congr rfl fun i _ => by ring
  · ring

/-- Invariant: the density of the melt lies between the smallest and the largest density `MW/V` of
its oxides. -/
theorem melt_between {o : Oxides ℝ} {w : Fin 9 → ℝ} {P T m lo hi : ℝ}
    (hv : ValidOxides w o) (hm : 0 ≤ m) (hd : 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m)
    (hV : ∀ i, 0 < o.volume P T i) (hlo : ∀ i, lo ≤ o.MW i / o.volume P T i)
    (hhi : ∀ i, o.MW i / o.volume P T i ≤ hi) :
    lo ≤ melt o w P T m ∧ melt o w P T m ≤ hi := by
  have hw := withWater_valid hv hm hd
  have hpos := (melt_specific_volume hv hm hd hV).1
  rw [melt_eq _ _ _ _ hm, meltDensity_eq hw] at hpos ⊢
  have hs := hw.2.1
  rw [sum9_eq] at hs
  have hden : 0 < ∑ i, withWater w m i * (o.volume P T i / o.MW i) :=
    (div_pos_iff_of_pos_left hs).1 hpos
  rw [le_div_iff₀ hden, div_le_iff₀ hden, Finset.mul_sum, Finset.mul_sum]
  constructor <;> refine Finset.sum_le_sum fun i _ => ?_
  · have h1 := (le_div_iff₀ (hV i)).1 (hlo i)
    have h2 : lo * (o.volume P T i / o.MW i) ≤ 1 := by
      rw [← mul_div_assoc]; exact (div_le_one (hv.2.2.1 i)).2 h1
    calc _ = withWater w m i * (lo * (o.volume P T i / o.MW i)) := by ring
      _ ≤ withWater w m i * 1 := mul_le_mul_of_nonneg_left h2 (hw.1 i)
      _ = _ := mul_one _
  · have h1 := (div_le_iff₀ (hV i)).1 (hhi i)
    have h2 : 1 ≤ hi * (o.volume P T i / o.MW i) := by
      rw [← mul_div_assoc]; exact (one_le_div (hv.2.2.1 i)).2 h1
    calc _ = withWater w m i * 1 := (mul_one _).symm
      _ ≤ withWater w m i * (hi * (o.volume P T i / o.MW i)) :=
        mul_le_mul_of_nonneg_left h2 (hw.1 i)
      _ = _ := by ring

/-- The docstring: the oxide contents "are normalized to 100 %". Multiplying all nine by the same
factor leaves the density unchanged when the water content is not overridden. The positive volume
of the melt, `sum_Vliq` in Julia, restricts `P` and `T` to a physical range that no constructor can
check: the volume of the default law falls to zero near 17 GPa at 1473 K, where the density is
infinite, and is negative at higher pressure. -/
theorem melt_normalized {o : Oxides ℝ} {w : Fin 9 → ℝ} {k P T : ℝ} (hv : ValidOxides w o)
    (hk : 0 < k) (_hV : 0 < sum9 fun i => o.volume P T i * moleFraction w o.MW i) :
    meltDefaultWater o (fun i => k * w i) P T = meltDefaultWater o w P T := by
  have hv' : ValidOxides (fun i => k * w i) o := by
    refine ⟨fun i => mul_nonneg hk.le (hv.1 i), ?_, hv.2.2⟩
    have := hv.2.1
    rw [sum9_eq] at this ⊢
    rw [← Finset.mul_sum]; positivity
  have h : ∀ {w : Fin 9 → ℝ}, ValidOxides w o → meltDefaultWater o w P T = meltDensity o w P T :=
    fun {w} hw => by
      have : ¬ w 8 / 100 < 0 := not_lt.2 (div_nonneg (hw.1 8) (by norm_num))
      simp [meltDefaultWater, melt, this]
  rw [h hv', h hv, meltDensity_eq hv', meltDensity_eq hv]
  simp only [mul_assoc, ← Finset.mul_sum]
  exact mul_div_mul_left _ _ hk.ne'

private theorem defaultOxides_MW_pos (i : Fin 9) : 0 < (defaultOxides : Oxides ℝ).MW i := by
  fin_cases i <;> norm_num [defaultOxides]

private theorem defaultOxides_MV_pos (i : Fin 9) : 0 < (defaultOxides : Oxides ℝ).MV i := by
  fin_cases i <;> norm_num [defaultOxides]

private theorem default_volume {P T : ℝ} (hP : P ∈ Icc 0 3000000000)
    (hT : T ∈ Icc 1000 1900.15) : (∀ i, 0 < (defaultOxides : Oxides ℝ).volume P T i) ∧
      ∀ i ≠ 8, (defaultOxides : Oxides ℝ).volume P T i / (defaultOxides : Oxides ℝ).MW i <
        (defaultOxides : Oxides ℝ).volume P T 8 / (defaultOxides : Oxides ℝ).MW 8 := by
  obtain ⟨p1, p2⟩ := hP
  obtain ⟨t1, t2⟩ := hT
  constructor
  · intro i
    fin_cases i <;> norm_num [Oxides.volume, defaultOxides] <;> linarith
  · intro i hi
    fin_cases i <;> first
      | exact absurd rfl hi
      | (rw [div_lt_div_iff₀ (defaultOxides_MW_pos _) (defaultOxides_MW_pos _)]
         norm_num [Oxides.volume, defaultOxides]
         linarith)

/-- Invariant: with the default oxide data, water lowers the density of any melt that has other
oxides, and the density is positive. The range is 727–1627 °C and 0–3 GPa; the cited calibration
reaches "1,627 °C and 30 kbar". -/
theorem melt_default_water_strictAntiOn {w : Fin 9 → ℝ} {P T : ℝ} (hw : ∀ i, 0 ≤ w i)
    (hd : 0 < ∑ i ∈ Finset.univ.erase 8, w i) (hP : P ∈ Icc 0 3000000000)
    (hT : T ∈ Icc 1000 1900.15) :
    (∀ m ≥ 0, 0 < melt defaultOxides w P T m) ∧
      StrictAntiOn (melt defaultOxides w P T) (Ici 0) := by
  obtain ⟨hV, hV8⟩ := default_volume hP hT
  have hv : ValidOxides w (defaultOxides : Oxides ℝ) := by
    refine ⟨hw, ?_, defaultOxides_MW_pos, defaultOxides_MV_pos⟩
    rw [sum9_eq, ← Finset.sum_erase_add _ _ (Finset.mem_univ (8 : Fin 9))]
    linarith [hw 8]
  have hdm : ∀ m : ℝ, 0 ≤ m → 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m := fun m hm => by
    linarith
  refine ⟨fun m hm => (melt_specific_volume hv hm (hdm m hm) hV).1, fun x hx y hy hxy => ?_⟩
  have hx : 0 ≤ x := hx
  have hy : 0 ≤ y := hy
  have px := (melt_specific_volume hv hx (hdm x hx) hV).1
  have py := (melt_specific_volume hv hy (hdm y hy) hV).1
  rw [melt_eq_ratio hv hx (hdm x hx)] at px ⊢
  rw [melt_eq_ratio hv hy (hdm y hy)] at py ⊢
  rw [div_lt_div_iff₀ ((div_pos_iff_of_pos_left (hdm y hy)).1 py)
    ((div_pos_iff_of_pos_left (hdm x hx)).1 px)]
  set v := fun i => (defaultOxides : Oxides ℝ).volume P T i / (defaultOxides : Oxides ℝ).MW i
  have hlt : ∑ i ∈ Finset.univ.erase 8, w i * v i < (∑ i ∈ Finset.univ.erase 8, w i) * v 8 := by
    rw [Finset.sum_mul]
    obtain ⟨i, hi, hi0⟩ := Finset.exists_lt_of_sum_lt (s := Finset.univ.erase (8 : Fin 9))
      (f := fun _ => (0 : ℝ)) (g := w) (by simpa using hd)
    exact Finset.sum_lt_sum
      (fun j hj => mul_le_mul_of_nonneg_left (hV8 j (Finset.ne_of_mem_erase hj)).le (hw j))
      ⟨i, hi, mul_lt_mul_of_pos_left (hV8 i (Finset.ne_of_mem_erase hi)) hi0⟩
  change (_ + 100 * y) * (∑ i ∈ Finset.univ.erase 8, w i * v i + 100 * x * v 8) <
    (_ + 100 * x) * (∑ i ∈ Finset.univ.erase 8, w i * v i + 100 * y * v 8)
  nlinarith [mul_pos (sub_pos.2 hxy) (sub_pos.2 hlt)]

private theorem defaultComposition_nonneg (i : Fin 9) : 0 ≤ (defaultComposition i : ℝ) := by
  fin_cases i <;> norm_num [defaultComposition]

private theorem defaultComposition_dry :
    0 < ∑ i ∈ Finset.univ.erase 8, (defaultComposition i : ℝ) :=
  Finset.sum_pos' (fun i _ => defaultComposition_nonneg i)
    ⟨0, by decide, by norm_num [defaultComposition]⟩

theorem melt_default_water_strictAntiOn_witness : ∃ (w : Fin 9 → ℝ) (P T : ℝ), (∀ i, 0 ≤ w i) ∧
    0 < ∑ i ∈ Finset.univ.erase 8, w i ∧ P ∈ Icc 0 3000000000 ∧ T ∈ Icc 1000 1900.15 :=
  ⟨defaultComposition, 1e8, 1473.15, defaultComposition_nonneg, defaultComposition_dry,
    by norm_num, by norm_num⟩

private theorem default_valid : ValidOxides defaultComposition (defaultOxides : Oxides ℝ) := by
  refine ⟨defaultComposition_nonneg, ?_, defaultOxides_MW_pos, defaultOxides_MV_pos⟩
  norm_num [sum9, defaultComposition]

theorem melt_specific_volume_witness : ∃ (o : Oxides ℝ) (w : Fin 9 → ℝ) (P T m : ℝ),
    ValidOxides w o ∧ 0 ≤ m ∧ 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m ∧
      ∀ i, 0 < o.volume P T i :=
  ⟨defaultOxides, defaultComposition, 1e8, 1473.15, 0, default_valid, le_rfl,
    by simpa using defaultComposition_dry, (default_volume (by norm_num) (by norm_num)).1⟩

theorem melt_between_witness : ∃ (o : Oxides ℝ) (w : Fin 9 → ℝ) (P T m lo hi : ℝ),
    ValidOxides w o ∧ 0 ≤ m ∧ 0 < ∑ i ∈ Finset.univ.erase 8, w i + 100 * m ∧
      (∀ i, 0 < o.volume P T i) ∧ (∀ i, lo ≤ o.MW i / o.volume P T i) ∧
      ∀ i, o.MW i / o.volume P T i ≤ hi := by
  have hV := (default_volume (P := 1e8) (T := 1473.15) (by norm_num) (by norm_num)).1
  refine ⟨defaultOxides, defaultComposition, 1e8, 1473.15, 0, 0,
    ∑ i, (defaultOxides : Oxides ℝ).MW i / (defaultOxides : Oxides ℝ).volume 1e8 1473.15 i,
    default_valid, le_rfl, by simpa using defaultComposition_dry, hV,
    fun i => (div_pos (defaultOxides_MW_pos i) (hV i)).le, fun i => ?_⟩
  exact Finset.single_le_sum (f := fun i => (defaultOxides : Oxides ℝ).MW i /
    (defaultOxides : Oxides ℝ).volume 1e8 1473.15 i)
    (fun j _ => (div_pos (defaultOxides_MW_pos j) (hV j)).le) (Finset.mem_univ i)

theorem melt_normalized_witness : ∃ (o : Oxides ℝ) (w : Fin 9 → ℝ) (k P T : ℝ),
    ValidOxides w o ∧ 0 < k ∧ 0 < sum9 fun i => o.volume P T i * moleFraction w o.MW i := by
  refine ⟨defaultOxides, defaultComposition, 2, 1e8, 1473.15, default_valid, two_pos, ?_⟩
  norm_num [sum9, moleFraction, Oxides.volume, defaultOxides, defaultComposition]

end Real

def entries : List Registry.Entry := [
  { thm := ``largestCubicRoot_root, id := "equationofstate-cubic-root" },
  { thm := ``largestCubicRoot_largest, id := "equationofstate-cubic-largest" },
  { thm := ``largestCubicRoot_hasDerivAt, id := "equationofstate-cubic-derivative" },
  { thm := ``halbachChatterjee_state_equation, id := "equationofstate-halbach-equation" },
  { thm := ``halbachChatterjee_pos, id := "equationofstate-halbach-positive" },
  { thm := ``halbachChatterjee_ideal_limit, id := "equationofstate-halbach-ideal-limit" },
  { thm := ``halbachChatterjee_homogeneous, id := "equationofstate-halbach-homogeneous" },
  { thm := ``halbachChatterjee_jump, id := "equationofstate-halbach-jump" },
  { thm := ``idealGas_homogeneous, id := "equationofstate-ideal-homogeneous" },
  { thm := ``idealGas_monotone, id := "equationofstate-ideal-monotone" },
  { thm := ``redlichKwong_homogeneous, id := "equationofstate-redlich-homogeneous" },
  { thm := ``redlichKwong_unbounded, id := "equationofstate-redlich-unbounded" },
  { thm := ``redlichKwongFit_strictMonoOn, id := "equationofstate-redlich-increasing-pressure" },
  { thm := ``redlichKwongFit_strictAntiOn, id := "equationofstate-redlich-decreasing-temperature" },
  { thm := ``redlichKwongFit_pos, id := "equationofstate-redlich-positive" },
  { thm := ``redlichKwongFit_negative, id := "equationofstate-redlich-negative" },
  { thm := ``melt_specific_volume, id := "equationofstate-melt-specific-volume" },
  { thm := ``melt_between, id := "equationofstate-melt-between-oxides" },
  { thm := ``melt_normalized, id := "equationofstate-melt-normalized" },
  { thm := ``melt_default_water_strictAntiOn, id := "equationofstate-melt-water-lowers" }]

end GeoParamsSpec.EquationOfState

end
