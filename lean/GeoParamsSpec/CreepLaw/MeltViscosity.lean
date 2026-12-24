module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Analysis.Complex.ExponentialBounds

/-! # Melt viscosities

Specification of `LinearMeltViscosity` and `GiordanoMeltViscosity` in
`src/CreepLaw/MeltViscosity.jl`:

  η = η₀ 10^(A + B / (T - T₀)),    η = η₀ 10^max(-6, AT + BT / (T - CT)),

where `BT` and `CT` follow from the melt composition. Both laws are linear, `τ = 2 η ε̇`.

Temperatures are plain numbers in the unit of `T₀` and `CT`. At and below the pole, `T ≤ T₀` or
`T ≤ CT`, and for a water content outside `[0, 1]`, Julia returns `NaN` and the definitions return
`0 / 0`: that is `NaN` in `Float` and a meaningless `0` in `ℝ`, so every theorem about a viscosity
assumes a temperature above the pole and a water content in `[0, 1]`. The golden vectors check the
`NaN` at the pole, and Julia tests check it for both. The constructors also reject parameters that are not
finite; real numbers have none of these. The recomputation in `Float64` of a `Float32` result that
leaves the range of `Float32` is a matter of rounding and is not modeled. -/

@[expose] public section

namespace GeoParamsSpec.MeltViscosity

open Scalar Filter Topology Set

section Generic

variable {α : Type} [Scalar α]

/-- The fields of `LinearMeltViscosity`. -/
structure Linear (α : Type) where
  A : α
  B : α
  T0 : α
  η0 : α

/-- `_above_pole(η, dT)` -/
def abovePole (η dT : α) : α := if lt 0 dT then η else 0 / 0

/-- `_melt_η(::LinearMeltViscosity, x, T)` -/
def Linear.η (p : Linear α) (T : α) : α :=
  abovePole (p.η0 * rpow 10 (p.A + p.B / (T - p.T0))) (T - p.T0)

/-- The fields of `GiordanoMeltViscosity` that its constructor takes as given. `oxd` holds the
concentrations in wt% of SiO₂, TiO₂, Al₂O₃, FeO, MgO, CaO, Na₂O, K₂O and H₂O. -/
structure Giordano (α : Type) where
  oxd : Fin 9 → α
  MW : Fin 9 → α
  bb : Fin 10 → α
  cc : Fin 7 → α
  AT : α
  η0 : α

/-- The sum of the first eight entries. -/
def sum8 (x : Fin 9 → α) : α := x 0 + x 1 + x 2 + x 3 + x 4 + x 5 + x 6 + x 7

/-- The sum of all nine entries. -/
def sum9 (x : Fin 9 → α) : α := sum8 x + x 8

/-- `oxd_wt_norm` of `calculate_BT_CT`: the first eight oxides are normalized to `100 - H₂O`. -/
def normalized (w : Fin 9 → α) (i : Fin 9) : α :=
  if i = 8 then w 8 else w i * ((100 - w 8) / sum8 w)

/-- `oxd_mol` of `calculate_BT_CT`: the composition in mol%. -/
def molePercent (w MW : Fin 9 → α) (i : Fin 9) : α :=
  let part := fun j => normalized w j / MW j
  part i / sum9 part * 100

/-- `BT` of `calculate_BT_CT` from the composition `x` in mol%. -/
def btOfMole (b : Fin 10 → α) (x : Fin 9 → α) : α :=
  b 0 * (x 0 + x 1) + b 1 * x 2 + b 2 * x 3 + b 3 * x 4 + b 4 * x 5 + b 5 * (x 6 + x 8) +
    b 6 * (x 8 + log (1 + x 8)) + b 7 * ((x 0 + x 1) * (x 3 + x 4)) +
    b 8 * ((x 0 + x 1 + x 2) * (x 6 + x 7 + x 8)) + b 9 * (x 2 * (x 6 + x 7))

/-- `CT` of `calculate_BT_CT` from the composition `x` in mol%. -/
def ctOfMole (c : Fin 7 → α) (x : Fin 9 → α) : α :=
  c 0 * x 0 + c 1 * (x 1 + x 2) + c 2 * (x 3 + x 4) + c 3 * x 5 + c 4 * (x 6 + x 7) +
    c 5 * log (1 + x 8) + c 6 * ((x 2 + (x 3 + x 4) + x 5) * (x 6 + x 7 + x 8))

/-- `calculate_BT_CT(oxd_wt, MW, bb, cc)[1]` at `oxd_wt = w` -/
def Giordano.BT (p : Giordano α) (w : Fin 9 → α) : α := btOfMole p.bb (molePercent w p.MW)

/-- `calculate_BT_CT(oxd_wt, MW, bb, cc)[2]` at `oxd_wt = w` -/
def Giordano.CT (p : Giordano α) (w : Fin 9 → α) : α := ctOfMole p.cc (molePercent w p.MW)

/-- `(a.oxd_wt[1:8]..., 100 * mH2O)` -/
def withWater (w : Fin 9 → α) (mH2O : α) (i : Fin 9) : α := if i = 8 then 100 * mH2O else w i

/-- The composition from which `_melt_η(::GiordanoMeltViscosity, x, T, mH2O)` takes `BT` and `CT`:
the stored values belong to `oxd_wt`, and they are recomputed only for another water content. -/
def Giordano.composition (p : Giordano α) (mH2O : α) : Fin 9 → α :=
  if isZero (mH2O - p.oxd 8 / 100) then p.oxd else withWater p.oxd mH2O

/-- `max(-6, x)` -/
def floor6 (x : α) : α := if lt (-6) x then x else -6

/-- The last line of `_melt_η(::GiordanoMeltViscosity, x, T, mH2O)` -/
def vft (η0 AT BT CT T : α) : α :=
  abovePole (η0 * rpow 10 (floor6 (AT + BT / (T - CT)))) (T - CT)

/-- `_melt_η(::GiordanoMeltViscosity, x, T, mH2O)`, which is `NaN` for a water content outside
`[0, 1]` -/
def Giordano.η (p : Giordano α) (T mH2O : α) : α :=
  let w := p.composition mH2O
  if lt mH2O 0 || lt 1 mH2O then 0 / 0 else vft p.η0 p.AT (p.BT w) (p.CT w) T

/-- `GiordanoMeltViscosity()` -/
def defaultGiordano : Giordano α where
  oxd := ![5042 / 100, 153 / 100, 1513 / 100, 981 / 100, 776 / 100, 1135 / 100, 283 / 100,
    14 / 100, 1]
  MW := ![600843 / 10000, 798658 / 10000, 101961276 / 1000000, 718444 / 10000, 403044 / 10000,
    560774 / 10000, 6197894 / 100000, 94196 / 1000, 1801528 / 100000]
  bb := ![15956 / 100, -(17334 / 100), 7213 / 100, 7569 / 100, -(3898 / 100), -(8408 / 100),
    14154 / 100, -(243 / 100), -(91 / 100), 1762 / 100]
  cc := ![275 / 100, 1572 / 100, 832 / 100, 102 / 10, -(1229 / 100), -(9954 / 100), 3 / 10]
  AT := -(455 / 100)
  η0 := 1

/-- The two laws at a given state other than the stress and strain rate; `mH2O` is the keyword of
`GiordanoMeltViscosity`, by default `oxd_wt[9] / 100`. -/
inductive Law (α : Type) where
  | linear (p : Linear α) (T : α)
  | giordano (p : Giordano α) (T mH2O : α)

/-- `_melt_η` -/
def Law.η : Law α → α
  | .linear p T => p.η T
  | .giordano p T mH2O => p.η T mH2O

/-- `compute_εII(law, τ; T, mH2O)` -/
def Law.εII (l : Law α) (τ : α) : α := τ / (2 * l.η)

/-- `compute_τII(law, ε; T, mH2O)` -/
def Law.τII (l : Law α) (ε : α) : α := 2 * l.η * ε

/-- `dεII_dτII(law, τ; T, mH2O)` -/
def Law.dεII_dτII (l : Law α) (_τ : α) : α := (2 * l.η)⁻¹

/-- `dτII_dεII(law, ε; T, mH2O)` -/
def Law.dτII_dεII (l : Law α) (_ε : α) : α := 2 * l.η

end Generic

/-! ## Theorems over ℝ -/

section Real

/-- `LinearMeltViscosity` accepts these parameters. -/
structure Linear.Valid (p : Linear ℝ) : Prop where
  η0 : 0 < p.η0

/-- `check_melt_composition` accepts the concentrations `w`. -/
structure ValidOxides (w : Fin 9 → ℝ) : Prop where
  nonneg : ∀ i, 0 ≤ w i
  dry : ∃ i, i ≠ 8 ∧ 0 < w i
  water : w 8 ≤ 100

/-- `GiordanoMeltViscosity` accepts these parameters. -/
structure Giordano.Valid (p : Giordano ℝ) : Prop where
  oxd : ValidOxides p.oxd
  MW : ∀ i, 0 < p.MW i
  η0 : 0 < p.η0

/-- The law is accepted by its constructor and evaluated above its pole; the water content is the
mass fraction that the docstring asks for. -/
def Law.Valid : Law ℝ → Prop
  | .linear p T => p.Valid ∧ p.T0 < T
  | .giordano p T mH2O => p.Valid ∧ p.CT (p.composition mH2O) < T ∧ mH2O ∈ Icc 0 1

private theorem ten_pow_pos (x : ℝ) : (0 : ℝ) < 10 ^ x := Real.rpow_pos_of_pos (by norm_num) x

private theorem ten_pow_lt {x y : ℝ} : (10 : ℝ) ^ x < 10 ^ y ↔ x < y :=
  Real.rpow_lt_rpow_left_iff (by norm_num)

private theorem ten_pow_le {x y : ℝ} : (10 : ℝ) ^ x ≤ 10 ^ y ↔ x ≤ y :=
  Real.rpow_le_rpow_left_iff (by norm_num)

private theorem floor6_eq_max (x : ℝ) : floor6 x = max (-6) x := by
  simp only [floor6, lt_real, decide_eq_true_eq]
  split_ifs with h
  · rw [max_eq_right h.le]
  · rw [max_eq_left (not_lt.1 h)]

/-- The common part of both laws above the pole. -/
private theorem exponent_strictAntiOn (A : ℝ) {B T0 : ℝ} (hB : 0 < B) :
    StrictAntiOn (fun T => A + B / (T - T0)) (Ioi T0) := fun a ha b _ hab => by
  have ha : T0 < a := ha
  have : B / (b - T0) < B / (a - T0) :=
    div_lt_div_of_pos_left hB (by linarith) (by linarith)
  simp only; linarith

private theorem exponent_tendsto_pole (A : ℝ) {B T0 : ℝ} (hB : 0 < B) :
    Tendsto (fun T => A + B / (T - T0)) (𝓝[>] T0) atTop := by
  have h : Tendsto (fun T : ℝ => T - T0) (𝓝[>] T0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun T : ℝ => T - T0) (𝓝 T0) (𝓝 (T0 - T0)) :=
        (continuous_id.sub continuous_const).tendsto T0
      rw [sub_self] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with T hT using sub_pos.2 hT
  simp only [div_eq_mul_inv]
  exact tendsto_atTop_add_const_left _ _ (h.inv_tendsto_nhdsGT_zero.const_mul_atTop hB)

private theorem exponent_tendsto_atTop (A B T0 : ℝ) :
    Tendsto (fun T => A + B / (T - T0)) atTop (𝓝 A) := by
  have h : Tendsto (fun T : ℝ => T - T0) atTop atTop := tendsto_atTop_add_const_right _ _ tendsto_id
  simpa using (h.const_div_atTop B).const_add A

private theorem ten_pow_tendsto : Tendsto (fun x : ℝ => (10 : ℝ) ^ x) atTop atTop :=
  tendsto_rpow_atTop_of_base_gt_one 10 (by norm_num)

private theorem ten_pow_continuous : Continuous (fun x : ℝ => (10 : ℝ) ^ x) :=
  Real.continuous_const_rpow (by norm_num)

private theorem abovePole_of_lt (η : ℝ) {T T0 : ℝ} (h : T0 < T) : abovePole η (T - T0) = η := by
  simp [abovePole, h]

/-! ### `LinearMeltViscosity` -/

private theorem linear_real (p : Linear ℝ) {T : ℝ} (h : p.T0 < T) :
    p.η T = p.η0 * 10 ^ (p.A + p.B / (T - p.T0)) := abovePole_of_lt _ h

/-- "There, with `B > 0`, the viscosity decreases with temperature", at `T > T₀`. -/
theorem linear_strictAntiOn (p : Linear ℝ) (hp : p.Valid) (hB : 0 < p.B) :
    StrictAntiOn p.η (Ioi p.T0) := fun a ha b hb hab => by
  rw [linear_real p ha, linear_real p hb]
  exact mul_lt_mul_of_pos_left (ten_pow_lt.2 (exponent_strictAntiOn p.A hB ha hb hab)) hp.η0

/-- The viscosity decreases "from infinity at `T₀` towards `η₀ 10^A`". -/
theorem linear_limits (p : Linear ℝ) (hp : p.Valid) (hB : 0 < p.B) :
    Tendsto p.η (𝓝[>] p.T0) atTop ∧ Tendsto p.η atTop (𝓝 (p.η0 * 10 ^ p.A)) := by
  constructor
  · refine ((ten_pow_tendsto.comp (exponent_tendsto_pole p.A hB)).const_mul_atTop hp.η0).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with T hT using (linear_real p hT).symm
  · refine (((ten_pow_continuous.tendsto _).comp
      (exponent_tendsto_atTop p.A p.B p.T0)).const_mul _).congr' ?_
    filter_upwards [eventually_gt_atTop p.T0] with T hT using (linear_real p hT).symm

/-- "Towards `η₀ 10^A`" from above: with `B > 0` the viscosity exceeds `η₀ 10^A` at every
temperature above the pole. -/
theorem linear_lower_bound (p : Linear ℝ) (T : ℝ) (hp : p.Valid) (hB : 0 < p.B) (hT : p.T0 < T) :
    p.η0 * 10 ^ p.A < p.η T := by
  rw [linear_real p hT]
  have := div_pos hB (sub_pos.2 hT)
  exact mul_lt_mul_of_pos_left (ten_pow_lt.2 (by linarith)) hp.η0

/-! ### The composition of `GiordanoMeltViscosity` -/

private theorem sum8_pos {w : Fin 9 → ℝ} (h : ValidOxides w) : 0 < sum8 w := by
  obtain ⟨i, hi, hw⟩ := h.dry
  have n := h.nonneg
  have h0 := n 0; have h1 := n 1; have h2 := n 2; have h3 := n 3
  have h4 := n 4; have h5 := n 5; have h6 := n 6; have h7 := n 7
  unfold sum8
  fin_cases i <;> simp at hi hw <;> linarith

private theorem normalized_nonneg {w : Fin 9 → ℝ} (h : ValidOxides w) (i : Fin 9) :
    0 ≤ normalized w i := by
  have := h.water
  unfold normalized
  split_ifs
  · exact h.nonneg 8
  · exact mul_nonneg (h.nonneg i) (div_nonneg (by linarith) (sum8_pos h).le)

private theorem sum9_normalized {w : Fin 9 → ℝ} (h : ValidOxides w) :
    sum9 (normalized w) = 100 := by
  have h8 := (sum8_pos h).ne'
  have : sum8 (normalized w) = sum8 w * ((100 - w 8) / sum8 w) := by
    simp only [sum8, normalized, Fin.reduceEq, ite_false]; ring
  rw [sum9, this, mul_div_cancel₀ _ h8]
  simp [normalized]

private theorem sum9_pos_of {x : Fin 9 → ℝ} (n : ∀ i, 0 ≤ x i) (h : ∃ i, 0 < x i) :
    0 < sum9 x := by
  obtain ⟨i, hi⟩ := h
  have h0 := n 0; have h1 := n 1; have h2 := n 2; have h3 := n 3; have h4 := n 4
  have h5 := n 5; have h6 := n 6; have h7 := n 7; have h8 := n 8
  unfold sum9 sum8
  fin_cases i <;> simp at hi <;> linarith

private theorem sum9_scale (x : Fin 9 → ℝ) (s : ℝ) :
    sum9 (fun i => x i / s * 100) = sum9 x / s * 100 := by
  simp only [sum9, sum8]; ring

private theorem sum9_part_pos {w MW : Fin 9 → ℝ} (h : ValidOxides w) (hM : ∀ i, 0 < MW i) :
    0 < sum9 fun j => normalized w j / MW j := by
  refine sum9_pos_of (fun i => div_nonneg (normalized_nonneg h i) (hM i).le) ?_
  by_contra hc
  push Not at hc
  have hz : ∀ i, normalized w i = 0 := fun i => by
    have := hc i
    rw [div_le_iff₀ (hM i), zero_mul] at this
    exact le_antisymm this (normalized_nonneg h i)
  have := sum9_normalized h
  simp [sum9, sum8, hz] at this

/-- "`BT` and `CT` are computed from the melt composition in mol%": for every accepted composition
the mole percentages are not negative and sum to 100. "The first eight oxides are normalized so that
all nine sum to 100 wt%": so do the concentrations from which they are computed, and the first eight
enter only through their ratios. -/
theorem composition_normalized (w MW : Fin 9 → ℝ) (k : ℝ) (hw : ValidOxides w)
    (hM : ∀ i, 0 < MW i) (hk : 0 < k) :
    (∀ i, 0 ≤ molePercent w MW i) ∧ sum9 (molePercent w MW) = 100 ∧ sum9 (normalized w) = 100 ∧
      normalized w 8 = w 8 ∧
      molePercent (fun i => if i = 8 then w 8 else k * w i) MW = molePercent w MW := by
  have hs := sum9_part_pos hw hM
  refine ⟨fun i => mul_nonneg (div_nonneg (div_nonneg (normalized_nonneg hw i) (hM i).le) hs.le)
    (by norm_num), ?_, sum9_normalized hw, by simp [normalized], ?_⟩
  · have : sum9 (molePercent w MW) = sum9 (fun j => normalized w j / MW j) /
        sum9 (fun j => normalized w j / MW j) * 100 := sum9_scale _ _
    rw [this, div_self hs.ne', one_mul]
  · have hn : normalized (fun i => if i = 8 then w 8 else k * w i) = normalized w := by
      have h8 : sum8 (fun i => if i = 8 then w 8 else k * w i) = k * sum8 w := by
        simp only [sum8, Fin.reduceEq, ite_false]; ring
      have := sum8_pos hw
      funext i
      simp only [normalized, h8, ite_true]
      split_ifs
      · rfl
      · field_simp
    funext i
    simp only [molePercent, hn]

private theorem giordano_eq (p : Giordano ℝ) (T : ℝ) {mH2O : ℝ} (hm : mH2O ∈ Icc 0 1) :
    p.η T mH2O = vft p.η0 p.AT (p.BT (p.composition mH2O)) (p.CT (p.composition mH2O)) T := by
  simp [Giordano.η, not_lt.2 hm.1, not_lt.2 hm.2]

/-- "`mH2O` overrides the struct's own `oxd_wt[9]` for that call": the viscosity is that of the law
constructed with `oxd_wt[9] = 100 mH2O` and evaluated at its stored water content, whether or not
`BT` and `CT` are recomputed. The constructor accepts that law, and both laws have the same pole. -/
theorem giordano_water_override (p : Giordano ℝ) (T mH2O : ℝ) (hp : p.Valid)
    (hm : mH2O ∈ Icc 0 1) (_hT : p.CT (p.composition mH2O) < T) :
    let q : Giordano ℝ := { p with oxd := withWater p.oxd mH2O }
    q.Valid ∧ q.CT (q.composition (q.oxd 8 / 100)) = p.CT (p.composition mH2O) ∧
      p.η T mH2O = q.η T (q.oxd 8 / 100) := by
  intro q
  have hq8 : q.oxd 8 = 100 * mH2O := by simp [q, withWater]
  have h1 : p.composition mH2O = withWater p.oxd mH2O := by
    simp only [Giordano.composition, isZero_real, decide_eq_true_eq]
    split_ifs with h
    · funext i
      simp only [withWater]
      split_ifs with hi
      · rw [hi]; linarith
      · rfl
    · rfl
  have h2 : q.composition (q.oxd 8 / 100) = withWater p.oxd mH2O := by
    simp [Giordano.composition, q]
  refine ⟨⟨⟨fun i => ?_, ?_, ?_⟩, hp.MW, hp.η0⟩, ?_, ?_⟩
  · simp only [q, withWater]
    split_ifs
    · linarith [hm.1]
    · exact hp.oxd.nonneg i
  · obtain ⟨i, hi, h⟩ := hp.oxd.dry
    exact ⟨i, hi, by simpa [q, withWater, hi] using h⟩
  · rw [hq8]; linarith [hm.2]
  · simp only [h1, h2, Giordano.CT, q]
  · have hm' : q.oxd 8 / 100 ∈ Icc (0 : ℝ) 1 := by rw [hq8]; simpa using hm
    rw [giordano_eq p T hm, giordano_eq q T hm', h1, h2]
    simp only [Giordano.BT, Giordano.CT, q]

/-! ### The viscosity of `GiordanoMeltViscosity` -/

private theorem vft_real (η0 AT BT : ℝ) {CT T : ℝ} (h : CT < T) :
    vft η0 AT BT CT T = η0 * 10 ^ max (-6) (AT + BT / (T - CT)) := by
  simp only [vft, abovePole_of_lt _ h, floor6_eq_max, rpow_real]

/-- "The floor `10⁻⁶` of `η/η₀`" bounds the viscosity from below at every temperature above the
pole. With `BT > 0` "it is reached only by laws with `AT < -6`, at high temperature": from
`CT + BT / (-6 - AT)` on. Below the floor's range the viscosity is the documented one without the
floor, as it is at all `T > CT` for the default `AT = -4.55`. -/
theorem giordano_floor (p : Giordano ℝ) (T mH2O : ℝ) (hp : p.Valid) (hm : mH2O ∈ Icc 0 1)
    (hT : p.CT (p.composition mH2O) < T) (hB : 0 < p.BT (p.composition mH2O)) :
    p.η0 * 10 ^ (-6 : ℝ) ≤ p.η T mH2O ∧
      (p.η T mH2O = p.η0 * 10 ^ (-6 : ℝ) ↔ p.AT < -6 ∧
        p.CT (p.composition mH2O) + p.BT (p.composition mH2O) / (-6 - p.AT) ≤ T) ∧
      (p.η T mH2O ≠ p.η0 * 10 ^ (-6 : ℝ) → p.η T mH2O = p.η0 *
        10 ^ (p.AT + p.BT (p.composition mH2O) / (T - p.CT (p.composition mH2O)))) := by
  simp only [giordano_eq p T hm, vft_real _ _ _ hT]
  set B := p.BT (p.composition mH2O)
  set C := p.CT (p.composition mH2O)
  have h0 := hp.η0
  have hd : 0 < T - C := sub_pos.2 hT
  have hq := div_pos hB hd
  have hiff : p.η0 * 10 ^ max (-6) (p.AT + B / (T - C)) = p.η0 * 10 ^ (-6 : ℝ) ↔
      p.AT + B / (T - C) ≤ -6 := by
    constructor
    · intro h
      exact (le_max_right _ _).trans (ten_pow_le.1 (mul_left_cancel₀ h0.ne' h).le)
    · intro h; rw [max_eq_left h]
  refine ⟨mul_le_mul_of_nonneg_left (ten_pow_le.2 (le_max_left _ _)) h0.le, ?_, fun h => ?_⟩
  · rw [hiff]
    constructor
    · intro h
      have hA : 0 < -6 - p.AT := by linarith
      have h1 : B / (T - C) ≤ -6 - p.AT := by linarith
      rw [div_le_iff₀ hd, mul_comm, ← div_le_iff₀ hA] at h1
      exact ⟨by linarith, by linarith⟩
    · rintro ⟨hA, h⟩
      have h1 : B / (-6 - p.AT) ≤ T - C := by linarith
      rw [div_le_iff₀ (by linarith), mul_comm, ← div_le_iff₀ hd] at h1
      linarith
  · rw [Ne, hiff, not_le] at h
    rw [max_eq_right h.le]

/-- "There, with `BT > 0` as in natural melts, the viscosity decreases with temperature", at
`T > CT`, for `AT ≥ -6`, as for the default `AT = -4.55`; a smaller `AT` brings in the floor, where
the viscosity is constant. -/
theorem giordano_strictAntiOn (p : Giordano ℝ) (mH2O : ℝ) (hp : p.Valid) (hm : mH2O ∈ Icc 0 1)
    (hA : -6 ≤ p.AT) (hB : 0 < p.BT (p.composition mH2O)) :
    StrictAntiOn (fun T => p.η T mH2O) (Ioi (p.CT (p.composition mH2O))) := by
  intro a ha b hb hab
  have h := exponent_strictAntiOn p.AT hB ha hb hab
  have ha' : p.CT (p.composition mH2O) < a := ha
  have hb' : p.CT (p.composition mH2O) < b := hb
  have h6 := div_pos hB (sub_pos.2 hb')
  simp only at h
  simp only [giordano_eq p _ hm, vft_real _ _ _ ha', vft_real _ _ _ hb']
  rw [max_eq_right (by linarith), max_eq_right (by linarith)]
  exact mul_lt_mul_of_pos_left (ten_pow_lt.2 h) hp.η0

/-- The viscosity decreases "from infinity at `CT` towards `η₀ 10^AT`", for `AT ≥ -6`, as for the
default `AT = -4.55`. -/
theorem giordano_limits (p : Giordano ℝ) (mH2O : ℝ) (hp : p.Valid) (hm : mH2O ∈ Icc 0 1)
    (hA : -6 ≤ p.AT) (hB : 0 < p.BT (p.composition mH2O)) :
    Tendsto (fun T => p.η T mH2O) (𝓝[>] p.CT (p.composition mH2O)) atTop ∧
      Tendsto (fun T => p.η T mH2O) atTop (𝓝 (p.η0 * 10 ^ p.AT)) := by
  constructor
  · refine ((ten_pow_tendsto.comp (tendsto_atTop_mono (fun _ => le_max_right (-6) _)
      (exponent_tendsto_pole p.AT hB))).const_mul_atTop hp.η0).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with T hT using
      ((giordano_eq p T hm).trans (vft_real _ _ _ hT)).symm
  · have h := Filter.Tendsto.max (tendsto_const_nhds (x := (-6 : ℝ)))
      (exponent_tendsto_atTop p.AT (p.BT (p.composition mH2O)) (p.CT (p.composition mH2O)))
    rw [max_eq_right hA] at h
    refine (((ten_pow_continuous.tendsto _).comp h).const_mul p.η0).congr' ?_
    filter_upwards [eventually_gt_atTop (p.CT (p.composition mH2O))] with T hT using
      ((giordano_eq p T hm).trans (vft_real _ _ _ hT)).symm

/-- "Towards `η₀ 10^AT`" from above: with `BT > 0` the viscosity exceeds `η₀ 10^AT` at every
temperature above the pole, for any `AT`: the floor only raises it. -/
theorem giordano_lower_bound (p : Giordano ℝ) (T mH2O : ℝ) (hp : p.Valid) (hm : mH2O ∈ Icc 0 1)
    (hB : 0 < p.BT (p.composition mH2O)) (hT : p.CT (p.composition mH2O) < T) :
    p.η0 * 10 ^ p.AT < p.η T mH2O := by
  simp only [giordano_eq p T hm, vft_real _ _ _ hT]
  have := div_pos hB (sub_pos.2 hT)
  exact mul_lt_mul_of_pos_left (ten_pow_lt.2 (lt_max_of_lt_right (by linarith))) hp.η0

/-- Invariant: above the pole the viscosity is continuous in temperature, also where it reaches the
floor `10⁻⁶ η₀`, which it does with `AT < -6`. This holds for every accepted parameter set. -/
theorem giordano_continuousOn (p : Giordano ℝ) (mH2O : ℝ) (_hp : p.Valid) (hm : mH2O ∈ Icc 0 1) :
    ContinuousOn (fun T => p.η T mH2O) (Ioi (p.CT (p.composition mH2O))) := by
  refine ContinuousOn.congr (f := fun T => p.η0 * 10 ^ max (-6) (p.AT +
    p.BT (p.composition mH2O) / (T - p.CT (p.composition mH2O)))) ?_ fun T hT =>
      (giordano_eq p T hm).trans (vft_real _ _ _ hT)
  refine continuousOn_const.mul (ten_pow_continuous.comp_continuousOn
    (continuous_max.comp_continuousOn (continuousOn_const.prodMk (continuousOn_const.add
      (continuousOn_const.div (continuousOn_id.sub continuousOn_const) fun T hT => ?_)))))
  exact (sub_pos.2 hT).ne'

private theorem defaultGiordano_valid : (defaultGiordano : Giordano ℝ).Valid := by
  refine ⟨⟨fun i => ?_, ⟨0, by decide, ?_⟩, ?_⟩, fun i => ?_, ?_⟩
  · fin_cases i <;> norm_num [defaultGiordano]
  · norm_num [defaultGiordano]
  · norm_num [defaultGiordano]
  · fin_cases i <;> norm_num [defaultGiordano]
  · norm_num [defaultGiordano]

private theorem default_composition :
    (defaultGiordano : Giordano ℝ).composition (1 / 100) = defaultGiordano.oxd := by
  simp [Giordano.composition, defaultGiordano]

private theorem default_BT_pos :
    0 < (defaultGiordano : Giordano ℝ).BT (defaultGiordano.composition (1 / 100)) := by
  rw [default_composition]
  have h8 : (3 : ℝ) < molePercent defaultGiordano.oxd defaultGiordano.MW 8 := by
    norm_num [molePercent, normalized, sum9, sum8, defaultGiordano]
  have hl := Real.log_nonneg (show (1 : ℝ) ≤ 1 + molePercent defaultGiordano.oxd
    defaultGiordano.MW 8 by linarith)
  simp only [Giordano.BT, btOfMole, log_real]
  generalize Real.log (1 + molePercent defaultGiordano.oxd defaultGiordano.MW 8) = l at hl
  norm_num [molePercent, normalized, sum9, sum8, defaultGiordano]
  linarith

private theorem default_CT_lt :
    (defaultGiordano : Giordano ℝ).CT (defaultGiordano.composition (1 / 100)) < 500 := by
  rw [default_composition]
  have h8 : (3 : ℝ) < molePercent defaultGiordano.oxd defaultGiordano.MW 8 := by
    norm_num [molePercent, normalized, sum9, sum8, defaultGiordano]
  have hl : (1.386 : ℝ) < Real.log (1 + molePercent defaultGiordano.oxd defaultGiordano.MW 8) := by
    refine lt_of_lt_of_le ?_ (Real.log_le_log (show (0 : ℝ) < 4 by norm_num) (by linarith))
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
    have := Real.log_two_gt_d9
    norm_num at this ⊢
    linarith
  simp only [Giordano.CT, ctOfMole, log_real]
  generalize Real.log (1 + molePercent defaultGiordano.oxd defaultGiordano.MW 8) = l at hl
  norm_num [molePercent, normalized, sum9, sum8, defaultGiordano] at hl ⊢
  linarith

/-- "The law describes melts at `T > CT`. There, with `BT > 0` as in natural melts, the viscosity
decreases with temperature": the default melt, a hydrous N-MORB, has `BT > 0` and its pole below
500 K, so that its viscosity decreases with temperature from 500 K on. -/
theorem giordano_default_strictAntiOn :
    0 < (defaultGiordano : Giordano ℝ).BT defaultGiordano.oxd ∧
      StrictAntiOn (fun T => (defaultGiordano : Giordano ℝ).η T (defaultGiordano.oxd 8 / 100))
        (Ici 500) := by
  have h8 : (defaultGiordano : Giordano ℝ).oxd 8 / 100 = 1 / 100 := by simp [defaultGiordano]
  have hB := default_BT_pos
  refine ⟨by rwa [default_composition] at hB, ?_⟩
  rw [h8]
  refine (giordano_strictAntiOn _ _ defaultGiordano_valid (by norm_num) ?_ hB).mono
    fun T hT => lt_of_lt_of_le default_CT_lt hT
  norm_num [defaultGiordano]

/-! ### Stress and strain rate of both laws -/

/-- Invariant: above the pole the viscosity of both laws is positive, whatever the sign of `B` and
`BT`. -/
theorem law_viscosity_pos (l : Law ℝ) (hl : l.Valid) : 0 < l.η := by
  cases l with
  | linear p T =>
    simp only [Law.η, linear_real p hl.2]
    exact mul_pos hl.1.η0 (ten_pow_pos _)
  | giordano p T m =>
    simp only [Law.η, giordano_eq p T hl.2.2, vft_real _ _ _ hl.2.1]
    exact mul_pos hl.1.η0 (ten_pow_pos _)

/-- Invariant: `compute_εII` and `compute_τII` are inverses of each other, for both laws and any
stress and strain rate, above the pole. -/
theorem law_inverse (l : Law ℝ) (τ ε : ℝ) (hl : l.Valid) :
    l.εII (l.τII ε) = ε ∧ l.τII (l.εII τ) = τ := by
  have := law_viscosity_pos l hl
  simp only [Law.εII, Law.τII]
  constructor <;> field_simp

/-- Invariant: `dεII_dτII` and `dτII_dεII` are the derivatives of `compute_εII` and `compute_τII`,
for both laws and any stress and strain rate. -/
theorem law_derivatives (l : Law ℝ) (τ ε : ℝ) (_hl : l.Valid) :
    HasDerivAt l.εII (l.dεII_dτII τ) τ ∧ HasDerivAt l.τII (l.dτII_dεII ε) ε := by
  constructor
  · have h := (hasDerivAt_id τ).div_const (2 * l.η)
    rw [one_div] at h
    exact h
  · have h := (hasDerivAt_id ε).const_mul (2 * l.η)
    rw [mul_one] at h
    exact h

/-! ### Witnesses -/

private theorem basalt_valid : (⟨-9.6012, 13374, 307.8043, 1⟩ : Linear ℝ).Valid :=
  ⟨by norm_num⟩

theorem linear_strictAntiOn_witness : ∃ p : Linear ℝ, p.Valid ∧ 0 < p.B :=
  ⟨_, basalt_valid, by norm_num⟩

theorem linear_limits_witness : ∃ p : Linear ℝ, p.Valid ∧ 0 < p.B :=
  ⟨_, basalt_valid, by norm_num⟩

theorem linear_lower_bound_witness : ∃ (p : Linear ℝ) (T : ℝ), p.Valid ∧ 0 < p.B ∧ p.T0 < T :=
  ⟨_, 1273, basalt_valid, by norm_num⟩

theorem composition_normalized_witness :
    ∃ (w MW : Fin 9 → ℝ) (k : ℝ), ValidOxides w ∧ (∀ i, 0 < MW i) ∧ 0 < k :=
  ⟨_, _, 2, defaultGiordano_valid.oxd, defaultGiordano_valid.MW, by norm_num⟩

theorem giordano_water_override_witness :
    ∃ (p : Giordano ℝ) (T mH2O : ℝ), p.Valid ∧ mH2O ∈ Icc 0 1 ∧ p.CT (p.composition mH2O) < T :=
  ⟨_, _, 0.05, defaultGiordano_valid, by norm_num, lt_add_one _⟩

private theorem default_AT : -6 < (defaultGiordano : Giordano ℝ).AT := by
  norm_num [defaultGiordano]

theorem giordano_floor_witness :
    ∃ (p : Giordano ℝ) (T mH2O : ℝ), p.Valid ∧ mH2O ∈ Icc 0 1 ∧
      p.CT (p.composition mH2O) < T ∧ 0 < p.BT (p.composition mH2O) :=
  ⟨_, 1273, 1 / 100, defaultGiordano_valid, by norm_num, default_CT_lt.trans (by norm_num),
    default_BT_pos⟩

theorem giordano_strictAntiOn_witness :
    ∃ (p : Giordano ℝ) (mH2O : ℝ), p.Valid ∧ mH2O ∈ Icc 0 1 ∧ -6 ≤ p.AT ∧
      0 < p.BT (p.composition mH2O) :=
  ⟨_, 1 / 100, defaultGiordano_valid, by norm_num, default_AT.le, default_BT_pos⟩

theorem giordano_limits_witness :
    ∃ (p : Giordano ℝ) (mH2O : ℝ), p.Valid ∧ mH2O ∈ Icc 0 1 ∧ -6 ≤ p.AT ∧
      0 < p.BT (p.composition mH2O) :=
  giordano_strictAntiOn_witness

theorem giordano_lower_bound_witness :
    ∃ (p : Giordano ℝ) (T mH2O : ℝ), p.Valid ∧ mH2O ∈ Icc 0 1 ∧
      0 < p.BT (p.composition mH2O) ∧ p.CT (p.composition mH2O) < T :=
  ⟨_, _, 1 / 100, defaultGiordano_valid, by norm_num, default_BT_pos, lt_add_one _⟩

theorem giordano_continuousOn_witness :
    ∃ (p : Giordano ℝ) (mH2O : ℝ), p.Valid ∧ mH2O ∈ Icc 0 1 :=
  ⟨_, 1 / 100, defaultGiordano_valid, by norm_num⟩

theorem law_viscosity_pos_witness : ∃ l : Law ℝ, l.Valid :=
  ⟨.linear ⟨-9.6012, 13374, 307.8043, 1⟩ 1273, basalt_valid, by norm_num⟩

theorem law_inverse_witness : ∃ (l : Law ℝ) (_τ _ε : ℝ), l.Valid :=
  law_viscosity_pos_witness.imp fun _ h => ⟨1, 1, h⟩

theorem law_derivatives_witness : ∃ (l : Law ℝ) (_τ _ε : ℝ), l.Valid :=
  law_viscosity_pos_witness.imp fun _ h => ⟨1, 1, h⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``linear_strictAntiOn, id := "meltviscosity-linear-decreasing" },
  { thm := ``linear_limits, id := "meltviscosity-linear-limits" },
  { thm := ``linear_lower_bound, id := "meltviscosity-linear-lower-bound" },
  { thm := ``composition_normalized, id := "meltviscosity-giordano-composition" },
  { thm := ``giordano_water_override, id := "meltviscosity-giordano-water-override" },
  { thm := ``giordano_floor, id := "meltviscosity-giordano-floor" },
  { thm := ``giordano_strictAntiOn, id := "meltviscosity-giordano-decreasing" },
  { thm := ``giordano_limits, id := "meltviscosity-giordano-limits" },
  { thm := ``giordano_lower_bound, id := "meltviscosity-giordano-lower-bound" },
  { thm := ``giordano_continuousOn, id := "meltviscosity-giordano-continuous" },
  { thm := ``giordano_default_strictAntiOn, id := "meltviscosity-giordano-default-decreasing" },
  { thm := ``law_viscosity_pos, id := "meltviscosity-positive" },
  { thm := ``law_inverse, id := "meltviscosity-inverse" },
  { thm := ``law_derivatives, id := "meltviscosity-derivatives" }]

end GeoParamsSpec.MeltViscosity

end
