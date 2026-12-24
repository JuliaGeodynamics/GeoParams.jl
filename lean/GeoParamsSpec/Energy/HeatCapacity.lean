module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.MeasureTheory.Integral.DivergenceTheorem

/-!
# Heat capacity and enthalpy

Specification of `T_HeatCapacity_Whittington`, `T_HeatCapacity_Moitra`,
`T_HeatCapacity_Moitra_smoothed`, `ThreePhase_HeatCapacity`, `Latent_HeatCapacity` and
`compute_enthalpy` in `src/Energy/HeatCapacity.jl`.

The constructors reject `molmass ≤ 0` and `ΔTg ≤ 0` with an `ArgumentError`. Temperatures are in K,
so the theorems assume `0 < T`: at `T = 0` Julia divides by zero.

Where `ThreePhase_HeatCapacity` returns `NaN`, `threePhase` returns `0 / 0`: that is `NaN` in
`Float` and a meaningless `0` in `ℝ`, so every theorem about it assumes valid phase fractions.
-/

@[expose] public section

namespace GeoParamsSpec.HeatCapacity

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- The fields of `T_HeatCapacity_Whittington` -/
structure Whittington (α : Type) where
  a0 : α
  a1 : α
  b0 : α
  b1 : α
  c0 : α
  c1 : α
  molmass : α
  Tcutoff : α

/-- `T_HeatCapacity_Whittington()` -/
def whittingtonDefault : Whittington α where
  a0 := 1995 / 10
  a1 := 22932 / 100
  b0 := 857 / 10000
  b1 := 323 / 10000
  c0 := 5000000
  c1 := 479 / 10000000
  molmass := 22178 / 100000
  Tcutoff := 846

/-- `compute_heatcapacity(p::T_HeatCapacity_Whittington; T)` -/
def Whittington.cp (p : Whittington α) (T : α) : α :=
  if le T p.Tcutoff then (p.a0 + p.b0 * T - p.c0 / (T * T)) / p.molmass
  else (p.a1 + p.b1 * T - p.c1 / (T * T)) / p.molmass

/-- `_two_branch_enthalpy(low, high, Tb, T)` -/
def twoBranch (low high : α → α) (Tb T : α) : α :=
  if le T Tb then low T
  else if lt 0 Tb then low Tb + high T - high Tb
  else high T

/-- `compute_enthalpy(p::T_HeatCapacity_Whittington; T)` -/
def Whittington.enthalpy (p : Whittington α) (T : α) : α :=
  twoBranch (fun T => (p.a0 * T + p.b0 * (T * T) / 2 + p.c0 / T) / p.molmass)
    (fun T => (p.a1 * T + p.b1 * (T * T) / 2 + p.c1 / T) / p.molmass) p.Tcutoff T

/-- The fields of `T_HeatCapacity_Moitra` -/
structure Moitra (α : Type) where
  a0 : α
  b0 : α
  c0 : α
  d0 : α
  a1 : α
  b1 : α
  Tg : α

/-- `T_HeatCapacity_Moitra()` -/
def moitraDefault : Moitra α where
  a0 := 2020
  b0 := -(133 / 1000)
  c0 := 4540000
  d0 := -21100
  a1 := 2150
  b1 := -(5 / 10)
  Tg := 1000

/-- The branch `T < Tg` of `T_HeatCapacity_Moitra` -/
def Moitra.glass (p : Moitra α) (T : α) : α := p.a0 + p.b0 * T + p.c0 / (T * T) + p.d0 / sqrt T

/-- The branch `T ≥ Tg` of `T_HeatCapacity_Moitra` -/
def Moitra.melt (p : Moitra α) (T : α) : α := p.a1 + p.b1 * T

/-- `compute_heatcapacity(p::T_HeatCapacity_Moitra; T)` -/
def Moitra.cp (p : Moitra α) (T : α) : α := if lt T p.Tg then p.glass T else p.melt T

/-- `compute_enthalpy(p::T_HeatCapacity_Moitra; T)` -/
def Moitra.enthalpy (p : Moitra α) (T : α) : α :=
  twoBranch (fun T => p.a0 * T + p.b0 * (T * T) / 2 - p.c0 / T + 2 * p.d0 * sqrt T)
    (fun T => p.a1 * T + p.b1 * (T * T) / 2) p.Tg T

/-- `smooth_step(θ)` -/
def logistic (θ : α) : α :=
  let e := exp (if lt 0 θ then -θ else θ)
  (if lt 0 θ then 1 else e) / (1 + e)

/-- The weight `H` of the melt branch in `T_HeatCapacity_Moitra_smoothed` -/
def smoothStep (Tg ΔTg T : α) : α := logistic (4 * (T - Tg) / ΔTg)

/-- `compute_heatcapacity(::T_HeatCapacity_Moitra_smoothed; T)`, with the fields `p` and `ΔTg` -/
def Moitra.cpSmoothed (p : Moitra α) (ΔTg T : α) : α :=
  (1 - smoothStep p.Tg ΔTg T) * p.glass T + smoothStep p.Tg ΔTg T * p.melt T

/-- `compute_heatcapacity(::ThreePhase_HeatCapacity; ϕ_gas, ϕ_x)` for the densities and heat
capacities that the sub-laws return -/
def threePhase (ρm ρx ρg cm cx cg ϕg ϕx : α) : α :=
  let ϕm := 1 - (ϕx + ϕg)
  if le 0 ϕx && le 0 ϕg && le 0 ϕm then
    let ρcp := ϕm * ρm * cm + ϕx * ρx * cx
    let ρ := ϕm * ρm + ϕx * ρx
    if isZero ϕg then ρcp / ρ else (ρcp + ϕg * ρg * cg) / (ρ + ϕg * ρg)
  else 0 / 0

/-- `ThreePhase_Density(...)(; ϕ_gas, ϕ_x)` for the densities that the sub-laws return -/
def threePhaseDensity (ρm ρx ρg ϕg ϕx : α) : α :=
  (1 - ϕx - ϕg) * ρm + ϕg * (if isZero ϕg then 0 else ρg) + ϕx * ρx

/-- `compute_heatcapacity(::Latent_HeatCapacity; dϕdT)`, where the wrapped law returns `cp`. `none`
stands for a call without `dϕdT`. -/
def latent (QL cp : α) (dϕdT : Option α) : α :=
  match dϕdT with
  | none => cp
  | some d => cp + QL * d

/-- `compute_enthalpy(::Latent_HeatCapacity; dϕdT)`, where the enthalpy of the wrapped law is `h` -/
def latentEnthalpy (h : α) (_dϕdT : Option α) : α := h

end Generic

/-! ## Theorems over ℝ -/

section Real

open Set MeasureTheory

/-! ### Two branches -/

private theorem twoBranch_low {low high : ℝ → ℝ} {Tb T : ℝ} (h : T ≤ Tb) :
    twoBranch low high Tb T = low T := by simp [twoBranch, h]

private theorem twoBranch_high {low high : ℝ → ℝ} {Tb T : ℝ} (h : Tb < T) :
    twoBranch low high Tb T = high T + if 0 < Tb then low Tb - high Tb else 0 := by
  simp only [twoBranch, Scalar.le_real, Scalar.lt_real, decide_eq_true_eq, not_le.2 h, ite_false]
  split_ifs <;> ring

private theorem twoBranch_hasDerivAt {low high cl ch : ℝ → ℝ} {Tb T : ℝ} (hT : 0 < T)
    (hl : ∀ T, 0 < T → HasDerivAt low (cl T) T) (hh : ∀ T, 0 < T → HasDerivAt high (ch T) T)
    (hne : T ≠ Tb) :
    HasDerivAt (twoBranch low high Tb) (if T ≤ Tb then cl T else ch T) T := by
  rcases lt_or_gt_of_ne hne with h | h
  · rw [ite_eq_left h.le]
    refine (hl T hT).congr_of_eventuallyEq ?_
    filter_upwards [Iio_mem_nhds h] with x hx using twoBranch_low (le_of_lt hx)
  · rw [ite_eq_right (not_le.2 h)]
    refine ((hh T hT).add_const (if 0 < Tb then low Tb - high Tb else 0)).congr_of_eventuallyEq ?_
    filter_upwards [Ioi_mem_nhds h] with x hx using twoBranch_high hx

private theorem twoBranch_continuousOn {low high : ℝ → ℝ} {Tb : ℝ}
    (hl : ContinuousOn low (Ioi 0)) (hh : ContinuousOn high (Ioi 0)) :
    ContinuousOn (twoBranch low high Tb) (Ioi 0) := by
  by_cases hb : 0 < Tb
  · have : twoBranch low high Tb =
        fun T => if T ≤ Tb then low T else high T + (low Tb - high Tb) := by
      funext T
      split_ifs with h
      · exact twoBranch_low h
      · rw [twoBranch_high (not_le.1 h), ite_eq_left hb]
    rw [this]
    refine ContinuousOn.if ?_ ?_ ?_
    · rintro a ⟨_, ha⟩
      have : a = Tb := by
        have := frontier_le_subset_eq continuous_id continuous_const ha
        simpa using this
      subst this; ring
    · exact hl.mono inter_subset_left
    · exact (hh.add continuousOn_const).mono inter_subset_left
  · refine hh.congr fun T hT => ?_
    rw [twoBranch_high ((not_lt.1 hb).trans_lt hT), ite_eq_right hb, add_zero]

/-- The enthalpy difference is the integral of a heat capacity with one jump. -/
private theorem integral_eq {h cp cl ch : ℝ → ℝ} {Tb T1 T2 : ℝ} (h1 : 0 < T1) (h2 : 0 < T2)
    (hc : ContinuousOn h (Ioi 0)) (hd : ∀ T, 0 < T → T ≠ Tb → HasDerivAt h (cp T) T)
    (hl : ContinuousOn cl (Ioi 0)) (hh : ContinuousOn ch (Ioi 0))
    (hcp : ∀ T, T ≠ Tb → cp T = if T ≤ Tb then cl T else ch T) :
    ∫ T in T1..T2, cp T = h T2 - h T1 := by
  have hsub : uIcc T1 T2 ⊆ Ioi 0 := fun x hx => (lt_min h1 h2).trans_le hx.1
  refine integral_eq_of_hasDerivAt_off_countable h cp (countable_singleton Tb) (hc.mono hsub)
    (fun x hx => hd x ((lt_min h1 h2).trans hx.1.1) hx.2) ?_
  have hi : IntervalIntegrable (fun T => (Iic Tb).indicator cl T + (Ioi Tb).indicator ch T)
      volume T1 T2 := by
    refine IntervalIntegrable.add ?_ ?_
    · have := (hl.mono hsub).intervalIntegrable (μ := volume)
      exact ⟨this.1.indicator measurableSet_Iic, this.2.indicator measurableSet_Iic⟩
    · have := (hh.mono hsub).intervalIntegrable (μ := volume)
      exact ⟨this.1.indicator measurableSet_Ioi, this.2.indicator measurableSet_Ioi⟩
  refine hi.congr_ae ?_
  refine ae_restrict_of_ae ?_
  filter_upwards [compl_mem_ae_iff.2 (measure_singleton Tb)] with T hT
  rw [hcp T hT]
  by_cases h : T ≤ Tb
  · simp [indicator, h, not_lt.2 h]
  · simp [indicator, h, not_le.1 h]

/-! ### Whittington et al. (2009) -/

private theorem whittington_low_hasDerivAt (a b c m : ℝ) {T : ℝ} (hT : 0 < T) :
    HasDerivAt (fun T => (a * T + b * (T * T) / 2 + c / T) / m)
      ((a + b * T - c / (T * T)) / m) T := by
  have hi := hasDerivAt_id' T
  convert (((hi.const_mul a).add (((hi.mul hi).const_mul b).div_const 2)).add
    ((hasDerivAt_const T c).div hi hT.ne')).div_const m using 1
  field_simp; ring

private theorem whittington_cp_eq (p : Whittington ℝ) (T : ℝ) :
    p.cp T = if T ≤ p.Tcutoff then (p.a0 + p.b0 * T - p.c0 / (T * T)) / p.molmass
      else (p.a1 + p.b1 * T - p.c1 / (T * T)) / p.molmass := by
  simp [Whittington.cp]

/-- "the specific enthalpy [...]: the integral of `Cp` over temperature": `dh/dT = Cp` in both
branches. At the cutoff `Cp` jumps, so `h` has no derivative there. -/
theorem whittington_enthalpy_hasDerivAt (p : Whittington ℝ) (T : ℝ) (_hm : 0 < p.molmass)
    (hT : 0 < T) (hne : T ≠ p.Tcutoff) : HasDerivAt p.enthalpy (p.cp T) T := by
  rw [whittington_cp_eq]
  exact twoBranch_hasDerivAt hT (fun _ h => whittington_low_hasDerivAt _ _ _ _ h)
    (fun _ h => whittington_low_hasDerivAt _ _ _ _ h) hne

/-- "the integral of each temperature branch, joined continuously at the cutoff [...]
temperature" -/
theorem whittington_enthalpy_continuousOn (p : Whittington ℝ) (_hm : 0 < p.molmass) :
    ContinuousOn p.enthalpy (Ioi 0) :=
  twoBranch_continuousOn
    (fun _ h => (whittington_low_hasDerivAt _ _ _ _ h).continuousAt.continuousWithinAt)
    (fun _ h => (whittington_low_hasDerivAt _ _ _ _ h).continuousAt.continuousWithinAt)

/-- "`h(T2) - h(T1)` is the heat per unit mass that raises the temperature from `T1` to `T2`", also
across the cutoff temperature -/
theorem whittington_enthalpy_integral (p : Whittington ℝ) (T1 T2 : ℝ) (hm : 0 < p.molmass)
    (h1 : 0 < T1) (h2 : 0 < T2) :
    ∫ T in T1..T2, p.cp T = p.enthalpy T2 - p.enthalpy T1 := by
  have hc : ∀ a b c : ℝ, ContinuousOn (fun T : ℝ => (a + b * T - c / (T * T)) / p.molmass)
      (Ioi 0) := fun a b c => by
    refine ((continuousOn_const.add (continuousOn_const.mul continuousOn_id)).sub
      (continuousOn_const.div (continuousOn_id.mul continuousOn_id) fun x hx => ?_)).div_const _
    exact (mul_pos hx hx).ne'
  exact integral_eq h1 h2 (whittington_enthalpy_continuousOn p hm)
    (fun T hT hne => whittington_enthalpy_hasDerivAt p T hm hT hne) (hc _ _ _) (hc _ _ _)
    fun T _ => whittington_cp_eq p T

/-- Invariant: with the default parameters `Cp` is positive at and above 298 K. -/
theorem whittington_default_pos (T : ℝ) (hT : 298 ≤ T) :
    0 < (whittingtonDefault : Whittington ℝ).cp T := by
  have h0 : 0 < T := by linarith
  have hsq : (298 : ℝ) * 298 ≤ T * T := by nlinarith
  rw [whittington_cp_eq]
  split_ifs <;> simp only [whittingtonDefault]
  · have : 5000000 / (T * T) ≤ 5000000 / (298 * 298) := by gcongr
    have h2 : (5000000 : ℝ) / (298 * 298) < 60 := by norm_num
    refine div_pos ?_ (by norm_num); linarith
  · have : (479 / 10000000 : ℝ) / (T * T) ≤ (479 / 10000000) / (298 * 298) := by gcongr
    have h2 : (479 / 10000000 : ℝ) / (298 * 298) < 1 := by norm_num
    refine div_pos ?_ (by norm_num); linarith

/-! ### Moitra et al. (2018) -/

private theorem glass_hasDerivAt (p : Moitra ℝ) {T : ℝ} (hT : 0 < T) :
    HasDerivAt (fun T => p.a0 * T + p.b0 * (T * T) / 2 - p.c0 / T + 2 * p.d0 * √T)
      (p.glass T) T := by
  have hi := hasDerivAt_id' T
  have hs := Real.sqrt_pos.2 hT
  convert (((hi.const_mul p.a0).add (((hi.mul hi).const_mul p.b0).div_const 2)).sub
    ((hasDerivAt_const T p.c0).div hi hT.ne')).add
      ((Real.hasDerivAt_sqrt hT.ne').const_mul (2 * p.d0)) using 1
  simp only [Moitra.glass, Scalar.sqrt_real]
  field_simp; ring

private theorem melt_hasDerivAt (p : Moitra ℝ) (T : ℝ) :
    HasDerivAt (fun T => p.a1 * T + p.b1 * (T * T) / 2) (p.melt T) T := by
  have hi := hasDerivAt_id' T
  convert (hi.const_mul p.a1).add (((hi.mul hi).const_mul p.b1).div_const 2) using 1
  simp only [Moitra.melt]; ring

private theorem glass_continuousOn (p : Moitra ℝ) : ContinuousOn p.glass (Ioi 0) := by
  have h : ∀ x ∈ Ioi (0 : ℝ), x * x ≠ 0 := fun x hx => (mul_pos hx hx).ne'
  have hs : ∀ x ∈ Ioi (0 : ℝ), √x ≠ 0 := fun x hx => (Real.sqrt_pos.2 hx).ne'
  change ContinuousOn (fun T => p.a0 + p.b0 * T + p.c0 / (T * T) + p.d0 / √T) _
  exact ((continuousOn_const.add (continuousOn_const.mul continuousOn_id)).add
    (continuousOn_const.div (continuousOn_id.mul continuousOn_id) h)).add
    (continuousOn_const.div Real.continuous_sqrt.continuousOn hs)

private theorem melt_continuous (p : Moitra ℝ) : Continuous p.melt := by
  change Continuous fun T => p.a1 + p.b1 * T
  fun_prop

private theorem moitra_cp_eq (p : Moitra ℝ) {T : ℝ} (hne : T ≠ p.Tg) :
    p.cp T = if T ≤ p.Tg then p.glass T else p.melt T := by
  simp only [Moitra.cp, Scalar.lt_real, decide_eq_true_eq, le_iff_lt_or_eq, hne, or_false]

/-- "the specific enthalpy [...]: the integral of `Cp` over temperature": `dh/dT = Cp` in both
branches. At `Tg` `Cp` jumps, so `h` has no derivative there. -/
theorem moitra_enthalpy_hasDerivAt (p : Moitra ℝ) (T : ℝ) (hT : 0 < T) (hne : T ≠ p.Tg) :
    HasDerivAt p.enthalpy (p.cp T) T := by
  rw [moitra_cp_eq p hne]
  exact twoBranch_hasDerivAt hT (fun _ h => glass_hasDerivAt p h)
    (fun T _ => melt_hasDerivAt p T) hne

/-- "the integral of each temperature branch, joined continuously at the [...] glass-transition
temperature" -/
theorem moitra_enthalpy_continuousOn (p : Moitra ℝ) : ContinuousOn p.enthalpy (Ioi 0) :=
  twoBranch_continuousOn
    (fun _ h => (glass_hasDerivAt p h).continuousAt.continuousWithinAt)
    (fun T _ => (melt_hasDerivAt p T).continuousAt.continuousWithinAt)

/-- "`h(T2) - h(T1)` is the heat per unit mass that raises the temperature from `T1` to `T2`", also
across the glass transition -/
theorem moitra_enthalpy_integral (p : Moitra ℝ) (T1 T2 : ℝ) (h1 : 0 < T1) (h2 : 0 < T2) :
    ∫ T in T1..T2, p.cp T = p.enthalpy T2 - p.enthalpy T1 :=
  integral_eq h1 h2 (moitra_enthalpy_continuousOn p)
    (fun T hT hne => moitra_enthalpy_hasDerivAt p T hT hne) (glass_continuousOn p)
    (melt_continuous p).continuousOn fun _ hne => moitra_cp_eq p hne

/-- "The fit is calibrated on laser-flash data between 298 and 1273 K": the default `Cp` is positive
there. -/
theorem moitra_default_pos (T : ℝ) (h1 : 298 ≤ T) (h2 : T ≤ 1273) :
    0 < (moitraDefault : Moitra ℝ).cp T := by
  have h0 : 0 < T := by linarith
  simp only [Moitra.cp, Moitra.glass, Moitra.melt, moitraDefault, Scalar.lt_real,
    decide_eq_true_eq, Scalar.sqrt_real]
  split_ifs with h
  · have hs : (17 : ℝ) ≤ √T := Real.le_sqrt_of_sq_le (by linarith)
    have h3 : (21100 : ℝ) / √T ≤ 21100 / 17 := by gcongr
    have h4 : (21100 : ℝ) / 17 < 1242 := by norm_num
    have h5 : 0 < 4540000 / (T * T) := by positivity
    rw [neg_div]; linarith
  · linarith

/-- "[the fit] jumps at ``T_g``": from below, the default `Cp` tends to a value between 1224 and
1225 J/kg/K, and at `Tg` it is 1650 J/kg/K. -/
theorem moitra_default_jump : ∃ L ∈ Ioo (1224 : ℝ) 1225,
    Filter.Tendsto (moitraDefault : Moitra ℝ).cp (nhdsWithin 1000 (Iio 1000)) (nhds L) ∧
      (moitraDefault : Moitra ℝ).cp 1000 = 1650 := by
  refine ⟨(moitraDefault : Moitra ℝ).glass 1000, ?_, ?_, ?_⟩
  · have h1 : (31.615 : ℝ) < √1000 := Real.lt_sqrt_of_sq_lt (by norm_num)
    have h2 : √1000 < (31.63 : ℝ) := (Real.sqrt_lt' (by norm_num)).2 (by norm_num)
    have h0 : 0 < √(1000 : ℝ) := by positivity
    have h3 : (21100 : ℝ) / √1000 < 667.45 := by rw [div_lt_iff₀ h0]; linarith
    have h4 : (667 : ℝ) < 21100 / √1000 := by rw [lt_div_iff₀ h0]; linarith
    simp only [Moitra.glass, moitraDefault, Scalar.sqrt_real, neg_div]
    constructor <;> norm_num at h3 h4 ⊢ <;> linarith
  · have hc : ContinuousAt (moitraDefault : Moitra ℝ).glass 1000 :=
      (glass_continuousOn _).continuousAt (Ioi_mem_nhds (by norm_num))
    refine (hc.tendsto.mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with T hT
    have : T < 1000 := hT
    simp [Moitra.cp, moitraDefault, this]
  · norm_num [Moitra.cp, Moitra.melt, moitraDefault]

/-- "``c_p`` decreases above ``T_g``" with the default parameters. -/
theorem moitra_default_strictAntiOn :
    StrictAntiOn (moitraDefault : Moitra ℝ).cp (Ici 1000) := by
  intro x hx y hy hxy
  have hx : (1000 : ℝ) ≤ x := hx
  have hy : (1000 : ℝ) ≤ y := hy
  simp only [Moitra.cp, Moitra.melt, moitraDefault, Scalar.lt_real, decide_eq_true_eq,
    not_lt.2 hx, not_lt.2 hy, ite_false]
  linarith

/-! ### Smoothed glass transition -/

private theorem smoothStep_eq (Tg ΔTg T : ℝ) :
    smoothStep Tg ΔTg T = 1 / (1 + Real.exp (-4 * (T - Tg) / ΔTg)) := by
  have h : -4 * (T - Tg) / ΔTg = -(4 * (T - Tg) / ΔTg) := by ring
  rw [h, smoothStep, logistic]
  generalize 4 * (T - Tg) / ΔTg = θ
  simp only [Scalar.lt_real, Scalar.exp_real, decide_eq_true_eq]
  split_ifs
  · rfl
  · rw [Real.exp_neg]
    have := Real.exp_pos θ
    field_simp
    ring

/-- "``H = 1 / (1 + exp(-4 (T - T_g)/ΔT_g))``": both branches of the code, which avoids large
exponentials, give the documented weight. -/
theorem smoothStep_formula (Tg ΔTg T : ℝ) (_hΔ : 0 < ΔTg) :
    smoothStep Tg ΔTg T = 1 / (1 + Real.exp (-4 * (T - Tg) / ΔTg)) := smoothStep_eq Tg ΔTg T

private theorem smoothStep_mem (Tg ΔTg T : ℝ) : smoothStep Tg ΔTg T ∈ Ioo (0 : ℝ) 1 := by
  have := Real.exp_pos (-4 * (T - Tg) / ΔTg)
  rw [smoothStep_eq]
  exact ⟨by positivity, by rw [div_lt_one (by positivity)]; linarith⟩

/-- The smoothed law lies between the glass and the melt branch and equals their mean at `Tg`. -/
theorem smoothed_between (p : Moitra ℝ) (ΔTg T : ℝ) (_hΔ : 0 < ΔTg) (_hT : 0 < T)
    (_hTg : 0 < p.Tg) :
    p.cpSmoothed ΔTg T ∈ uIcc (p.glass T) (p.melt T) ∧
      p.cpSmoothed ΔTg p.Tg = (p.glass p.Tg + p.melt p.Tg) / 2 := by
  obtain ⟨h0, h1⟩ := smoothStep_mem p.Tg ΔTg T
  constructor
  · rw [← segment_eq_uIcc]
    exact ⟨1 - smoothStep p.Tg ΔTg T, smoothStep p.Tg ΔTg T, by linarith, h0.le, by ring, rfl⟩
  · have : smoothStep p.Tg ΔTg p.Tg = 1 / 2 := by rw [smoothStep_eq]; norm_num
    rw [Moitra.cpSmoothed, this]; ring

/-- "with the jump at ``T_g`` replaced by a smooth transition" -/
theorem smoothed_continuousOn (p : Moitra ℝ) (ΔTg : ℝ) (_hΔ : 0 < ΔTg) :
    ContinuousOn (p.cpSmoothed ΔTg) (Ioi 0) := by
  have hH : Continuous (smoothStep p.Tg ΔTg) := by
    rw [funext (smoothStep_eq p.Tg ΔTg)]
    refine continuous_const.div (by fun_prop) fun T => ?_
    have := Real.exp_pos (-4 * (T - p.Tg) / ΔTg); positivity
  change ContinuousOn (fun T => (1 - smoothStep p.Tg ΔTg T) * p.glass T +
    smoothStep p.Tg ΔTg T * p.melt T) _
  exact ((continuous_const.sub hH).continuousOn.mul (glass_continuousOn p)).add
    (hH.continuousOn.mul (melt_continuous p).continuousOn)

private theorem exp_four : (54.5 : ℝ) < Real.exp 4 ∧ Real.exp 4 < 54.7 := by
  have h : Real.exp 4 = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
  have h1 := Real.exp_one_gt_d9
  have h2 := Real.exp_one_lt_d9
  rw [h]
  constructor
  · calc (54.5 : ℝ) < 2.7182818283 ^ 4 := by norm_num
      _ < _ := by gcongr
  · calc Real.exp 1 ^ 4 < 2.7182818286 ^ 4 := by gcongr
      _ < _ := by norm_num

/-- "[``H``] rises from 0.018 at ``T_g - ΔT_g`` to 0.982 at ``T_g + ΔT_g``": both values are met
within 0.0005, and `H` increases with temperature. -/
theorem smoothStep_width (Tg ΔTg : ℝ) (hΔ : 0 < ΔTg) :
    StrictMono (smoothStep Tg ΔTg) ∧ |smoothStep Tg ΔTg (Tg - ΔTg) - 0.018| < 0.0005 ∧
      |smoothStep Tg ΔTg (Tg + ΔTg) - 0.982| < 0.0005 := by
  obtain ⟨h1, h2⟩ := exp_four
  refine ⟨fun x y hxy => ?_, ?_, ?_⟩
  · rw [smoothStep_eq, smoothStep_eq]
    have : -4 * (y - Tg) / ΔTg < -4 * (x - Tg) / ΔTg := by
      gcongr ?_ / _
      linarith
    have := Real.exp_lt_exp.2 this
    have := Real.exp_pos (-4 * (y - Tg) / ΔTg)
    gcongr
  · have : -4 * (Tg - ΔTg - Tg) / ΔTg = 4 := by field_simp; ring
    rw [smoothStep_eq, this, abs_lt]
    constructor
    · rw [lt_sub_iff_add_lt, lt_div_iff₀ (by linarith)]; linarith
    · rw [sub_lt_iff_lt_add, div_lt_iff₀ (by linarith)]; linarith
  · have : -4 * (Tg + ΔTg - Tg) / ΔTg = -4 := by field_simp; ring
    have he : 1 / (1 + Real.exp (-4)) = 1 - 1 / (1 + Real.exp 4) := by
      rw [Real.exp_neg]; field_simp; ring
    rw [smoothStep_eq, this, he, abs_lt]
    have h3 : 1 / (1 + Real.exp 4) < 0.0181 := by rw [div_lt_iff₀ (by linarith)]; linarith
    have h4 : 0.0179 < 1 / (1 + Real.exp 4) := by rw [lt_div_iff₀ (by linarith)]; linarith
    constructor <;> linarith

private theorem exp_three : (20 : ℝ) < Real.exp 3 ∧ Real.exp 3 < 20.2 := by
  have h : Real.exp 3 = Real.exp 1 ^ 3 := by rw [← Real.exp_nat_mul]; norm_num
  have h1 := Real.exp_one_gt_d9
  have h2 := Real.exp_one_lt_d9
  rw [h]
  constructor
  · calc (20 : ℝ) < 2.7182818283 ^ 3 := by norm_num
      _ < _ := by gcongr
  · calc Real.exp 1 ^ 3 < 2.7182818286 ^ 3 := by gcongr
      _ < _ := by norm_num

/-- "[``H`` rises] from 5 % to 95 % over about ``1.5 ΔT_g``": at `T_g ∓ 0.75 ΔT_g`, `H` is
within 0.003 of these values. With "the default ``ΔT_g = 20`` K" this is "within about 15 K of
``T_g``". -/
theorem smoothStep_rise (Tg ΔTg : ℝ) (hΔ : 0 < ΔTg) :
    |smoothStep Tg ΔTg (Tg - 0.75 * ΔTg) - 0.05| < 0.003 ∧
      |smoothStep Tg ΔTg (Tg + 0.75 * ΔTg) - 0.95| < 0.003 := by
  obtain ⟨h1, h2⟩ := exp_three
  have h3 : 1 / (1 + Real.exp 3) < 0.048 := by rw [div_lt_iff₀ (by linarith)]; linarith
  have h4 : 0.047 < 1 / (1 + Real.exp 3) := by rw [lt_div_iff₀ (by linarith)]; linarith
  constructor
  · have : -4 * (Tg - 0.75 * ΔTg - Tg) / ΔTg = 3 := by field_simp; ring
    rw [smoothStep_eq, this, abs_lt]
    constructor <;> linarith
  · have : -4 * (Tg + 0.75 * ΔTg - Tg) / ΔTg = -3 := by field_simp; ring
    have he : 1 / (1 + Real.exp (-3)) = 1 - 1 / (1 + Real.exp 3) := by
      rw [Real.exp_neg]; field_simp; ring
    rw [smoothStep_eq, this, he, abs_lt]
    constructor <;> linarith

/-! ### Three phases -/

variable {ρm ρx ρg cm cx cg ϕg ϕx : ℝ}

/-- `ϕ_x ≥ 0`, `ϕ_gas ≥ 0` and `ϕ_x + ϕ_gas ≤ 1`, the domain of `ThreePhase_HeatCapacity` -/
abbrev ValidFractions (ϕg ϕx : ℝ) : Prop := 0 ≤ ϕx ∧ 0 ≤ ϕg ∧ ϕx + ϕg ≤ 1

private theorem threePhase_eq (h : ValidFractions ϕg ϕx) :
    threePhase ρm ρx ρg cm cx cg ϕg ϕx =
      ((1 - ϕx - ϕg) * ρm * cm + ϕx * ρx * cx + ϕg * ρg * cg) /
        ((1 - ϕx - ϕg) * ρm + ϕx * ρx + ϕg * ρg) := by
  obtain ⟨h1, h2, h3⟩ := h
  have h3' : 0 ≤ 1 - (ϕx + ϕg) := by linarith
  simp only [threePhase, Scalar.le_real, h1, h2, h3', decide_true, Bool.and_self, ite_true,
    Scalar.isZero_real, decide_eq_true_eq]
  split_ifs with h
  · simp [h]
  · rw [sub_sub]

private theorem mass_pos (h : ValidFractions ϕg ϕx) (hm : 0 < ρm) (hx : 0 < ρx) (hg : 0 < ρg) :
    0 < (1 - ϕx - ϕg) * ρm + ϕx * ρx + ϕg * ρg := by
  obtain ⟨h1, h2, h3⟩ := h
  have h3' : 0 ≤ 1 - ϕx - ϕg := by linarith
  rcases h1.eq_or_lt with h | h
  · rcases h2.eq_or_lt with h' | h'
    · rw [← h, ← h']; linarith
    · have := mul_pos h' hg; positivity
  · have := mul_pos h hx; positivity

/-- "``ρ c_p``, with ``ρ`` from `ThreePhase_Density`, is the volume-weighted sum of the phase values
``ρ_i c_{p,i}``", with and without gas. The phase densities are positive, and the fractions satisfy
"``ϕ_x ≥ 0``, ``ϕ_gas ≥ 0`` and ``ϕ_x + ϕ_gas ≤ 1``", without which the result is `NaN`. -/
theorem threePhase_volumetric (h : ValidFractions ϕg ϕx) (hm : 0 < ρm) (hx : 0 < ρx)
    (hg : 0 < ρg) :
    threePhaseDensity ρm ρx ρg ϕg ϕx * threePhase ρm ρx ρg cm cx cg ϕg ϕx =
      (1 - ϕx - ϕg) * (ρm * cm) + ϕx * (ρx * cx) + ϕg * (ρg * cg) := by
  have hρ : threePhaseDensity ρm ρx ρg ϕg ϕx = (1 - ϕx - ϕg) * ρm + ϕx * ρx + ϕg * ρg := by
    simp only [threePhaseDensity, Scalar.isZero_real, decide_eq_true_eq]
    split_ifs with h
    · simp [h]
    · ring
  rw [hρ, threePhase_eq h, mul_div_cancel₀ _ (mass_pos h hm hx hg).ne']
  ring

/-- Invariant: a mass-weighted mean lies between the smallest and the largest phase value. -/
theorem threePhase_between (lo hi : ℝ) (h : ValidFractions ϕg ϕx) (hm : 0 < ρm) (hx : 0 < ρx)
    (hg : 0 < ρg) (h1 : cm ∈ Icc lo hi) (h2 : cx ∈ Icc lo hi) (h3 : cg ∈ Icc lo hi) :
    threePhase ρm ρx ρg cm cx cg ϕg ϕx ∈ Icc lo hi := by
  have hM := mass_pos h hm hx hg
  rw [threePhase_eq h]
  obtain ⟨hx0, hg0, hs⟩ := h
  have wm : 0 ≤ (1 - ϕx - ϕg) * ρm := mul_nonneg (by linarith) hm.le
  have wx : 0 ≤ ϕx * ρx := by positivity
  have wg : 0 ≤ ϕg * ρg := by positivity
  constructor
  · rw [le_div_iff₀ hM]
    nlinarith [mul_le_mul_of_nonneg_left h1.1 wm, mul_le_mul_of_nonneg_left h2.1 wx,
      mul_le_mul_of_nonneg_left h3.1 wg]
  · rw [div_le_iff₀ hM]
    nlinarith [mul_le_mul_of_nonneg_left h1.2 wm, mul_le_mul_of_nonneg_left h2.2 wx,
      mul_le_mul_of_nonneg_left h3.2 wg]

/-- Invariant: a magma of one phase has the heat capacity of that phase. -/
theorem threePhase_pure (hm : 0 < ρm) (hx : 0 < ρx) (hg : 0 < ρg) :
    threePhase ρm ρx ρg cm cx cg 0 0 = cm ∧ threePhase ρm ρx ρg cm cx cg 0 1 = cx ∧
      threePhase ρm ρx ρg cm cx cg 1 0 = cg := by
  refine ⟨?_, ?_, ?_⟩ <;> rw [threePhase_eq (by norm_num [ValidFractions])] <;> field_simp <;> ring

/-! ### Latent heat -/

/-- "``C_p^new = C_p + ∂ϕ/∂T Q_L``" and "the latent heat `Q_L Δϕ` follows from the melt fraction":
where `h` is an enthalpy of the wrapped law and `ϕ` a melt fraction with slope `dϕdT`, the modified
heat capacity is the slope of `h + Q_L ϕ`. Without melt reaction it is the slope of `h`. -/
theorem latent_hasDerivAt (QL cp d T : ℝ) (h ϕ : ℝ → ℝ) (hh : HasDerivAt h cp T)
    (hϕ : HasDerivAt ϕ d T) :
    HasDerivAt (fun T => h T + QL * ϕ T) (latent QL cp (some d)) T ∧
      HasDerivAt h (latent QL cp none) T :=
  ⟨hh.add (hϕ.const_mul QL), hh⟩

/-- "the enthalpy of the wrapped law only. The latent heat `Q_L Δϕ` follows from the melt fraction,
which this law does not hold": the enthalpy of the law does not include the latent heat. Its slope
falls short of the heat capacity of the law by `Q_L dϕ/dT`. -/
theorem latentEnthalpy_hasDerivAt (QL cp d T : ℝ) (h : ℝ → ℝ) (hh : HasDerivAt h cp T) :
    HasDerivAt (fun T => latentEnthalpy (h T) (some d)) (latent QL cp (some d) - QL * d) T ∧
      HasDerivAt (fun T => latentEnthalpy (h T) none) (latent QL cp none) T := by
  refine ⟨?_, hh⟩
  simp only [latent, add_sub_cancel_right]
  exact hh

/-! ### The hypotheses can hold -/

theorem whittington_enthalpy_hasDerivAt_witness : ∃ (p : Whittington ℝ) (T : ℝ),
    0 < p.molmass ∧ 0 < T ∧ T ≠ p.Tcutoff :=
  ⟨whittingtonDefault, 900, by norm_num [whittingtonDefault], by norm_num,
    by norm_num [whittingtonDefault]⟩

theorem whittington_enthalpy_continuousOn_witness : ∃ p : Whittington ℝ, 0 < p.molmass :=
  ⟨whittingtonDefault, by norm_num [whittingtonDefault]⟩

theorem whittington_enthalpy_integral_witness : ∃ (p : Whittington ℝ) (T1 T2 : ℝ),
    0 < p.molmass ∧ 0 < T1 ∧ 0 < T2 :=
  ⟨whittingtonDefault, 700, 900, by norm_num [whittingtonDefault], by norm_num, by norm_num⟩

theorem whittington_default_pos_witness : ∃ T : ℝ, 298 ≤ T := ⟨900, by norm_num⟩

theorem moitra_enthalpy_hasDerivAt_witness : ∃ (p : Moitra ℝ) (T : ℝ), 0 < T ∧ T ≠ p.Tg :=
  ⟨moitraDefault, 900, by norm_num, by norm_num [moitraDefault]⟩

theorem moitra_enthalpy_integral_witness : ∃ (_p : Moitra ℝ) (T1 T2 : ℝ), 0 < T1 ∧ 0 < T2 :=
  ⟨moitraDefault, 900, 1100, by norm_num, by norm_num⟩

theorem moitra_default_pos_witness : ∃ T : ℝ, 298 ≤ T ∧ T ≤ 1273 := ⟨900, by norm_num, by norm_num⟩

theorem smoothed_between_witness : ∃ (p : Moitra ℝ) (ΔTg T : ℝ), 0 < ΔTg ∧ 0 < T ∧ 0 < p.Tg :=
  ⟨moitraDefault, 20, 1000, by norm_num, by norm_num, by norm_num [moitraDefault]⟩

theorem smoothed_continuousOn_witness : ∃ (_p : Moitra ℝ) (ΔTg : ℝ), 0 < ΔTg :=
  ⟨moitraDefault, 20, by norm_num⟩

theorem smoothStep_formula_witness : ∃ _Tg ΔTg _T : ℝ, 0 < ΔTg :=
  ⟨1000, 20, 900, by norm_num⟩

theorem smoothStep_width_witness : ∃ _Tg ΔTg : ℝ, 0 < ΔTg := ⟨1000, 20, by norm_num⟩

theorem smoothStep_rise_witness : ∃ _Tg ΔTg : ℝ, 0 < ΔTg := ⟨1000, 20, by norm_num⟩

theorem threePhase_volumetric_witness : ∃ ρm ρx ρg _cm _cx _cg ϕg ϕx : ℝ,
    ValidFractions ϕg ϕx ∧ 0 < ρm ∧ 0 < ρx ∧ 0 < ρg :=
  ⟨2300, 2600, 10, 1600, 1200, 3880, 0.1, 0.2, by norm_num [ValidFractions], by norm_num,
    by norm_num, by norm_num⟩

theorem threePhase_between_witness : ∃ ρm ρx ρg cm cx cg ϕg ϕx lo hi : ℝ,
    ValidFractions ϕg ϕx ∧ 0 < ρm ∧ 0 < ρx ∧ 0 < ρg ∧ cm ∈ Icc lo hi ∧ cx ∈ Icc lo hi ∧
      cg ∈ Icc lo hi :=
  ⟨2300, 2600, 10, 1600, 1200, 3880, 0.1, 0.2, 1200, 3880, by norm_num [ValidFractions],
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

theorem threePhase_pure_witness : ∃ ρm ρx ρg _cm _cx _cg : ℝ, 0 < ρm ∧ 0 < ρx ∧ 0 < ρg :=
  ⟨2300, 2600, 10, 1600, 1200, 3880, by norm_num, by norm_num, by norm_num⟩

theorem latent_hasDerivAt_witness : ∃ (_QL cp d T : ℝ) (h ϕ : ℝ → ℝ),
    HasDerivAt h cp T ∧ HasDerivAt ϕ d T :=
  ⟨400000, 1, 1, 900, id, id, hasDerivAt_id _, hasDerivAt_id _⟩

theorem latentEnthalpy_hasDerivAt_witness : ∃ (_QL cp _d T : ℝ) (h : ℝ → ℝ), HasDerivAt h cp T :=
  ⟨400000, 1, 1, 900, id, hasDerivAt_id _⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``whittington_enthalpy_hasDerivAt, id := "heatcapacity-whittington-enthalpy-slope" },
  { thm := ``whittington_enthalpy_continuousOn,
    id := "heatcapacity-whittington-enthalpy-continuous" },
  { thm := ``whittington_enthalpy_integral, id := "heatcapacity-whittington-enthalpy-integral" },
  { thm := ``whittington_default_pos, id := "heatcapacity-whittington-positive" },
  { thm := ``moitra_enthalpy_hasDerivAt, id := "heatcapacity-moitra-enthalpy-slope" },
  { thm := ``moitra_enthalpy_continuousOn, id := "heatcapacity-moitra-enthalpy-continuous" },
  { thm := ``moitra_enthalpy_integral, id := "heatcapacity-moitra-enthalpy-integral" },
  { thm := ``moitra_default_pos, id := "heatcapacity-moitra-positive" },
  { thm := ``moitra_default_jump, id := "heatcapacity-moitra-jump" },
  { thm := ``moitra_default_strictAntiOn, id := "heatcapacity-moitra-melt-decreasing" },
  { thm := ``smoothed_between, id := "heatcapacity-smoothed-between-branches" },
  { thm := ``smoothed_continuousOn, id := "heatcapacity-smoothed-continuous" },
  { thm := ``smoothStep_formula, id := "heatcapacity-smoothed-formula" },
  { thm := ``smoothStep_width, id := "heatcapacity-smoothed-width" },
  { thm := ``smoothStep_rise, id := "heatcapacity-smoothed-rise" },
  { thm := ``threePhase_volumetric, id := "heatcapacity-threephase-volumetric" },
  { thm := ``threePhase_between, id := "heatcapacity-threephase-between" },
  { thm := ``threePhase_pure, id := "heatcapacity-threephase-pure" },
  { thm := ``latent_hasDerivAt, id := "heatcapacity-latent-slope" },
  { thm := ``latentEnthalpy_hasDerivAt, id := "heatcapacity-latent-enthalpy" }]

end GeoParamsSpec.HeatCapacity

end
