module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Order.Monotone.Union

/-!
# Suspensions of crystals and bubbles

Specification of the relative viscosities `Roscoe1952_Crystals`, `Mueller2010_Crystals`,
`IshiiZuber1979_Bubbles`, `Mader2013_Bubbles` and `Vona2011_Crystals`, and of `Suspension`, in
`src/CreepLaw/Suspension.jl`.

Where Julia returns `NaN` for a volume fraction outside the documented range, the definitions return
`0 / 0`: that is `NaN` in `Float` and a meaningless `0` in `ℝ`, so every theorem assumes a fraction
inside the range. At maximum packing (`ϕ = ϕ_max`, or `ϕ = 1` for bubbles) Julia returns `Inf`; the
theorems about `η_r` exclude that point and state the divergence as a limit. The fluidity `1 / η_r`,
with which `compute_εII` works, is zero there.

The creep law of the melt is a parameter `Melt` of `Suspension`. For relative viscosities that
depend on the strain rate, `compute_εII` iterates on `lnResidual` with Newton's method and
bisection. The iteration and the `NaN` it returns without convergence are not modeled.
-/

@[expose] public section

namespace GeoParamsSpec.Suspension

open Scalar Filter Topology Set

/-- A relative viscosity, or `none` for `nothing`. `mueller aspect_ratio` is not listed: its
constructor returns `roscoe (muellerPacking aspect_ratio) 2`. -/
inductive Law (α : Type) where
  | none
  | roscoe (ϕm n : α)
  | ishiiZuber
  | mader (r Γ : α)
  | vona (ϕm a γ0 : α)

/-- The creep law of the melt at fixed temperature and other keyword arguments. -/
structure Melt (α : Type) where
  τII : α → α
  dτII : α → α
  εII : α → α
  dεII : α → α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_relative_viscosity(::Roscoe1952_Crystals, ϕ)` -/
def roscoe (ϕm n ϕ : α) : α :=
  if le 0 ϕ && le ϕ ϕm then rpow (1 - ϕ / ϕm) (-n) else 0 / 0

/-- `ϕ_max` of `Mueller2010_Crystals(; aspect_ratio)`, whose exponent is `n = 2`. -/
def muellerPacking (rp : α) : α := 2 / (321 / 1000 * rp + 302 / 100)

/-- `compute_relative_viscosity(::IshiiZuber1979_Bubbles, ϕ)` -/
def ishiiZuber (ϕ : α) : α := if le 0 ϕ && le ϕ 1 then 1 / (1 - ϕ) else 0 / 0

/-- `compute_relative_viscosity(::Nothing, ϕ)` -/
def noEffect (ϕ : α) : α := if le 0 ϕ && le ϕ 1 then 1 else 0 / 0

/-- `(6 Ca / 5)²` of `relative_viscosity_and_slope(::Mader2013_Bubbles, ϕ, Ca)` -/
def maderY (Ca : α) : α := 6 / 5 * Ca * (6 / 5 * Ca)

/-- First result of `relative_viscosity_and_slope(::Mader2013_Bubbles, ϕ, Ca)` -/
def mader (ϕ Ca : α) : α :=
  if le 0 ϕ && le ϕ 1 then
    rpow (1 - ϕ) (5 / 3) + (1 / (1 - ϕ) - rpow (1 - ϕ) (5 / 3)) / (1 + maderY Ca)
  else 0 / 0

/-- Second result of `relative_viscosity_and_slope(::Mader2013_Bubbles, ϕ, Ca)` -/
def maderSlope (ϕ Ca : α) : α :=
  if le 0 ϕ && le ϕ 1 then
    -2 * (1 / (1 - ϕ) - rpow (1 - ϕ) (5 / 3)) * maderY Ca /
      ((1 + maderY Ca) * (1 + maderY Ca) * mader ϕ Ca)
  else 0 / 0

/-- `abs(x)` -/
def absS (x : α) : α := if lt x 0 then -x else x

/-- The cutoff `1e-30` of `relative_viscosity_and_slope(::Vona2011_Crystals, ϕ, γ̇)` -/
def yMin : α := 1 / 1000000000000000000000000000000

/-- First result of `relative_viscosity_and_slope(::Vona2011_Crystals, ϕ, γ̇)` -/
def vona (ϕm a γ0 ϕ γ : α) : α :=
  if le 0 ϕ && le ϕ ϕm then
    let y := absS γ / γ0
    if lt yMin y then rpow (1 - ϕ / ϕm) (-2 * (1 - a * (log y / log 10)))
    else rpow (1 - ϕ / ϕm) (-2 * (1 - a * (log yMin / log 10)))
  else 0 / 0

/-- Second result of `relative_viscosity_and_slope(::Vona2011_Crystals, ϕ, γ̇)` -/
def vonaSlope (ϕm a γ0 ϕ γ : α) : α :=
  if le 0 ϕ && le ϕ ϕm then
    if lt yMin (absS γ / γ0) then 2 * a * log (1 - ϕ / ϕm) / log 10 else 0
  else 0 / 0

/-- First result of `relative_viscosity_and_slope(f, ϕ, x)`; `x` is the capillary number for `mader`
and the shear rate for `vona`. -/
def Law.η : Law α → α → α → α
  | .none, ϕ, _ => noEffect ϕ
  | .roscoe ϕm n, ϕ, _ => GeoParamsSpec.Suspension.roscoe ϕm n ϕ
  | .ishiiZuber, ϕ, _ => GeoParamsSpec.Suspension.ishiiZuber ϕ
  | .mader _ _, ϕ, x => GeoParamsSpec.Suspension.mader ϕ x
  | .vona ϕm a γ0, ϕ, x => GeoParamsSpec.Suspension.vona ϕm a γ0 ϕ x

/-- Second result of `relative_viscosity_and_slope(f, ϕ, x)`: `d ln η_r / d ln x`. -/
def Law.slope : Law α → α → α → α
  | .mader _ _, ϕ, x => maderSlope ϕ x
  | .vona ϕm a γ0, ϕ, x => vonaSlope ϕm a γ0 ϕ x
  | _, _, _ => 0

/-- `relative_fluidity(f, ϕ)`: `1 / η_r`, at rate zero for `mader` and `vona`. -/
def Law.fluidity : Law α → α → α
  | .none, ϕ => 1 / noEffect ϕ
  | .roscoe ϕm n, ϕ => if le 0 ϕ && le ϕ ϕm then rpow (1 - ϕ / ϕm) n else 0 / 0
  | .ishiiZuber, ϕ => if le 0 ϕ && le ϕ 1 then 1 - ϕ else 0 / 0
  | .mader _ _, ϕ => if le 0 ϕ && le ϕ 1 then 1 - ϕ else 0 / 0
  | .vona ϕm a _, ϕ =>
    if le 0 ϕ && le ϕ ϕm then rpow (1 - ϕ / ϕm) (2 * (1 - a * (log yMin / log 10))) else 0 / 0

/-- `capillary_number(f, τII)` -/
def capillary (r Γ τ : α) : α := r * τ / Γ

/-- First result of `bubble_viscosity_and_slope(f, law, ε, ϕ, slope)`, the same for both values of
the flag `slope`. -/
def bubbleη (g : Law α) (m : Melt α) (ε ϕ : α) : α :=
  match g with
  | .mader r Γ => mader ϕ (capillary r Γ (m.τII ε))
  | g => g.η ϕ 0

/-- Second result of `bubble_viscosity_and_slope(f, law, ε, ϕ, true)`. With `slope = false` it is 0
and no caller reads it. -/
def bubbleSlope (g : Law α) (m : Melt α) (ε ϕ : α) : α :=
  match g with
  | .mader r Γ =>
    if isZero (m.τII ε) then 0
    else maderSlope ϕ (capillary r Γ (m.τII ε)) * ε * m.dτII ε / m.τII ε
  | _ => 0

/-- Four times the machine epsilon of `Float64`: the allowance of `bubble_fraction` for rounding of
the sum of the fractions. A calculation in `Float32` has the allowance of its own precision. -/
def allowance : α := 1 / 1125899906842624

/-- `bubble_fraction(ϕ_x, ϕ_gas)`: `ϕ_gas / (1 - ϕ_x)`, but 0 at `ϕ_x = 1` without gas, and 1 where
`ϕ_x + ϕ_gas` exceeds 1 by no more than the allowance. -/
def bubbleFraction (ϕx ϕg : α) : α :=
  if isZero (1 - ϕx) && isZero ϕg then 0
  else if le 0 (1 - ϕx) && lt (1 - ϕx) ϕg && le ϕg (1 - ϕx + allowance) then 1
  else ϕg / (1 - ϕx)

/-- Strain rate that `relative_viscosity_and_slope(::Suspension, ε, ...)` passes to
`bubble_viscosity_and_slope`, for crystals of relative viscosity `ηx`. Without melt it is 0, since
the quotient is then infinite in floating point. -/
def bubbleRate (ηx ε ϕx : α) : α :=
  if isZero (1 - ϕx) then 0 else sqrt (ηx / (1 - ϕx)) * ε

/-- First result of `relative_viscosity_and_slope(::Suspension, ε, ϕ_x, ϕ_gas, slope)`, for crystals
`c` and bubbles `g`. -/
def ηr (c g : Law α) (m : Melt α) (ε ϕx ϕg : α) : α :=
  let ηx := c.η ϕx (2 * ε)
  ηx * bubbleη g m (bubbleRate ηx ε ϕx) (bubbleFraction ϕx ϕg)

/-- Second result of `relative_viscosity_and_slope(::Suspension, ε, ϕ_x, ϕ_gas, true)` -/
def ηrSlope (c g : Law α) (m : Melt α) (ε ϕx ϕg : α) : α :=
  let sx := c.slope ϕx (2 * ε)
  sx + bubbleSlope g m (bubbleRate (c.η ϕx (2 * ε)) ε ϕx) (bubbleFraction ϕx ϕg) * (1 + sx / 2)

/-- `compute_τII(::Suspension, ε; ϕ_x, ϕ_gas)` -/
def τII (c g : Law α) (m : Melt α) (ε ϕx ϕg : α) : α := m.τII (ηr c g m ε ϕx ϕg * ε)

/-- `dτII_dεII(::Suspension, ε; ϕ_x, ϕ_gas)` -/
def dτII_dεII (c g : Law α) (m : Melt α) (ε ϕx ϕg : α) : α :=
  ηr c g m ε ϕx ϕg * (1 + ηrSlope c g m ε ϕx ϕg) * m.dτII (ηr c g m ε ϕx ϕg * ε)

/-- `compute_relative_viscosity(::Suspension; ϕ_x, ϕ_gas)`, for laws that do not depend on the
strain rate. -/
def ηrConst (c g : Law α) (ϕx ϕg : α) : α := c.η ϕx 0 * g.η (bubbleFraction ϕx ϕg) 0

/-- `relative_fluidity(::Suspension, Tc, ϕ_x, ϕ_gas)` -/
def fluidity (c g : Law α) (ϕx ϕg : α) : α := c.fluidity ϕx * g.fluidity (bubbleFraction ϕx ϕg)

/-- `compute_εII(::Suspension, τ; ϕ_x, ϕ_gas)`, for laws that do not depend on the strain rate, and
for the others at zero stress and at maximum packing. -/
def εII (c g : Law α) (m : Melt α) (τ ϕx ϕg : α) : α := m.εII τ * fluidity c g ϕx ϕg

/-- `dεII_dτII(::Suspension, τ; ϕ_x, ϕ_gas)`, for laws that do not depend on the strain rate, and
for the others at zero stress and at maximum packing. -/
def dεII_dτII (c g : Law α) (m : Melt α) (τ ϕx ϕg : α) : α := m.dεII τ * fluidity c g ϕx ϕg

/-- `dεII_dτII(::Suspension, τ; ϕ_x, ϕ_gas)` for laws that depend on the strain rate, at a stress
`τ > 0` whose strain rate `compute_εII` is `ε`. -/
def dεII_dτII_rate (c g : Law α) (m : Melt α) (τ ε ϕx ϕg : α) : α :=
  m.dεII τ / (ηr c g m ε ϕx ϕg * (1 + ηrSlope c g m ε ϕx ϕg))

/-- `log(ηr) + x - lnε` of the iteration in `compute_εII` for laws that depend on the strain
rate. The iteration ends at a root `x`, and the strain rate is `exp(x)`. -/
def lnResidual (c g : Law α) (m : Melt α) (x τ ϕx ϕg : α) : α :=
  log (ηr c g m (exp x) ϕx ϕg) + x - log (m.εII τ)

end Generic

/-! ### Relative viscosities -/

theorem bubbleRate_eq (ηx ε ϕx : ℝ) : bubbleRate ηx ε ϕx = √(ηx / (1 - ϕx)) * ε := by
  unfold bubbleRate
  split_ifs with h
  · simp [(isZero_real _).symm.trans h |> of_decide_eq_true]
  · simp

theorem roscoe_of_mem {ϕm n ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ ≤ ϕm) :
    roscoe ϕm n ϕ = (1 - ϕ / ϕm) ^ (-n) := by simp [roscoe, h0, h1]

theorem ishiiZuber_of_mem {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ ≤ 1) : ishiiZuber ϕ = 1 / (1 - ϕ) := by
  simp [ishiiZuber, h0, h1]

theorem noEffect_of_mem {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ ≤ 1) : noEffect ϕ = 1 := by
  simp [noEffect, h0, h1]

theorem one_sub_div_pos {ϕm ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) : 0 < 1 - ϕ / ϕm := by
  have := (div_lt_one (h0.trans_lt h1)).2 h1; linarith

theorem one_sub_div_le {ϕm ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) : 1 - ϕ / ϕm ≤ 1 := by
  have := div_nonneg h0 (h0.trans h1.le); linarith

/-- "Relative viscosity of a suspension of rigid spheres": crystals never weaken the melt. The
constructor requires `0 < ϕ_max ≤ 1` and `n > 0`. -/
theorem roscoe_one_le {ϕm n ϕ : ℝ} (hn : 0 < n) (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) :
    1 ≤ roscoe ϕm n ϕ := by
  rw [roscoe_of_mem h0 h1.le]
  exact Real.one_le_rpow_of_pos_of_le_one_of_nonpos (one_sub_div_pos h0 h1) (one_sub_div_le h0 h1)
    (by linarith)

theorem roscoe_one_le_witness : ∃ ϕm n ϕ : ℝ, 0 < n ∧ 0 ≤ ϕ ∧ ϕ < ϕm :=
  ⟨0.6, 2.5, 0.3, by norm_num, by norm_num, by norm_num⟩

/-- Invariant: the relative viscosity increases strictly with the crystal fraction below maximum
packing. The constructor requires `0 < ϕ_max ≤ 1` and `n > 0`. -/
theorem roscoe_strictMonoOn {ϕm n : ℝ} (hm : 0 < ϕm) (hn : 0 < n) :
    StrictMonoOn (roscoe ϕm n) (Ico 0 ϕm) := by
  intro a ha b hb hab
  rw [roscoe_of_mem ha.1 ha.2.le, roscoe_of_mem hb.1 hb.2.le]
  have h : b / ϕm > a / ϕm := div_lt_div_of_pos_right hab hm
  exact Real.rpow_lt_rpow_of_neg (one_sub_div_pos hb.1 hb.2) (by linarith) (by linarith)

theorem roscoe_strictMonoOn_witness : ∃ ϕm n : ℝ, 0 < ϕm ∧ 0 < n :=
  ⟨0.6, 2.5, by norm_num, by norm_num⟩

/-- "`η_r` diverges at `ϕ_x = ϕ_max`". -/
theorem roscoe_tendsto {ϕm n : ℝ} (hm : 0 < ϕm) (hn : 0 < n) :
    Tendsto (roscoe ϕm n) (𝓝[<] ϕm) atTop := by
  have hin : Tendsto (fun ϕ => 1 - ϕ / ϕm) (𝓝[<] ϕm) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have hc : Continuous fun ϕ : ℝ => 1 - ϕ / ϕm := by fun_prop
      have := hc.tendsto ϕm
      rw [div_self hm.ne', sub_self] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with ϕ hϕ
      have := (div_lt_one hm).2 (show ϕ < ϕm from hϕ)
      exact mem_Ioi.2 (by linarith)
  refine ((tendsto_rpow_neg_nhdsGT_zero (neg_lt_zero.2 hn)).comp hin).congr' ?_
  filter_upwards [Ioo_mem_nhdsLT hm] with ϕ hϕ
  exact (roscoe_of_mem hϕ.1.le hϕ.2.le).symm

theorem roscoe_tendsto_witness : ∃ ϕm n : ℝ, 0 < ϕm ∧ 0 < n :=
  ⟨0.6, 2.5, by norm_num, by norm_num⟩

/-- "The Krieger & Dougherty (1959) form has `n = B ϕ_max` with Einstein coefficient `B`": the slope
of `η_r` at zero crystal fraction is `B`. -/
theorem roscoe_einstein {ϕm B : ℝ} (hm : 0 < ϕm) (_hB : 0 < B) :
    HasDerivWithinAt (roscoe ϕm (B * ϕm)) B (Ici 0) 0 := by
  have h : HasDerivAt (fun ϕ : ℝ => (1 - ϕ / ϕm) ^ (-(B * ϕm))) B 0 := by
    have := (((hasDerivAt_id' (0 : ℝ)).div_const ϕm).const_sub 1).rpow_const
      (p := -(B * ϕm)) (Or.inl (by simp))
    convert this using 1
    simp; field_simp
  refine h.hasDerivWithinAt.congr_of_eventuallyEq ?_ (roscoe_of_mem le_rfl hm.le)
  filter_upwards [Ico_mem_nhdsGE hm] with ϕ hϕ
  exact roscoe_of_mem hϕ.1 hϕ.2.le

theorem roscoe_einstein_witness : ∃ ϕm B : ℝ, 0 < ϕm ∧ 0 < B :=
  ⟨0.58, 4, by norm_num, by norm_num⟩

theorem muellerPacking_def (rp : ℝ) : muellerPacking rp = 2 / (321 / 1000 * rp + 302 / 100) := rfl

/-- Invariant: for every aspect ratio that `Mueller2010_Crystals` accepts (`r_p ≥ 1`), the maximum
packing fraction is positive and below 0.6, so the `Roscoe1952_Crystals` constructor accepts it. -/
theorem muellerPacking_mem {rp : ℝ} (h : 1 ≤ rp) : muellerPacking rp ∈ Ioo (0 : ℝ) 0.6 := by
  rw [muellerPacking_def]
  refine ⟨by positivity, ?_⟩
  rw [div_lt_iff₀ (by positivity)]; linarith

theorem muellerPacking_mem_witness : ∃ rp : ℝ, 1 ≤ rp := ⟨6.5, by norm_num⟩

/-- "`Mueller2010_Crystals` lowers the maximum packing fraction with the particle aspect ratio, so
elongated crystals stiffen the melt" more than compact ones at the same crystal fraction. -/
theorem mueller_strictMonoOn_aspect {ϕ : ℝ} (h0 : 0 < ϕ) :
    StrictMonoOn (fun rp => roscoe (muellerPacking rp) 2 ϕ)
      {rp | 1 ≤ rp ∧ ϕ < muellerPacking rp} := by
  rintro a ⟨ha, ha'⟩ b ⟨hb, hb'⟩ hab
  have hlt : muellerPacking b < muellerPacking a := by
    rw [muellerPacking_def, muellerPacking_def]
    exact div_lt_div_of_pos_left two_pos (by positivity) (by linarith)
  have hd : ϕ / muellerPacking a < ϕ / muellerPacking b :=
    div_lt_div_of_pos_left h0 (muellerPacking_mem hb).1 hlt
  simp only [roscoe_of_mem h0.le ha'.le, roscoe_of_mem h0.le hb'.le]
  exact Real.rpow_lt_rpow_of_neg (one_sub_div_pos h0.le hb') (by linarith) (by norm_num)

theorem mueller_strictMonoOn_aspect_witness : ∃ ϕ : ℝ, 0 < ϕ := ⟨0.2, by norm_num⟩

/-- "This is the [...] mixture viscosity for an inviscid dispersed phase with maximum packing 1":
the law is `Roscoe1952_Crystals` with `ϕ_max = 1` and `n = 1`, so it also is at least 1, increases
with the gas fraction and diverges at 1. -/
theorem ishiiZuber_eq_roscoe {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < 1) :
    ishiiZuber ϕ = roscoe 1 1 ϕ ∧ 1 ≤ ishiiZuber ϕ := by
  have h : ishiiZuber ϕ = roscoe 1 1 ϕ := by
    rw [ishiiZuber_of_mem h0 h1.le, roscoe_of_mem h0 h1.le, Real.rpow_neg_one, div_one, one_div]
  exact ⟨h, h ▸ roscoe_one_le one_pos h0 h1⟩

theorem ishiiZuber_eq_roscoe_witness : ∃ ϕ : ℝ, 0 ≤ ϕ ∧ ϕ < 1 := ⟨0.3, by norm_num, by norm_num⟩

/-! ### Deformable bubbles -/

/-- `η_{r∞}` -/
noncomputable def ηinf (ϕ : ℝ) : ℝ := (1 - ϕ) ^ (5 / 3 : ℝ)

theorem maderY_def (Ca : ℝ) : maderY Ca = 36 / 25 * Ca ^ 2 := by simp only [maderY]; ring

theorem maderY_nonneg (Ca : ℝ) : 0 ≤ maderY Ca := by rw [maderY_def]; positivity

theorem mader_of_mem {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ ≤ 1) (Ca : ℝ) :
    mader ϕ Ca = ηinf ϕ + (1 / (1 - ϕ) - ηinf ϕ) / (1 + maderY Ca) := by
  simp [mader, ηinf, h0, h1]

theorem ηinf_pos {ϕ : ℝ} (h1 : ϕ < 1) : 0 < ηinf ϕ := Real.rpow_pos_of_pos (by linarith) _

theorem ηinf_le_one {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < 1) : ηinf ϕ ≤ 1 :=
  Real.rpow_le_one (by linarith) (by linarith) (by norm_num)

theorem ηinf_lt_one {ϕ : ℝ} (h0 : 0 < ϕ) (h1 : ϕ < 1) : ηinf ϕ < 1 :=
  Real.rpow_lt_one (by linarith) (by linarith) (by norm_num)

theorem one_le_η0 {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < 1) : 1 ≤ 1 / (1 - ϕ) := by
  rw [le_div_iff₀ (by linarith)]; linarith

theorem mader_pos {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < 1) (Ca : ℝ) : 0 < mader ϕ Ca := by
  rw [mader_of_mem h0 h1.le]
  have := ηinf_pos h1; have := ηinf_le_one h0 h1; have := one_le_η0 h0 h1
  have hy := maderY_nonneg Ca
  have : 0 ≤ (1 / (1 - ϕ) - ηinf ϕ) / (1 + maderY Ca) := div_nonneg (by linarith) (by linarith)
  linarith

/-- "Undeformed bubbles (`Ca → 0`) stiffen the melt as in `IshiiZuber1979_Bubbles`; fully deformed
bubbles (`Ca → ∞`) weaken it": the relative viscosity at `Ca = 0` is `1 / (1 - ϕ)`, and its limit
for large `Ca` is `(1 - ϕ)^(5/3) < 1`. -/
theorem mader_limits {ϕ : ℝ} (h0 : 0 < ϕ) (h1 : ϕ < 1) :
    mader ϕ 0 = ishiiZuber ϕ ∧ Tendsto (mader ϕ) atTop (𝓝 ((1 - ϕ) ^ (5 / 3 : ℝ))) ∧
      (1 - ϕ) ^ (5 / 3 : ℝ) < 1 := by
  refine ⟨?_, ?_, ηinf_lt_one h0 h1⟩
  · rw [mader_of_mem h0.le h1.le, ishiiZuber_of_mem h0.le h1.le, maderY_def]; simp
  · have hy : Tendsto (fun Ca : ℝ => 1 + maderY Ca) atTop atTop := by
      simp only [maderY_def]
      exact tendsto_atTop_add_const_left _ _
        ((tendsto_pow_atTop two_ne_zero).const_mul_atTop (by norm_num))
    have h := (hy.const_div_atTop (1 / (1 - ϕ) - ηinf ϕ)).const_add (ηinf ϕ)
    rw [add_zero] at h
    exact h.congr fun Ca => (mader_of_mem h0.le h1.le Ca).symm

theorem mader_limits_witness : ∃ ϕ : ℝ, 0 < ϕ ∧ ϕ < 1 := ⟨0.3, by norm_num, by norm_num⟩

/-- Invariant: the relative viscosity decreases strictly with the capillary number, between the two
limits. -/
theorem mader_strictAntiOn {ϕ : ℝ} (h0 : 0 < ϕ) (h1 : ϕ < 1) :
    StrictAntiOn (mader ϕ) (Ici 0) := by
  intro a ha b _ hab
  have ha' : (0 : ℝ) ≤ a := ha
  have hy : maderY a < maderY b := by rw [maderY_def, maderY_def]; nlinarith
  have hya := maderY_nonneg a
  have := ηinf_lt_one h0 h1; have := one_le_η0 h0.le h1
  rw [mader_of_mem h0.le h1.le, mader_of_mem h0.le h1.le]
  have := div_lt_div_of_pos_left (show 0 < 1 / (1 - ϕ) - ηinf ϕ by linarith)
    (show 0 < 1 + maderY a by linarith) (show 1 + maderY a < 1 + maderY b by linarith)
  linarith

theorem mader_strictAntiOn_witness : ∃ ϕ : ℝ, 0 < ϕ ∧ ϕ < 1 := ⟨0.3, by norm_num, by norm_num⟩

/-- "For dilute suspensions the law reduces to
`η_r = 1 + ϕ_gas (1 - 12/5 Ca²) / (1 + 36/25 Ca²)`": this is the first-order expansion of `η_r` at
zero gas fraction, for every capillary number. -/
theorem mader_dilute (Ca : ℝ) :
    mader 0 Ca = 1 ∧
      HasDerivWithinAt (fun ϕ => mader ϕ Ca) ((1 - 12 / 5 * Ca ^ 2) / (1 + 36 / 25 * Ca ^ 2))
        (Ici 0) 0 := by
  have hv : mader 0 Ca = 1 := by
    rw [mader_of_mem le_rfl zero_le_one]; simp [ηinf]
  have hin : HasDerivAt (fun ϕ : ℝ => 1 - ϕ) (-1) 0 := (hasDerivAt_id' (0 : ℝ)).const_sub 1
  have h1 : HasDerivAt ηinf (-(5 / 3)) 0 := by
    have := hin.rpow_const (p := 5 / 3) (Or.inl (by norm_num))
    rw [sub_zero, Real.one_rpow, mul_one, neg_one_mul] at this
    exact this
  have h2 : HasDerivAt (fun ϕ : ℝ => 1 / (1 - ϕ)) 1 0 := by
    have := hin.fun_inv (by norm_num)
    simpa [one_div] using this
  have h := h1.add ((h2.sub h1).div_const (1 + maderY Ca))
  have hy : 1 + 36 / 25 * Ca ^ 2 ≠ 0 := by positivity
  refine ⟨hv, ?_⟩
  have hd : -(5 / 3) + (1 - -(5 / 3)) / (1 + maderY Ca) =
      (1 - 12 / 5 * Ca ^ 2) / (1 + 36 / 25 * Ca ^ 2) := by
    rw [maderY_def]; field_simp; ring
  rw [hd] at h
  refine h.hasDerivWithinAt.congr_of_eventuallyEq ?_ (mader_of_mem le_rfl zero_le_one Ca)
  filter_upwards [Ico_mem_nhdsGE (zero_lt_one (α := ℝ))] with ϕ hϕ
  exact mader_of_mem hϕ.1 hϕ.2.le Ca

/-! ### Logarithmic slopes -/

/-- `s = d ln f / d ln x` at `x`, written without logarithms. -/
def LogSlope (f : ℝ → ℝ) (s x : ℝ) : Prop := HasDerivAt f (s * f x / x) x

theorem LogSlope.const (c x : ℝ) : LogSlope (fun _ => c) 0 x := by
  simpa [LogSlope] using hasDerivAt_const x c

theorem LogSlope.id {x : ℝ} (hx : x ≠ 0) : LogSlope (fun y => y) 1 x := by
  simpa [LogSlope, hx] using hasDerivAt_id' x

theorem LogSlope.mul {f g : ℝ → ℝ} {s t x : ℝ} (hf : LogSlope f s x) (hg : LogSlope g t x) :
    LogSlope (fun y => f y * g y) (s + t) x := by
  have := HasDerivAt.fun_mul hf hg
  unfold LogSlope; convert this using 1; ring

theorem LogSlope.comp {f g : ℝ → ℝ} {s t x : ℝ} (hf : LogSlope f s (g x)) (hg : LogSlope g t x)
    (h0 : g x ≠ 0) : LogSlope (fun y => f (g y)) (s * t) x := by
  have := HasDerivAt.comp x hf hg
  have h : f (g x) / g x * g x = f (g x) := div_mul_cancel₀ _ h0
  have he : s * t * f (g x) / x = s * f (g x) / g x * (t * g x / x) := by
    linear_combination (-(s * t / x)) * h
  unfold LogSlope; rw [he]; exact this

theorem LogSlope.sqrt_div {f : ℝ → ℝ} {s x c : ℝ} (hf : LogSlope f s x) (hp : 0 < f x)
    (hc : 0 < c) : LogSlope (fun y => √(f y / c)) (s / 2) x := by
  have hq : 0 < f x / c := div_pos hp hc
  have := (HasDerivAt.div_const hf c).sqrt hq.ne'
  unfold LogSlope; convert this using 1
  have hs0 := (Real.sqrt_pos.2 hq).ne'
  have hs : s * f x / x / c = s * (√(f x / c) * √(f x / c)) / x := by
    rw [Real.mul_self_sqrt hq.le]; ring
  rw [hs]; field_simp

/-- Invariant: the slope that `relative_viscosity_and_slope` returns for `Mader2013_Bubbles` is
`d ln η_r / d ln Ca`. -/
theorem mader_slope {ϕ Ca : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < 1) (hCa : 0 < Ca) :
    HasDerivAt (mader ϕ) (maderSlope ϕ Ca * mader ϕ Ca / Ca) Ca := by
  have hfun : mader ϕ = fun Ca => ηinf ϕ + (1 / (1 - ϕ) - ηinf ϕ) / (1 + maderY Ca) :=
    funext (mader_of_mem h0 h1.le)
  have hs : maderSlope ϕ Ca = -2 * (1 / (1 - ϕ) - ηinf ϕ) * maderY Ca /
      ((1 + maderY Ca) * (1 + maderY Ca) * mader ϕ Ca) := by
    simp [maderSlope, ηinf, h0, h1.le]
  have hp := (mader_pos h0 h1 Ca).ne'
  have hy0 := maderY_nonneg Ca
  have hy : HasDerivAt (fun x => 1 + maderY x) (2 * maderY Ca / Ca) Ca := by
    have := (((hasDerivAt_id' Ca).fun_pow 2).const_mul (36 / 25 : ℝ)).const_add 1
    simp only [maderY_def]
    convert this using 1
    simp; field_simp
  have hy1 : 1 + maderY Ca ≠ 0 := by linarith
  have h := ((hy.fun_inv hy1).const_mul (1 / (1 - ϕ) - ηinf ϕ)).const_add (ηinf ϕ)
  rw [hs]
  have he : -2 * (1 / (1 - ϕ) - ηinf ϕ) * maderY Ca /
      ((1 + maderY Ca) * (1 + maderY Ca) * mader ϕ Ca) * mader ϕ Ca / Ca =
      (1 / (1 - ϕ) - ηinf ϕ) * (-(2 * maderY Ca / Ca) / (1 + maderY Ca) ^ 2) := by
    generalize 1 / (1 - ϕ) - ηinf ϕ = B
    field_simp
  rw [he, hfun]
  simpa only [div_eq_mul_inv] using h

theorem mader_slope_witness : ∃ ϕ Ca : ℝ, 0 ≤ ϕ ∧ ϕ < 1 ∧ 0 < Ca :=
  ⟨0.3, 1, by norm_num, by norm_num, one_pos⟩

/-! ### Shear-thinning crystals -/

theorem absS_real (x : ℝ) : absS x = |x| := by
  simp only [absS, lt_real, decide_eq_true_eq]
  split_ifs with h
  · exact (abs_of_neg h).symm
  · exact (abs_of_nonneg (not_lt.1 h)).symm

theorem yMin_pos : (0 : ℝ) < yMin := by unfold yMin; positivity

theorem yMin_lt_one : (yMin : ℝ) < 1 := by unfold yMin; norm_num

theorem log_ten_pos : 0 < Real.log 10 := Real.log_pos (by norm_num)

/-- The shear rate that the law uses, in units of `γ̇₀`. -/
noncomputable def heldRate (γ0 γ : ℝ) : ℝ := max (|γ| / γ0) yMin

theorem heldRate_pos (γ0 γ : ℝ) : 0 < heldRate γ0 γ := lt_max_of_lt_right yMin_pos

theorem vona_of_mem {ϕm a γ0 ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ ≤ ϕm) (γ : ℝ) :
    vona ϕm a γ0 ϕ γ =
      (1 - ϕ / ϕm) ^ (-2 * (1 - a * (Real.log (heldRate γ0 γ) / Real.log 10))) := by
  simp only [vona, le_real, h0, h1, decide_true, Bool.and_self, ite_true, lt_real, absS_real,
    decide_eq_true_eq, rpow_real, log_real, heldRate]
  split_ifs with h
  · rw [max_eq_left h.le]
  · rw [max_eq_right (not_lt.1 h)]

theorem vona_pos {ϕm a γ0 ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) (γ : ℝ) :
    0 < vona ϕm a γ0 ϕ γ := by
  rw [vona_of_mem h0 h1.le]; exact Real.rpow_pos_of_pos (one_sub_div_pos h0 h1) _

/-- The flow index `n = 1 + 2 a log₁₀(1 - ϕ_x / ϕ_m)` of the docstring. -/
noncomputable def flowIndex (ϕm a ϕ : ℝ) : ℝ := 1 + 2 * a * (Real.log (1 - ϕ / ϕm) / Real.log 10)

theorem vona_eq_power {ϕm a γ0 ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) (γ : ℝ) :
    vona ϕm a γ0 ϕ γ =
      (1 - ϕ / ϕm) ^ (-2 : ℝ) * heldRate γ0 γ ^ (flowIndex ϕm a ϕ - 1) := by
  have hX := one_sub_div_pos h0 h1
  rw [vona_of_mem h0 h1.le, Real.rpow_def_of_pos hX, Real.rpow_def_of_pos hX,
    Real.rpow_def_of_pos (heldRate_pos γ0 γ), ← Real.exp_add, flowIndex]
  congr 1; ring

/-- "Equivalently, the suspension is a power-law fluid, `η_r = (1 - ϕ_x/ϕ_m)⁻² (γ̇/γ̇₀)^(n - 1)`
with flow index `n = 1 + 2 a log₁₀(1 - ϕ_x/ϕ_m)`", above the cutoff `γ̇ = 10⁻³⁰ γ̇₀`. -/
theorem vona_power_law {ϕm a γ0 ϕ γ : ℝ} (hγ0 : 0 < γ0) (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm)
    (hγ : 10 ^ (-30 : ℤ) * γ0 ≤ γ) :
    vona ϕm a γ0 ϕ γ = (1 - ϕ / ϕm) ^ (-2 : ℝ) *
      (γ / γ0) ^ ((1 + 2 * a * (Real.log (1 - ϕ / ϕm) / Real.log 10)) - 1) := by
  have hy : (yMin : ℝ) = 10 ^ (-30 : ℤ) := by unfold yMin; norm_num
  have hpos : 0 < γ := lt_of_lt_of_le (by positivity) hγ
  rw [vona_eq_power h0 h1, heldRate, abs_of_pos hpos,
    max_eq_left (by rw [hy, le_div_iff₀ hγ0]; exact hγ), flowIndex]

theorem vona_power_law_witness : ∃ ϕm _a γ0 ϕ γ : ℝ,
    0 < γ0 ∧ 0 ≤ ϕ ∧ ϕ < ϕm ∧ 10 ^ (-30 : ℤ) * γ0 ≤ γ :=
  ⟨0.4, 0.06, 1, 0.2, 1, one_pos, by norm_num, by norm_num, by norm_num⟩

/-- "Whose consistency is the Maron–Pierce law": at the reference shear rate the law equals
`Mueller2010_Crystals` with the same maximum packing fraction. -/
theorem vona_reference {ϕm γ0 ϕ : ℝ} (a : ℝ) (hγ0 : 0 < γ0) (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) :
    vona ϕm a γ0 ϕ γ0 = roscoe ϕm 2 ϕ := by
  rw [vona_of_mem h0 h1.le, roscoe_of_mem h0 h1.le, heldRate, abs_of_pos hγ0, div_self hγ0.ne',
    max_eq_left yMin_lt_one.le, Real.log_one]
  congr 1; ring

theorem vona_reference_witness : ∃ ϕm γ0 ϕ _a : ℝ, 0 < γ0 ∧ 0 ≤ ϕ ∧ ϕ < ϕm :=
  ⟨0.4, 1, 0.2, 0.06, one_pos, by norm_num, by norm_num⟩

/-- "`η_r` depends on `|γ̇|` and is held at its value at `|γ̇| = 10⁻³⁰ γ̇₀` below that rate, so it
is finite at `γ̇ = 0`": it is even, constant below the cutoff, and continuous in the shear rate. -/
theorem vona_held {ϕm γ0 ϕ : ℝ} (a : ℝ) (hγ0 : 0 < γ0) (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) :
    (∀ γ, vona ϕm a γ0 ϕ (-γ) = vona ϕm a γ0 ϕ γ) ∧
      (∀ γ, |γ| ≤ 10 ^ (-30 : ℤ) * γ0 →
        vona ϕm a γ0 ϕ γ = vona ϕm a γ0 ϕ (10 ^ (-30 : ℤ) * γ0)) ∧
      Continuous (vona ϕm a γ0 ϕ) := by
  have hy : (yMin : ℝ) = 10 ^ (-30 : ℤ) := by unfold yMin; norm_num
  refine ⟨fun γ => ?_, fun γ hγ => ?_, ?_⟩
  · rw [vona_of_mem h0 h1.le, vona_of_mem h0 h1.le, heldRate, heldRate, abs_neg]
  · have hc : (0 : ℝ) < 10 ^ (-30 : ℤ) * γ0 := by positivity
    rw [vona_of_mem h0 h1.le, vona_of_mem h0 h1.le, heldRate, heldRate, abs_of_pos hc,
      mul_div_cancel_right₀ _ hγ0.ne', hy, max_self,
      max_eq_right ((div_le_iff₀ hγ0).2 hγ)]
  · have hc : Continuous (heldRate γ0) := by unfold heldRate; fun_prop
    rw [funext (vona_eq_power (a := a) (γ0 := γ0) h0 h1)]
    exact continuous_const.mul (hc.rpow_const fun γ => Or.inl (heldRate_pos γ0 γ).ne')

theorem vona_held_witness : ∃ ϕm γ0 ϕ _a : ℝ, 0 < γ0 ∧ 0 ≤ ϕ ∧ ϕ < ϕm :=
  ⟨0.4, 1, 0.2, 0.06, one_pos, by norm_num, by norm_num⟩

theorem heldRate_mono {γ0 : ℝ} (hγ0 : 0 < γ0) : MonotoneOn (heldRate γ0) (Ici 0) := by
  intro x hx y hy hxy
  rw [heldRate, heldRate, abs_of_nonneg hx, abs_of_nonneg hy]
  exact max_le_max (div_le_div_of_nonneg_right hxy hγ0.le) le_rfl

/-- "Shear-thinning": the relative viscosity does not increase with the shear rate. The constructor
requires `a ≥ 0`, and `a = 0` gives a law without shear thinning. -/
theorem vona_antitoneOn {ϕm a γ0 ϕ : ℝ} (ha : 0 ≤ a) (hγ0 : 0 < γ0) (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) :
    AntitoneOn (vona ϕm a γ0 ϕ) (Ici 0) := by
  intro x hx y hy hxy
  rw [vona_of_mem h0 h1.le, vona_of_mem h0 h1.le]
  refine Real.rpow_le_rpow_of_exponent_ge (one_sub_div_pos h0 h1) (one_sub_div_le h0 h1) ?_
  have hl := Real.log_le_log (heldRate_pos γ0 x) (heldRate_mono hγ0 hx hy hxy)
  have := mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right hl log_ten_pos.le) ha
  linarith

theorem vona_antitoneOn_witness : ∃ ϕm a γ0 ϕ : ℝ, 0 ≤ a ∧ 0 < γ0 ∧ 0 ≤ ϕ ∧ ϕ < ϕm :=
  ⟨0.4, 0.06, 1, 0.2, by norm_num, one_pos, by norm_num, by norm_num⟩

theorem exponent_nonneg_iff {a γ0 γ : ℝ} (ha : 0 < a) (hγ0 : 0 < γ0) :
    a * (Real.log (heldRate γ0 γ) / Real.log 10) ≤ 1 ↔ |γ| ≤ 10 ^ (1 / a) * γ0 := by
  have hL := log_ten_pos
  have h10 : (1 : ℝ) ≤ 10 ^ (1 / a) := Real.one_le_rpow (by norm_num) (by positivity)
  have h := Real.log_le_log_iff (heldRate_pos γ0 γ) (show (0 : ℝ) < 10 ^ (1 / a) by positivity)
  rw [Real.log_rpow (by norm_num), one_div_mul_eq_div] at h
  rw [← mul_div_assoc, div_le_one hL, ← le_div_iff₀' ha, h, heldRate, max_le_iff, div_le_iff₀ hγ0]
  exact and_iff_left (yMin_lt_one.le.trans h10)

/-- "The crystals stiffen the melt, `η_r ≥ 1`, up to the shear rate `10^(1/a) γ̇₀`", and only up to
that rate. -/
theorem vona_one_le_iff {ϕm a γ0 ϕ : ℝ} (ha : 0 < a) (hγ0 : 0 < γ0) (h0 : 0 < ϕ) (h1 : ϕ < ϕm)
    (γ : ℝ) : 1 ≤ vona ϕm a γ0 ϕ γ ↔ |γ| ≤ 10 ^ (1 / a) * γ0 := by
  have hX := one_sub_div_pos h0.le h1
  have hX1 : 1 - ϕ / ϕm < 1 := by have := div_pos h0 (h0.trans h1); linarith
  have h := Real.rpow_le_rpow_left_iff_of_base_lt_one hX hX1 (y := 0)
    (z := -2 * (1 - a * (Real.log (heldRate γ0 γ) / Real.log 10)))
  rw [Real.rpow_zero] at h
  rw [← exponent_nonneg_iff ha hγ0, vona_of_mem h0.le h1.le, h]
  constructor <;> intro h <;> linarith

theorem vona_one_le_iff_witness : ∃ ϕm a γ0 ϕ : ℝ, 0 < a ∧ 0 < γ0 ∧ 0 < ϕ ∧ ϕ < ϕm :=
  ⟨0.4, 0.06, 1, 0.2, by norm_num, one_pos, by norm_num, by norm_num⟩

/-- Invariant: up to the shear rate `10^(1/a) γ̇₀`, excluded, the relative viscosity increases
strictly with the crystal fraction. -/
theorem vona_strictMonoOn_fraction {ϕm a γ0 γ : ℝ} (hm : 0 < ϕm) (ha : 0 < a) (hγ0 : 0 < γ0)
    (hγ : |γ| < 10 ^ (1 / a) * γ0) :
    StrictMonoOn (fun ϕ => vona ϕm a γ0 ϕ γ) (Ico 0 ϕm) := by
  intro x hx y hy hxy
  have hle := (exponent_nonneg_iff ha hγ0).2 hγ.le
  have hne : a * (Real.log (heldRate γ0 γ) / Real.log 10) ≠ 1 := by
    intro h
    have hlog : Real.log (heldRate γ0 γ) = Real.log (10 ^ (1 / a)) := by
      have := log_ten_pos.ne'
      rw [Real.log_rpow (by norm_num)]; field_simp at h ⊢; linarith
    have heq := Real.log_injOn_pos (heldRate_pos γ0 γ)
      (show (0 : ℝ) < 10 ^ (1 / a) by positivity) hlog
    have h10 : (1 : ℝ) ≤ 10 ^ (1 / a) := Real.one_le_rpow (by norm_num) (by positivity)
    have : heldRate γ0 γ < 10 ^ (1 / a) :=
      max_lt ((div_lt_iff₀ hγ0).2 hγ) (yMin_lt_one.trans_le h10)
    linarith
  have hlt := lt_of_le_of_ne hle hne
  simp only [vona_of_mem hx.1 hx.2.le, vona_of_mem hy.1 hy.2.le]
  have h : x / ϕm < y / ϕm := div_lt_div_of_pos_right hxy hm
  exact Real.rpow_lt_rpow_of_neg (one_sub_div_pos hy.1 hy.2) (by linarith) (by linarith)

theorem vona_strictMonoOn_fraction_witness : ∃ ϕm a γ0 γ : ℝ,
    0 < ϕm ∧ 0 < a ∧ 0 < γ0 ∧ |γ| < 10 ^ (1 / a) * γ0 :=
  ⟨0.4, 1, 1, 1, by norm_num, one_pos, one_pos, by norm_num⟩

theorem vonaSlope_of_mem {ϕm a γ0 ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ ≤ ϕm) (γ : ℝ) :
    vonaSlope ϕm a γ0 ϕ γ =
      if yMin < |γ| / γ0 then 2 * a * Real.log (1 - ϕ / ϕm) / Real.log 10 else 0 := by
  simp [vonaSlope, h0, h1, absS_real]

/-- Invariant: the slope that `relative_viscosity_and_slope` returns for `Vona2011_Crystals` is
`d ln η_r / d ln γ̇`, on both sides of the cutoff, where `η_r` has a kink. -/
theorem vona_slope {ϕm a γ0 ϕ γ : ℝ} (hγ0 : 0 < γ0) (h0 : 0 ≤ ϕ) (h1 : ϕ < ϕm) (hγ : 0 < γ)
    (hc : γ / γ0 ≠ yMin) :
    HasDerivAt (vona ϕm a γ0 ϕ) (vonaSlope ϕm a γ0 ϕ γ * vona ϕm a γ0 ϕ γ / γ) γ := by
  have hX := one_sub_div_pos h0 h1
  have hcont : ContinuousAt (fun x : ℝ => |x| / γ0) γ := by fun_prop
  rw [vonaSlope_of_mem h0 h1.le, abs_of_pos hγ]
  rcases lt_or_gt_of_ne hc with h | h
  · rw [ite_eq_right h.not_gt, zero_mul, zero_div]
    refine (hasDerivAt_const γ (vona ϕm a γ0 ϕ γ)).congr_of_eventuallyEq ?_
    filter_upwards [hcont.eventually_lt_const (show |γ| / γ0 < yMin by rwa [abs_of_pos hγ])]
      with x hx
    rw [vona_of_mem h0 h1.le, vona_of_mem h0 h1.le, heldRate, heldRate, max_eq_right hx.le,
      abs_of_pos hγ, max_eq_right h.le]
  · rw [ite_eq_left h]
    have hy : 0 < γ / γ0 := div_pos hγ hγ0
    have hd := ((((((hasDerivAt_id' γ).div_const γ0).log hy.ne').div_const (Real.log 10)).const_mul
      a).const_sub 1).const_mul (-2) |>.const_rpow hX
    have hv : vona ϕm a γ0 ϕ γ =
        (1 - ϕ / ϕm) ^ (-2 * (1 - a * (Real.log (γ / γ0) / Real.log 10))) := by
      rw [vona_of_mem h0 h1.le, heldRate, abs_of_pos hγ, max_eq_left h.le]
    rw [hv]
    refine HasDerivAt.congr_of_eventuallyEq ?_ (f₁ := vona ϕm a γ0 ϕ) ?_
      (f := fun x => (1 - ϕ / ϕm) ^ (-2 * (1 - a * (Real.log (x / γ0) / Real.log 10))))
    · convert hd using 1
      have := log_ten_pos.ne'
      field_simp
    · filter_upwards [hcont.eventually_const_lt (show yMin < |γ| / γ0 by rwa [abs_of_pos hγ]),
        eventually_gt_nhds hγ] with x hx hx0
      rw [vona_of_mem h0 h1.le, heldRate, max_eq_left hx.le, abs_of_pos hx0]

theorem vona_slope_witness : ∃ ϕm _a γ0 ϕ γ : ℝ,
    0 < γ0 ∧ 0 ≤ ϕ ∧ ϕ < ϕm ∧ 0 < γ ∧ γ / γ0 ≠ yMin :=
  ⟨0.4, 0.06, 1, 0.2, 1, one_pos, by norm_num, by norm_num, one_pos, by
    rw [div_one]; exact yMin_lt_one.ne'⟩

/-! ### Suspensions -/

/-- What the constructors of the relative viscosities accept. The constructors throw an
`ArgumentError` otherwise. -/
def Law.Valid : Law ℝ → Prop
  | .none | .ishiiZuber => True
  | .roscoe ϕm n => 0 < ϕm ∧ ϕm ≤ 1 ∧ 0 < n
  | .mader r Γ => 0 < r ∧ 0 < Γ
  | .vona ϕm a γ0 => 0 < ϕm ∧ ϕm ≤ 1 ∧ 0 ≤ a ∧ 0 < γ0

/-- The fraction at which the relative viscosity diverges; for `none`, the end of the range. -/
def Law.packing : Law ℝ → ℝ
  | .roscoe ϕm _ | .vona ϕm _ _ => ϕm
  | _ => 1

/-- The relative viscosity does not depend on the strain rate. -/
def Law.RateIndependent : Law ℝ → Prop
  | .mader _ _ | .vona _ _ _ => False
  | _ => True

/-- The `Suspension` constructor rejects crystals that depend on the capillary number. -/
def Law.CrystalLaw : Law ℝ → Prop
  | .mader _ _ => False
  | _ => True

/-- The `Suspension` constructor rejects bubbles that depend on the shear rate. -/
def Law.BubbleLaw : Law ℝ → Prop
  | .vona _ _ _ => False
  | _ => True

/-- A suspension that the constructor accepts, at fractions below maximum packing. -/
structure Admissible (c g : Law ℝ) (ϕx ϕg : ℝ) : Prop where
  crystals : c.Valid ∧ c.CrystalLaw
  bubbles : g.Valid ∧ g.BubbleLaw
  ϕx_nonneg : 0 ≤ ϕx
  ϕx_lt : ϕx < c.packing
  ϕg_nonneg : 0 ≤ ϕg
  ϕb_lt : ϕg / (1 - ϕx) < g.packing

/-- What a suspension needs of the creep law of the melt at fixed temperature: a stress that
increases strictly from zero, the inverse strain rate, and the two derivatives. -/
structure Melt.Valid (m : Melt ℝ) : Prop where
  τII_zero : m.τII 0 = 0
  mono : StrictMonoOn m.τII (Ici 0)
  deriv : ∀ ε, 0 < ε → HasDerivAt m.τII (m.dτII ε) ε
  εII_pos : ∀ τ, 0 < τ → 0 < m.εII τ
  τII_εII : ∀ τ, 0 < τ → m.τII (m.εII τ) = τ
  derivε : ∀ τ, 0 < τ → HasDerivAt m.εII (m.dεII τ) τ

theorem Melt.Valid.τII_pos {m : Melt ℝ} (hm : m.Valid) {ε : ℝ} (hε : 0 < ε) : 0 < m.τII ε :=
  hm.τII_zero ▸ hm.mono self_mem_Ici hε.le hε

theorem Melt.Valid.εII_τII {m : Melt ℝ} (hm : m.Valid) {ε : ℝ} (hε : 0 < ε) :
    m.εII (m.τII ε) = ε :=
  hm.mono.injOn (hm.εII_pos _ (hm.τII_pos hε)).le hε.le (hm.τII_εII _ (hm.τII_pos hε))

/-- `LinearViscous(; η)` -/
noncomputable def newtonian (η : ℝ) : Melt ℝ where
  τII ε := 2 * η * ε
  dτII _ := 2 * η
  εII τ := τ / η / 2
  dεII _ := 1 / η / 2

theorem newtonian_valid {η : ℝ} (hη : 0 < η) : (newtonian η).Valid where
  τII_zero := by simp [newtonian]
  mono := fun a _ b _ hab => by simp only [newtonian]; gcongr
  deriv := fun ε _ => by simpa [newtonian] using (hasDerivAt_id' ε).const_mul (2 * η)
  εII_pos := fun τ hτ => by simp only [newtonian]; positivity
  τII_εII := fun τ _ => by simp only [newtonian]; field_simp
  derivε := fun τ _ => ((hasDerivAt_id' τ).div_const η).div_const 2

theorem Law.packing_le_one {f : Law ℝ} (hf : f.Valid) : f.packing ≤ 1 := by
  cases f <;> simp only [Law.packing, Law.Valid] at * <;> first | exact le_rfl | exact hf.2.1

theorem Law.η_pos {f : Law ℝ} {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < f.packing) (x : ℝ) :
    0 < f.η ϕ x := by
  cases f <;> simp only [Law.packing, Law.η] at *
  · rw [noEffect_of_mem h0 h1.le]; exact one_pos
  · rw [roscoe_of_mem h0 h1.le]; exact Real.rpow_pos_of_pos (one_sub_div_pos h0 h1) _
  · rw [ishiiZuber_of_mem h0 h1.le]; have : 0 < 1 - ϕ := by linarith
    positivity
  · exact mader_pos h0 h1 x
  · exact vona_pos h0 h1 x

theorem Law.η_const {f : Law ℝ} (hf : f.RateIndependent) (ϕ x y : ℝ) : f.η ϕ x = f.η ϕ y := by
  cases f <;> first | rfl | exact hf.elim

theorem Admissible.lt_one {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) : ϕx < 1 :=
  h.ϕx_lt.trans_le (Law.packing_le_one h.crystals.1)

theorem Admissible.ϕb_nonneg {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) :
    0 ≤ ϕg / (1 - ϕx) := div_nonneg h.ϕg_nonneg (by linarith [h.lt_one])

theorem bubbleFraction_of_le {ϕx ϕg : ℝ} (hx : ϕx < 1) (hg : ϕg / (1 - ϕx) ≤ 1) :
    bubbleFraction ϕx ϕg = ϕg / (1 - ϕx) := by
  have h : 0 < 1 - ϕx := by linarith
  have hg' := (div_le_one h).1 hg
  simp [bubbleFraction, h.ne', not_lt.2 hg']

theorem Admissible.bubbleFraction_eq {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) :
    bubbleFraction ϕx ϕg = ϕg / (1 - ϕx) :=
  bubbleFraction_of_le h.lt_one (h.ϕb_lt.le.trans (Law.packing_le_one h.bubbles.1))

theorem bubbleη_pos {g : Law ℝ} {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < g.packing) (m : Melt ℝ) (ε : ℝ) :
    0 < bubbleη g m ε ϕ := by
  cases g <;> first
    | exact mader_pos h0 h1 _
    | exact Law.η_pos h0 h1 0

theorem Admissible.ηr_pos {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) (m : Melt ℝ)
    (ε : ℝ) : 0 < ηr c g m ε ϕx ϕg :=
  mul_pos (Law.η_pos h.ϕx_nonneg h.ϕx_lt _)
    (h.bubbleFraction_eq ▸ bubbleη_pos h.ϕb_nonneg h.ϕb_lt m _)

theorem ηr_const {c g : Law ℝ} (hc : c.RateIndependent) (hg : g.RateIndependent) (m : Melt ℝ)
    (ε ϕx ϕg : ℝ) : ηr c g m ε ϕx ϕg = ηrConst c g ϕx ϕg := by
  simp only [ηr, ηrConst]
  rw [Law.η_const hc ϕx (2 * ε) 0]
  cases g <;> first | rfl | exact hg.elim

/-- Witness of an admissible suspension: `Roscoe1952_Crystals(ϕ_max = 0.6)` and
`IshiiZuber1979_Bubbles()`. -/
theorem admissible_example : Admissible (.roscoe 0.6 2.5) .ishiiZuber 0.3 0.2 := by
  constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]

/-- Witness with rate-dependent laws: `Vona2011_Crystals` and `Mader2013_Bubbles`. -/
theorem admissible_example_rate : Admissible (.vona 0.4 0.06 1) (.mader 1e-4 0.3) 0.2 0.1 := by
  constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]

/-- "A Newtonian melt viscosity `η_melt` becomes `η = η_melt η_{r,x} η_{r,g}`" and "a melt law with
stress exponent `n` [...] its viscosity grows by `(η_{r,x} η_{r,g})^(1/n)`", with the crystals at
`ϕ_x` and the bubbles at `ϕ_b = ϕ_gas / (1 - ϕ_x)`: at the same strain rate the stress grows by that
factor. -/
theorem τII_power_melt {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg)
    (hc : c.RateIndependent) (hg : g.RateIndependent) {m : Melt ℝ} {C n : ℝ} (_hn : 0 < n)
    (hm : ∀ ε, 0 ≤ ε → m.τII ε = C * ε ^ (1 / n)) {ε : ℝ} (hε : 0 ≤ ε) :
    τII c g m ε ϕx ϕg = (c.η ϕx 0 * g.η (ϕg / (1 - ϕx)) 0) ^ (1 / n) * m.τII ε := by
  have hp := (h.ηr_pos m ε).le
  have hr := ηr_const hc hg m ε ϕx ϕg
  rw [τII, hm _ (mul_nonneg hp hε), hm _ hε, Real.mul_rpow hp hε, hr, ηrConst,
    h.bubbleFraction_eq]; ring

theorem τII_power_melt_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    c.RateIndependent ∧ g.RateIndependent ∧ ∃ (m : Melt ℝ) (C n : ℝ), 0 < n ∧
      (∀ ε, 0 ≤ ε → m.τII ε = C * ε ^ (1 / n)) ∧ ∃ ε : ℝ, 0 ≤ ε :=
  ⟨_, _, _, _, admissible_example, trivial, trivial, newtonian 1, 2, 1, one_pos,
    fun ε _ => by simp [newtonian], 1, zero_le_one⟩

/-- Invariant: without crystals and bubbles, `ϕ_x = ϕ_gas = 0`, the suspension has the stress of the
melt, for every combination of relative viscosities that the constructor accepts. -/
theorem τII_zero_fractions {c g : Law ℝ} (h : Admissible c g 0 0) (m : Melt ℝ) (ε : ℝ) :
    τII c g m ε 0 0 = m.τII ε := by
  have h1 : ∀ (f : Law ℝ) (x : ℝ), 0 < f.packing → f.η 0 x = 1 := by
    intro f x hf
    cases f <;> simp only [Law.packing, Law.η] at *
    · exact noEffect_of_mem le_rfl zero_le_one
    · rw [roscoe_of_mem le_rfl hf.le]; simp
    · rw [ishiiZuber_of_mem le_rfl zero_le_one]; simp
    · exact (mader_dilute x).1
    · rw [vona_of_mem le_rfl hf.le]; simp
  have h2 : ∀ e, bubbleη g m e 0 = 1 := by
    intro e
    have hp : 0 < g.packing := by simpa using h.ϕb_lt
    cases g <;> first
      | exact (mader_dilute _).1
      | exact h1 _ 0 hp
  rw [τII, ηr, h.bubbleFraction_eq, zero_div, h1 c _ h.ϕx_lt, h2, one_mul, one_mul]

theorem τII_zero_fractions_witness : ∃ c g : Law ℝ, Admissible c g 0 0 :=
  ⟨.vona 0.4 0.06 1, .mader 1e-4 0.3, by
    constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]⟩

theorem Law.fluidity_mul_η {f : Law ℝ} {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < f.packing) :
    f.fluidity ϕ * f.η ϕ 0 = 1 := by
  cases f <;> simp only [Law.packing, Law.η] at *
  · simp [Law.fluidity, noEffect_of_mem h0 h1.le]
  · rw [roscoe_of_mem h0 h1.le, Real.rpow_neg (one_sub_div_pos h0 h1).le]
    simp only [Law.fluidity, le_real, h0, h1.le, decide_true, Bool.and_self, ite_true, rpow_real]
    exact mul_inv_cancel₀ (Real.rpow_pos_of_pos (one_sub_div_pos h0 h1) _).ne'
  · have : 1 - ϕ ≠ 0 := by linarith
    simp [Law.fluidity, ishiiZuber_of_mem h0 h1.le, h0, h1.le, this]
  · have : 1 - ϕ ≠ 0 := by linarith
    simp [Law.fluidity, mader_of_mem h0 h1.le, maderY_def, h0, h1.le, this]
  · have hX := one_sub_div_pos h0 h1
    rw [vona_of_mem h0 h1.le, heldRate, abs_zero, zero_div, max_eq_right yMin_pos.le, neg_mul,
      Real.rpow_neg hX.le]
    simp only [Law.fluidity, le_real, h0, h1.le, decide_true, Bool.and_self, ite_true, rpow_real,
      log_real]
    exact mul_inv_cancel₀ (Real.rpow_pos_of_pos hX _).ne'

theorem bubbleη_zero {g : Law ℝ} {m : Melt ℝ} (hm : m.τII 0 = 0) (ϕ : ℝ) :
    bubbleη g m 0 ϕ = g.η ϕ 0 := by
  cases g <;> simp [bubbleη, Law.η, hm, capillary]

theorem Admissible.fluidity_mul_ηrConst {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) :
    fluidity c g ϕx ϕg * ηrConst c g ϕx ϕg = 1 := by
  rw [fluidity, ηrConst, h.bubbleFraction_eq, mul_mul_mul_comm,
    Law.fluidity_mul_η h.ϕx_nonneg h.ϕx_lt,
    Law.fluidity_mul_η h.ϕb_nonneg h.ϕb_lt, one_mul]

/-- Invariant: the fluidity that `compute_εII` and `dεII_dτII` use is `1 / η_r` at zero strain rate,
for every pair of relative viscosities that the constructor accepts, so that `compute_εII` and
`compute_τII` have inverse slopes at zero stress. -/
theorem fluidity_eq_inv_ηr {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) {m : Melt ℝ}
    (hm : m.Valid) : fluidity c g ϕx ϕg = 1 / ηr c g m 0 ϕx ϕg := by
  have hr : ηr c g m 0 ϕx ϕg = ηrConst c g ϕx ϕg := by
    simp only [ηr, ηrConst, bubbleRate_eq, mul_zero, bubbleη_zero hm.τII_zero]
  rw [eq_div_iff (h.ηr_pos m 0).ne', hr, h.fluidity_mul_ηrConst]

theorem fluidity_eq_inv_ηr_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    ∃ m : Melt ℝ, m.Valid :=
  ⟨_, _, _, _, admissible_example_rate, _, newtonian_valid one_pos⟩

theorem Law.fluidity_packing {f : Law ℝ} (hf : f.Valid) (hn : f ≠ .none) :
    f.fluidity f.packing = 0 := by
  cases f <;> simp only [Law.packing, Law.fluidity, Law.Valid] at *
  · exact (hn rfl).elim
  · simp [hf.1.le, hf.1.ne', Real.zero_rpow hf.2.2.ne']
  · simp
  · simp
  · rename_i ϕm a γ0
    have hl : Real.log yMin / Real.log 10 < 0 :=
      div_neg_of_neg_of_pos (Real.log_neg yMin_pos yMin_lt_one) log_ten_pos
    have he : 2 * (1 - a * (Real.log yMin / Real.log 10)) ≠ 0 :=
      (show 0 < 2 * (1 - a * (Real.log yMin / Real.log 10)) by
        nlinarith [mul_nonneg hf.2.2.1 (neg_nonneg.2 hl.le)]).ne'
    simp [hf.1.le, hf.1.ne', Real.zero_rpow he]

/-- "At maximum packing `η_r` is infinite: `compute_εII` and `dεII_dτII` return zero at every
stress", if the crystals reach their maximum packing fraction or the bubbles of the bubbly melt
reach theirs. The derivative excludes zero stress, where that of a melt with a stress exponent below
1 is infinite and Julia returns `NaN`. The law `nothing` has no maximum packing. "Without gas
`ϕ_b = 0`, also at `ϕ_x = 1`", so that `Roscoe1952_Crystals(ϕ_max = 1)` is covered at its maximum
packing. -/
theorem εII_packing {c g : Law ℝ} (hc : c.Valid ∧ c.CrystalLaw) (hg : g.Valid ∧ g.BubbleLaw)
    {ϕx ϕg : ℝ} (_hx0 : 0 ≤ ϕx) (_hx : ϕx ≤ c.packing) (hx1 : ϕx < 1 ∨ ϕg = 0) (_hg0 : 0 ≤ ϕg)
    (hb : ϕg / (1 - ϕx) ≤ g.packing)
    (hp : (c ≠ .none ∧ ϕx = c.packing) ∨ (g ≠ .none ∧ ϕg / (1 - ϕx) = g.packing))
    (m : Melt ℝ) (τ : ℝ) :
    εII c g m τ ϕx ϕg = 0 ∧ (τ ≠ 0 → dεII_dτII c g m τ ϕx ϕg = 0) := by
  have h : fluidity c g ϕx ϕg = 0 := by
    rcases hp with ⟨hn, h⟩ | ⟨hn, h⟩
    · rw [fluidity, h, Law.fluidity_packing hc.1 hn, zero_mul]
    · have h1 : ϕx < 1 := hx1.resolve_right fun h0 => by
        have hg1 := hg.1
        rw [h0, zero_div] at h
        cases g <;> simp only [Law.packing, Law.Valid] at h hg1 <;> linarith
      rw [fluidity, bubbleFraction_of_le h1 (hb.trans (Law.packing_le_one hg.1)), h,
        Law.fluidity_packing hg.1 hn, mul_zero]
  simp [εII, dεII_dτII, h]

theorem εII_packing_witness : ∃ c g : Law ℝ, (c.Valid ∧ c.CrystalLaw) ∧ (g.Valid ∧ g.BubbleLaw) ∧
    ∃ ϕx ϕg : ℝ, 0 ≤ ϕx ∧ ϕx ≤ c.packing ∧ (ϕx < 1 ∨ ϕg = 0) ∧ 0 ≤ ϕg ∧
      ϕg / (1 - ϕx) ≤ g.packing ∧
      ((c ≠ .none ∧ ϕx = c.packing) ∨ (g ≠ .none ∧ ϕg / (1 - ϕx) = g.packing)) :=
  ⟨.roscoe 1 2.5, .mader 1e-4 0.3, by norm_num [Law.Valid, Law.CrystalLaw],
    by norm_num [Law.Valid, Law.BubbleLaw], 1, 0, by norm_num, le_rfl, Or.inr rfl,
    le_rfl, by norm_num [Law.packing], Or.inl ⟨by simp, rfl⟩⟩

/-- `compute_εII` and `compute_τII` of a suspension whose relative viscosities do not depend on the
strain rate are inverses of each other: `ε̇ = ε̇_law(τ) / (η_{r,x} η_{r,g})`. -/
theorem εII_inverse {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg)
    (hc : c.RateIndependent) (hg : g.RateIndependent) {m : Melt ℝ} (hm : m.Valid) :
    (∀ ε, 0 < ε → εII c g m (τII c g m ε ϕx ϕg) ϕx ϕg = ε) ∧
      ∀ τ, 0 < τ → τII c g m (εII c g m τ ϕx ϕg) ϕx ϕg = τ := by
  have hp : 0 < ηrConst c g ϕx ϕg := ηr_const hc hg m 0 ϕx ϕg ▸ h.ηr_pos m 0
  have hf : fluidity c g ϕx ϕg = 1 / ηrConst c g ϕx ϕg :=
    (eq_div_iff hp.ne').2 h.fluidity_mul_ηrConst
  refine ⟨fun ε hε => ?_, fun τ hτ => ?_⟩
  · rw [εII, τII, ηr_const hc hg, hm.εII_τII (mul_pos hp hε), hf, mul_one_div,
      mul_div_cancel_left₀ _ hp.ne']
  · rw [εII, τII, ηr_const hc hg, hf, mul_one_div, mul_div_cancel₀ _ hp.ne', hm.τII_εII τ hτ]

theorem εII_inverse_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    c.RateIndependent ∧ g.RateIndependent ∧ ∃ m : Melt ℝ, m.Valid :=
  ⟨_, _, _, _, admissible_example, trivial, trivial, _, newtonian_valid one_pos⟩

/-- Invariant: `dεII_dτII` of a suspension whose relative viscosities do not depend on the strain
rate is the derivative of `compute_εII`. -/
theorem hasDerivAt_εII {c g : Law ℝ} {ϕx ϕg : ℝ} (_h : Admissible c g ϕx ϕg)
    (_hc : c.RateIndependent) (_hg : g.RateIndependent) {m : Melt ℝ} (hm : m.Valid) {τ : ℝ}
    (hτ : 0 < τ) : HasDerivAt (fun τ => εII c g m τ ϕx ϕg) (dεII_dτII c g m τ ϕx ϕg) τ :=
  (hm.derivε τ hτ).mul_const _

theorem hasDerivAt_εII_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    c.RateIndependent ∧ g.RateIndependent ∧ ∃ m : Melt ℝ, m.Valid ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨_, _, _, _, admissible_example, trivial, trivial, _, newtonian_valid one_pos, 1, one_pos⟩

/-- "`compute_εII` solves for `ε̇` by Newton iteration": for relative viscosities that depend on the
strain rate, a root `x` of the residual gives a strain rate `exp(x)` at which `compute_τII` returns
the given stress, and every positive strain rate with that stress is such a root. -/
theorem lnResidual_root {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) {m : Melt ℝ}
    (hm : m.Valid) {τ : ℝ} (hτ : 0 < τ) (x : ℝ) :
    lnResidual c g m x τ ϕx ϕg = 0 ↔ τII c g m (Real.exp x) ϕx ϕg = τ := by
  have hp := h.ηr_pos m (Real.exp x)
  have he := hm.εII_pos τ hτ
  have hq := mul_pos hp (Real.exp_pos x)
  simp only [lnResidual, τII, exp_real, log_real]
  rw [sub_eq_zero]
  conv_lhs => rw [← Real.log_exp x, Real.exp_log (Real.exp_pos x), ← Real.log_mul hp.ne'
    (Real.exp_pos x).ne']
  constructor
  · intro hl
    rw [Real.log_injOn_pos hq he hl, hm.τII_εII τ hτ]
  · intro hl
    rw [← hl, hm.εII_τII hq]

theorem lnResidual_root_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    ∃ m : Melt ℝ, m.Valid ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨_, _, _, _, admissible_example_rate, _, newtonian_valid one_pos, 1, one_pos⟩

/-- "`τ(ε̇)` is odd", which `compute_εII` uses for negative stresses: if the stress of the melt is
odd, so is the stress of the suspension, for every pair of relative viscosities. -/
theorem τII_odd {c g : Law ℝ} {ϕx ϕg : ℝ} (_h : Admissible c g ϕx ϕg) {m : Melt ℝ}
    (hm : ∀ ε, m.τII (-ε) = -m.τII ε) (ε : ℝ) :
    τII c g m (-ε) ϕx ϕg = -τII c g m ε ϕx ϕg := by
  have h1 : ∀ x, c.η ϕx (-x) = c.η ϕx x := by
    intro x
    cases c <;> simp [Law.η, mader, maderY, vona, absS_real]
  have h2 : ∀ e ϕ, bubbleη g m (-e) ϕ = bubbleη g m e ϕ := by
    intro e ϕ
    cases g <;> simp [bubbleη, hm, capillary, mader, maderY, neg_div]
  simp only [τII, ηr, bubbleRate_eq, mul_neg, h1, h2, hm]

theorem τII_odd_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    ∃ m : Melt ℝ, ∀ ε, m.τII (-ε) = -m.τII ε :=
  ⟨_, _, _, _, admissible_example_rate, newtonian 1, fun ε => by simp [newtonian]⟩

theorem crystal_logSlope {c : Law ℝ} (hv : c.Valid) (hc : c.CrystalLaw) {ϕ x : ℝ} (h0 : 0 ≤ ϕ)
    (h1 : ϕ < c.packing) (hx : 0 < x) (hk : ∀ ϕm a γ0, c = .vona ϕm a γ0 → x / γ0 ≠ yMin) :
    LogSlope (c.η ϕ) (c.slope ϕ x) x := by
  cases c with
  | none => exact LogSlope.const _ x
  | roscoe => exact LogSlope.const _ x
  | ishiiZuber => exact LogSlope.const _ x
  | mader => exact hc.elim
  | vona ϕm a γ0 => exact vona_slope hv.2.2.2 h0 h1 hx (hk _ _ _ rfl)

theorem bubble_logSlope {g : Law ℝ} (hv : g.Valid) {m : Melt ℝ} (hm : m.Valid) {ϕ ε : ℝ}
    (h0 : 0 ≤ ϕ) (h1 : ϕ < g.packing) (hε : 0 < ε) :
    LogSlope (fun ε => bubbleη g m ε ϕ) (bubbleSlope g m ε ϕ) ε := by
  cases g with
  | none => exact LogSlope.const _ ε
  | roscoe => exact LogSlope.const _ ε
  | ishiiZuber => exact LogSlope.const _ ε
  | vona => exact LogSlope.const _ ε
  | mader r Γ =>
    have hτ := hm.τII_pos hε
    have hCa : 0 < capillary r Γ (m.τII ε) := div_pos (mul_pos hv.1 hτ) hv.2
    have hs : LogSlope (fun e => capillary r Γ (m.τII e)) (ε * m.dτII ε / m.τII ε) ε := by
      have he : ε * m.dτII ε / m.τII ε * capillary r Γ (m.τII ε) / ε = r * m.dτII ε / Γ := by
        simp only [capillary]; field_simp
      unfold LogSlope; rw [he]
      exact ((hm.deriv ε hε).const_mul r).div_const Γ
    have := LogSlope.comp (f := mader ϕ) (g := fun e => capillary r Γ (m.τII e))
      (mader_slope h0 h1 hCa) hs hCa.ne'
    simp only [bubbleη, bubbleSlope, isZero_real, hτ.ne', decide_false, Bool.false_eq_true,
      ite_false]
    convert this using 1; ring

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII`, for every pair of relative
viscosities that the constructor accepts, including the dependence of `η_r` on the strain rate. The
one exception is the strain rate at which `Vona2011_Crystals` starts to hold `η_r` constant, where
the stress has a kink. -/
theorem hasDerivAt_τII {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) {m : Melt ℝ}
    (hm : m.Valid) {ε : ℝ} (hε : 0 < ε)
    (hk : ∀ ϕm a γ0, c = .vona ϕm a γ0 → 2 * ε / γ0 ≠ yMin) :
    HasDerivAt (fun ε => τII c g m ε ϕx ϕg) (dτII_dεII c g m ε ϕx ϕg) ε := by
  have h1x : 0 < 1 - ϕx := by linarith [h.lt_one]
  have hηx := Law.η_pos h.ϕx_nonneg h.ϕx_lt (2 * ε)
  have h2 : LogSlope (fun e : ℝ => 2 * e) 1 ε := by
    simpa using (LogSlope.const 2 ε).mul (LogSlope.id hε.ne')
  have hc : LogSlope (fun e => c.η ϕx (2 * e)) (c.slope ϕx (2 * ε)) ε := by
    simpa using LogSlope.comp (crystal_logSlope h.crystals.1 h.crystals.2 h.ϕx_nonneg h.ϕx_lt
      (by positivity) hk) h2 (by positivity)
  have hb := (hc.sqrt_div hηx h1x).mul (LogSlope.id hε.ne')
  have hb0 : 0 < √(c.η ϕx (2 * ε) / (1 - ϕx)) * ε :=
    mul_pos (Real.sqrt_pos.2 (div_pos hηx h1x)) hε
  have hg := LogSlope.comp (f := fun e => bubbleη g m e (ϕg / (1 - ϕx)))
    (g := fun e => √(c.η ϕx (2 * e) / (1 - ϕx)) * e)
    (bubble_logSlope h.bubbles.1 hm h.ϕb_nonneg h.ϕb_lt hb0) hb hb0.ne'
  have hr : LogSlope (fun e => ηr c g m e ϕx ϕg * e) (1 + ηrSlope c g m ε ϕx ϕg) ε := by
    have := (hc.mul hg).mul (LogSlope.id hε.ne')
    simp only [ηr, ηrSlope, bubbleRate_eq, h.bubbleFraction_eq]
    convert this using 1; ring
  have hp := mul_pos (h.ηr_pos m ε) hε
  have := HasDerivAt.comp (h := fun e => ηr c g m e ϕx ϕg * e) ε (hm.deriv _ hp) hr
  have he : dτII_dεII c g m ε ϕx ϕg = m.dτII (ηr c g m ε ϕx ϕg * ε) *
      ((1 + ηrSlope c g m ε ϕx ϕg) * (ηr c g m ε ϕx ϕg * ε) / ε) := by
    unfold dτII_dεII; field_simp
  rw [he]; exact this

theorem hasDerivAt_τII_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    ∃ m : Melt ℝ, m.Valid ∧ ∃ ε : ℝ, 0 < ε ∧
      ∀ ϕm a γ0, c = .vona ϕm a γ0 → 2 * ε / γ0 ≠ yMin :=
  ⟨_, _, _, _, admissible_example_rate, _, newtonian_valid one_pos, 1, one_pos, by
    rintro _ _ _ ⟨⟩; unfold yMin; norm_num⟩

theorem Melt.Valid.dεII_mul_dτII {m : Melt ℝ} (hm : m.Valid) {τ : ℝ} (hτ : 0 < τ) :
    m.dεII τ * m.dτII (m.εII τ) = 1 := by
  have he := hm.εII_pos τ hτ
  have h1 : HasDerivAt m.εII (m.dεII τ) (m.τII (m.εII τ)) := by
    rw [hm.τII_εII τ hτ]; exact hm.derivε τ hτ
  have h2 := HasDerivAt.comp (m.εII τ) h1 (hm.deriv _ he)
  refine h2.unique ((hasDerivAt_id' (m.εII τ)).congr_of_eventuallyEq ?_)
  filter_upwards [eventually_gt_nhds he] with x hx
  exact hm.εII_τII hx

/-- Invariant: for relative viscosities that depend on the strain rate, `dεII_dτII` is the
derivative of the strain rate `e(τ)` that has the given stress, where `e` is continuous and the
stress has a slope `1 + d ln η_r / d ln ε̇ ≠ 0` and no kink from `Vona2011_Crystals`. -/
theorem hasDerivAt_εII_rate {c g : Law ℝ} {ϕx ϕg : ℝ} (h : Admissible c g ϕx ϕg) {m : Melt ℝ}
    (hm : m.Valid) {e : ℝ → ℝ} {τ : ℝ} (hτ : 0 < τ) (he : 0 < e τ) (hc : ContinuousAt e τ)
    (hinv : ∀ᶠ t in 𝓝 τ, τII c g m (e t) ϕx ϕg = t)
    (hk : ∀ ϕm a γ0, c = .vona ϕm a γ0 → 2 * e τ / γ0 ≠ yMin)
    (hs : 1 + ηrSlope c g m (e τ) ϕx ϕg ≠ 0) :
    HasDerivAt e (dεII_dτII_rate c g m τ (e τ) ϕx ϕg) τ := by
  have hp := h.ηr_pos m (e τ)
  have hq : ηr c g m (e τ) ϕx ϕg * e τ = m.εII τ := by
    have : m.τII (ηr c g m (e τ) ϕx ϕg * e τ) = τ := hinv.self_of_nhds
    rw [← hm.εII_τII (mul_pos hp he), this]
  have hd := hm.dεII_mul_dτII hτ
  have h0 : m.dτII (m.εII τ) ≠ 0 := right_ne_zero_of_mul_eq_one hd
  have hf : dτII_dεII c g m (e τ) ϕx ϕg ≠ 0 := by
    rw [dτII_dεII, hq]; exact mul_ne_zero (mul_ne_zero hp.ne' hs) h0
  have := HasDerivAt.of_local_left_inverse hc (hasDerivAt_τII h hm he hk) hf hinv
  have hv : dεII_dτII_rate c g m τ (e τ) ϕx ϕg = (dτII_dεII c g m (e τ) ϕx ϕg)⁻¹ := by
    refine eq_inv_of_mul_eq_one_left ?_
    rw [dεII_dτII_rate, dτII_dεII, hq, div_mul_eq_mul_div,
      div_eq_one_iff_eq (mul_ne_zero hp.ne' hs)]
    linear_combination (ηr c g m (e τ) ϕx ϕg * (1 + ηrSlope c g m (e τ) ϕx ϕg)) * hd
  rw [hv]; exact this

theorem hasDerivAt_εII_rate_witness : ∃ (c g : Law ℝ) (ϕx ϕg : ℝ), Admissible c g ϕx ϕg ∧
    ∃ m : Melt ℝ, m.Valid ∧ ∃ (e : ℝ → ℝ) (τ : ℝ), 0 < τ ∧ 0 < e τ ∧ ContinuousAt e τ ∧
      (∀ᶠ t in 𝓝 τ, τII c g m (e t) ϕx ϕg = t) ∧
      (∀ ϕm a γ0, c = .vona ϕm a γ0 → 2 * e τ / γ0 ≠ yMin) ∧
      1 + ηrSlope c g m (e τ) ϕx ϕg ≠ 0 := by
  have hv : ∀ x : ℝ, vona 0.4 0 1 0.2 x = 4 := by
    intro x
    rw [vona_of_mem (by norm_num) (by norm_num), zero_mul, sub_zero, mul_one,
      show (-2 : ℝ) = ((-2 : ℤ) : ℝ) by norm_num, Real.rpow_intCast]
    norm_num
  refine ⟨.vona 0.4 0 1, .none, 0.2, 0, ?_, _, newtonian_valid one_pos, fun t => t / 8, 1,
    one_pos, by norm_num, by fun_prop, Eventually.of_forall fun t => ?_, ?_, ?_⟩
  · constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]
  · rw [τII, ηr, bubbleFraction_of_le (by norm_num) (by norm_num), zero_div]
    simp only [bubbleη, Law.η, hv, newtonian, noEffect_of_mem le_rfl zero_le_one]
    ring
  · rintro _ _ _ ⟨⟩; unfold yMin; norm_num
  · simp [ηrSlope, bubbleSlope, Law.slope, vonaSlope]

theorem heldStress_lt {q x y : ℝ} (hq : 0 < q) (hxy : x < y) :
    max x yMin ^ (q - 1) * x < max y yMin ^ (q - 1) * y := by
  have hy0 := yMin_pos
  have hpow : ∀ z : ℝ, 0 < z → z ^ (q - 1) * z = z ^ q := fun z hz => by
    rw [Real.rpow_sub_one hz.ne', div_mul_cancel₀ _ hz.ne']
  have hlow : ∀ {u v : ℝ}, u < v → v ≤ yMin →
      max u yMin ^ (q - 1) * u < max v yMin ^ (q - 1) * v := fun {u v} huv hv => by
    rw [max_eq_right (huv.le.trans hv), max_eq_right hv]
    exact mul_lt_mul_of_pos_left huv (Real.rpow_pos_of_pos hy0 _)
  have hhigh : ∀ {u v : ℝ}, yMin ≤ u → u < v →
      max u yMin ^ (q - 1) * u < max v yMin ^ (q - 1) * v := fun {u v} hu huv => by
    rw [max_eq_left hu, max_eq_left (hu.trans huv.le), hpow u (hy0.trans_le hu),
      hpow v (hy0.trans_le (hu.trans huv.le))]
    exact Real.rpow_lt_rpow (hy0.le.trans hu) huv hq
  rcases le_or_gt y yMin with h | h
  · exact hlow hxy h
  · rcases le_or_gt yMin x with h' | h'
    · exact hhigh h' hxy
    · exact (hlow h' le_rfl).trans (hhigh le_rfl h)

/-- `ηr ε̇` of a suspension with `Vona2011_Crystals` and rate-independent bubbles, as a power law of
the held shear rate. -/
theorem ηr_vona {ϕm a γ0 ϕx ϕg : ℝ} {g : Law ℝ} (h : Admissible (.vona ϕm a γ0) g ϕx ϕg)
    (hg : g.RateIndependent) (m : Melt ℝ) {ε : ℝ} (hε : 0 ≤ ε) :
    ηr (.vona ϕm a γ0) g m ε ϕx ϕg * ε =
      (1 - ϕx / ϕm) ^ (-2 : ℝ) * g.η (ϕg / (1 - ϕx)) 0 * (γ0 / 2) *
        (max (2 * ε / γ0) yMin ^ (flowIndex ϕm a ϕx - 1) * (2 * ε / γ0)) := by
  have hγ0 := h.crystals.1.2.2.2
  have hb : ∀ e, bubbleη g m e (ϕg / (1 - ϕx)) = g.η (ϕg / (1 - ϕx)) 0 := by
    intro e; cases g <;> first | rfl | exact hg.elim
  have hv : (Law.vona ϕm a γ0).η ϕx (2 * ε) = vona ϕm a γ0 ϕx (2 * ε) := rfl
  have hlt : ϕx < ϕm := h.ϕx_lt
  simp only [ηr, h.bubbleFraction_eq, hb, hv]
  rw [vona_eq_power h.ϕx_nonneg hlt, heldRate, abs_of_nonneg (by positivity)]
  field_simp

/-- "The stress increases with shear rate where `n > 0`": with `Vona2011_Crystals` of positive flow
index `n = 1 + 2 a log₁₀(1 - ϕ_x/ϕ_m)` and bubbles that do not depend on the strain rate, the stress
of the suspension increases strictly from zero strain rate on, so at most one strain rate has a
given stress. -/
theorem τII_vona_strictMonoOn {ϕm a γ0 ϕx ϕg : ℝ} {g : Law ℝ}
    (h : Admissible (.vona ϕm a γ0) g ϕx ϕg) (hg : g.RateIndependent) {m : Melt ℝ} (hm : m.Valid)
    (hn : 0 < 1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10)) :
    StrictMonoOn (fun ε => τII (.vona ϕm a γ0) g m ε ϕx ϕg) (Ici 0) := by
  intro x hx y hy hxy
  have hγ0 := h.crystals.1.2.2.2
  refine hm.mono (mul_nonneg (h.ηr_pos m x).le hx) (mul_nonneg (h.ηr_pos m y).le hy) ?_
  rw [ηr_vona h hg m hx, ηr_vona h hg m hy]
  have hK : 0 < (1 - ϕx / ϕm) ^ (-2 : ℝ) * g.η (ϕg / (1 - ϕx)) 0 * (γ0 / 2) :=
    mul_pos (mul_pos (Real.rpow_pos_of_pos (one_sub_div_pos h.ϕx_nonneg h.ϕx_lt) _)
      (Law.η_pos h.ϕb_nonneg h.ϕb_lt 0)) (by positivity)
  exact mul_lt_mul_of_pos_left (heldStress_lt hn
    (div_lt_div_of_pos_right (by linarith) hγ0)) hK

theorem τII_vona_strictMonoOn_witness : ∃ (ϕm a γ0 ϕx ϕg : ℝ) (g : Law ℝ),
    Admissible (.vona ϕm a γ0) g ϕx ϕg ∧ g.RateIndependent ∧ ∃ m : Melt ℝ, m.Valid ∧
      0 < 1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10) := by
  refine ⟨0.4, 0.06, 1, 0.2, 0.1, .ishiiZuber, ?_, trivial, _, newtonian_valid one_pos, ?_⟩
  · constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]
  · have h10 := log_ten_pos
    have h : -1 ≤ Real.log (1 - 0.2 / 0.4) / Real.log 10 := by
      rw [le_div_iff₀ h10, neg_one_mul, ← Real.log_inv]
      exact Real.log_le_log (by norm_num) (by norm_num)
    linarith

/-- "The stress increases with shear rate where `n > 0` [...]; closer to maximum packing it does
not": with a flow index `n ≤ 0`, the stress does not increase between any two shear rates above the
cutoff `10⁻³⁰ γ̇₀`. -/
theorem τII_vona_antitoneOn {ϕm a γ0 ϕx ϕg : ℝ} {g : Law ℝ}
    (h : Admissible (.vona ϕm a γ0) g ϕx ϕg) (hg : g.RateIndependent) {m : Melt ℝ} (hm : m.Valid)
    (hn : 1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10) ≤ 0) :
    AntitoneOn (fun ε => τII (.vona ϕm a γ0) g m ε ϕx ϕg) (Ici (10 ^ (-30 : ℤ) * γ0 / 2)) := by
  have hγ0 := h.crystals.1.2.2.2
  have hyM : (yMin : ℝ) = 10 ^ (-30 : ℤ) := by unfold yMin; norm_num
  intro x hx y hy hxy
  have hx1 : 10 ^ (-30 : ℤ) * γ0 / 2 ≤ x := hx
  have hx0 : 0 < x := lt_of_lt_of_le (by positivity) hx1
  have hy0 : 0 < y := hx0.trans_le hxy
  refine hm.mono.monotoneOn (mul_pos (h.ηr_pos m y) hy0).le (mul_pos (h.ηr_pos m x) hx0).le ?_
  rw [ηr_vona h hg m hx0.le, ηr_vona h hg m hy0.le]
  have hK : 0 < (1 - ϕx / ϕm) ^ (-2 : ℝ) * g.η (ϕg / (1 - ϕx)) 0 * (γ0 / 2) :=
    mul_pos (mul_pos (Real.rpow_pos_of_pos (one_sub_div_pos h.ϕx_nonneg h.ϕx_lt) _)
      (Law.η_pos h.ϕb_nonneg h.ϕb_lt 0)) (by positivity)
  have hX : yMin ≤ 2 * x / γ0 := by
    rw [hyM, le_div_iff₀ hγ0, mul_comm 2 x]; exact (div_le_iff₀ two_pos).1 hx1
  have hXY : 2 * x / γ0 ≤ 2 * y / γ0 := div_le_div_of_nonneg_right (by linarith) hγ0.le
  have hX0 : 0 < 2 * x / γ0 := by positivity
  have hY0 : 0 < 2 * y / γ0 := by positivity
  refine mul_le_mul_of_nonneg_left ?_ hK.le
  rw [max_eq_left hX, max_eq_left (hX.trans hXY), Real.rpow_sub_one hX0.ne',
    Real.rpow_sub_one hY0.ne', div_mul_cancel₀ _ hX0.ne', div_mul_cancel₀ _ hY0.ne']
  exact Real.rpow_le_rpow_of_nonpos hX0 hXY hn

theorem τII_vona_antitoneOn_witness : ∃ (ϕm a γ0 ϕx ϕg : ℝ) (g : Law ℝ),
    Admissible (.vona ϕm a γ0) g ϕx ϕg ∧ g.RateIndependent ∧ ∃ m : Melt ℝ, m.Valid ∧
      1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10) ≤ 0 := by
  refine ⟨0.4, 0.5, 1, 0.36, 0, .none, ?_, trivial, _, newtonian_valid one_pos, ?_⟩
  · constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]
  · have h10 := log_ten_pos
    have h : Real.log (1 - 0.36 / 0.4) / Real.log 10 ≤ -1 := by
      rw [div_le_iff₀ h10, neg_one_mul, ← Real.log_inv]
      exact Real.log_le_log (by norm_num) (by norm_num)
    linarith

/-- `η_r Ca` of `Mader2013_Bubbles`, with `A = η_{r∞}` and `B = η_{r0} - η_{r∞}`. -/
noncomputable def crossStress (A B x : ℝ) : ℝ := (A + B / (1 + 36 / 25 * x ^ 2)) * x

theorem crossStress_sub (A B x y : ℝ) : crossStress A B y - crossStress A B x =
    (y - x) * ((A * ((1 + 36 / 25 * x ^ 2) * (1 + 36 / 25 * y ^ 2)) + B * (1 - 36 / 25 * (x * y))) /
      ((1 + 36 / 25 * x ^ 2) * (1 + 36 / 25 * y ^ 2))) := by
  have hx : 1 + 36 / 25 * x ^ 2 ≠ 0 := by positivity
  have hy : 1 + 36 / 25 * y ^ 2 ≠ 0 := by positivity
  unfold crossStress; field_simp; ring

theorem crossStress_strictMonoOn_iff {A B : ℝ} (hA : 0 < A) (hB : 0 ≤ B) :
    StrictMonoOn (crossStress A B) (Ici 0) ↔ B ≤ 8 * A := by
  constructor
  · intro hmono
    by_contra! hlt
    set F : ℝ → ℝ := fun y => A * ((1 + 36 / 25 * √(25 / 12) ^ 2) * (1 + 36 / 25 * y ^ 2)) +
      B * (1 - 36 / 25 * (√(25 / 12) * y)) with hF
    have hs : √(25 / 12 : ℝ) ^ 2 = 25 / 12 := Real.sq_sqrt (by norm_num)
    have hF0 : F (√(25 / 12)) < 0 := by
      have : √(25 / 12 : ℝ) * √(25 / 12) = 25 / 12 := by rw [← sq, hs]
      simp only [hF, hs, this]; linarith
    have hc : Continuous F := by fun_prop
    obtain ⟨y, hy, hxy⟩ := ((hc.tendsto _).eventually_lt_const hF0 |>.filter_mono
      nhdsWithin_le_nhds).and (self_mem_nhdsWithin (s := Ioi √(25 / 12))) |>.exists
    have hxy' : √(25 / 12) < y := hxy
    have h0 : 0 ≤ √(25 / 12 : ℝ) := Real.sqrt_nonneg _
    have hinc := hmono (mem_Ici.2 h0) (mem_Ici.2 (h0.trans hxy'.le)) hxy'
    have hneg : crossStress A B y - crossStress A B √(25 / 12) < 0 := by
      rw [crossStress_sub]
      exact mul_neg_of_pos_of_neg (by linarith) (div_neg_of_neg_of_pos hy (by positivity))
    linarith
  · intro h x hx y hy hxy
    have hx' : (0 : ℝ) ≤ x := hx
    have hy' : (0 : ℝ) < y := hx'.trans_lt hxy
    rw [← sub_pos, crossStress_sub]
    refine mul_pos (by linarith) (div_pos ?_ (by positivity))
    have hxy2 : 0 < (y - x) ^ 2 := by have := sub_pos.2 hxy; positivity
    -- 8 (1 - k x y) + (1 + k x²)(1 + k y²) = (k x y - 3)² + k (y - x)², with k = 36/25
    have hkey : 0 < 8 * (1 - 36 / 25 * (x * y)) +
        (1 + 36 / 25 * x ^ 2) * (1 + 36 / 25 * y ^ 2) := by
      nlinarith [sq_nonneg (36 / 25 * (x * y) - 3)]
    have hP : 0 < (1 + 36 / 25 * x ^ 2) * (1 + 36 / 25 * y ^ 2) := by positivity
    rcases le_or_gt 0 (1 - 36 / 25 * (x * y)) with h1 | h1
    · have := mul_nonneg hB h1; have := mul_pos hA hP; linarith
    · have h2 : 8 * A * (1 - 36 / 25 * (x * y)) ≤ B * (1 - 36 / 25 * (x * y)) :=
        mul_le_mul_of_nonpos_right h h1.le
      have := mul_pos hA hkey; nlinarith

/-- "`n = 1` for crystals that do not depend on the strain rate or none: then
`ϕ_b < 1 - 9^(-3/8) ≈ 0.561`": with `Mader2013_Bubbles`, crystals that do not depend on the
strain rate and a Newtonian melt, the stress increases strictly with strain rate exactly if
`(1 - ϕ_b)^(8/3) ≥ 1/9`, that is, up to `ϕ_b = ϕ_gas / (1 - ϕ_x) = 1 - 9^(-3/8) ≈ 0.561`. -/
theorem τII_mader_strictMonoOn_iff {r Γ ϕx ϕg η : ℝ} {c : Law ℝ}
    (h : Admissible c (.mader r Γ) ϕx ϕg) (hc : c.RateIndependent) (hη : 0 < η) :
    StrictMonoOn (fun ε => τII c (.mader r Γ) (newtonian η) ε ϕx ϕg) (Ici 0) ↔
      1 / 9 ≤ (1 - ϕg / (1 - ϕx)) ^ (8 / 3 : ℝ) := by
  set ϕ := ϕg / (1 - ϕx) with hϕ
  have h0 : 0 ≤ ϕ := h.ϕb_nonneg
  have h1 : ϕ < 1 := h.ϕb_lt
  have h1' : 0 < 1 - ϕ := by linarith
  have hr : 0 < r := h.bubbles.1.1
  have hΓ : 0 < Γ := h.bubbles.1.2
  have hηx := Law.η_pos h.ϕx_nonneg h.ϕx_lt (0 : ℝ)
  have hq : 0 < √(c.η ϕx 0 / (1 - ϕx)) :=
    Real.sqrt_pos.2 (div_pos hηx (by linarith [h.lt_one]))
  set k := r * (2 * η * √(c.η ϕx 0 / (1 - ϕx))) / Γ with hk
  have hk0 : 0 < k := by positivity
  set C := 2 * η * c.η ϕx 0 / k with hC
  have hC0 : 0 < C := by positivity
  have hform : ∀ ε, τII c (.mader r Γ) (newtonian η) ε ϕx ϕg =
      C * crossStress (ηinf ϕ) (1 / (1 - ϕ) - ηinf ϕ) (k * ε) := by
    intro ε
    have hCa : capillary r Γ (2 * η * (√(c.η ϕx 0 / (1 - ϕx)) * ε)) = k * ε := by
      rw [capillary, hk]; ring
    simp only [τII, ηr, bubbleη, newtonian, bubbleRate_eq, Law.η_const hc ϕx (2 * ε) 0,
      h.bubbleFraction_eq, hCa, ← hϕ]
    rw [mader_of_mem h0 h1.le, maderY_def, crossStress, hC]
    field_simp
  have hiff : StrictMonoOn (fun ε => τII c (.mader r Γ) (newtonian η) ε ϕx ϕg) (Ici 0) ↔
      StrictMonoOn (crossStress (ηinf ϕ) (1 / (1 - ϕ) - ηinf ϕ)) (Ici 0) := by
    simp only [hform]
    constructor
    · intro hm x hx y hy hxy
      have := hm (mem_Ici.2 (div_nonneg hx hk0.le)) (mem_Ici.2 (div_nonneg hy hk0.le))
        (div_lt_div_of_pos_right hxy hk0)
      simp only [mul_div_cancel₀ _ hk0.ne'] at this
      exact lt_of_mul_lt_mul_left this hC0.le
    · intro hm x hx y hy hxy
      exact mul_lt_mul_of_pos_left (hm (mem_Ici.2 (mul_nonneg hk0.le hx))
        (mem_Ici.2 (mul_nonneg hk0.le hy)) (mul_lt_mul_of_pos_left hxy hk0)) hC0
  have hpow : (1 - ϕ) ^ (8 / 3 : ℝ) = ηinf ϕ * (1 - ϕ) := by
    rw [ηinf, ← Real.rpow_add_one h1'.ne']; norm_num
  rw [hiff, crossStress_strictMonoOn_iff (ηinf_pos h1)
    (by linarith [ηinf_le_one h0 h1, one_le_η0 h0 h1]), hpow, sub_le_iff_le_add,
    div_le_iff₀ h1', div_le_iff₀ (by norm_num : (0 : ℝ) < 9)]
  constructor <;> intro h <;> linarith

theorem τII_mader_strictMonoOn_iff_witness : ∃ (r Γ ϕx ϕg η : ℝ) (c : Law ℝ),
    Admissible c (.mader r Γ) ϕx ϕg ∧ c.RateIndependent ∧ 0 < η := by
  refine ⟨1e-4, 0.3, 0.3, 0.2, 1, .roscoe 0.6 2.5, ?_, trivial, one_pos⟩
  constructor <;> norm_num [Law.Valid, Law.CrystalLaw, Law.BubbleLaw, Law.packing]

/-- The logarithmic slope of `Mader2013_Bubbles` is at least `-2 (ρ - 1) / (ρ + 1)`, with
`ρ = (1 - ϕ)^(-4/3)` the square root of `η_{r0} / η_{r∞}`. -/
theorem maderSlope_ge {ϕ : ℝ} (h0 : 0 ≤ ϕ) (h1 : ϕ < 1) (Ca : ℝ) :
    -2 * ((1 - ϕ) ^ (-(4 / 3) : ℝ) - 1) / ((1 - ϕ) ^ (-(4 / 3) : ℝ) + 1) ≤ maderSlope ϕ Ca := by
  have h1' : 0 < 1 - ϕ := by linarith
  set ρ := (1 - ϕ) ^ (-(4 / 3) : ℝ) with hρ
  have hρ1 : 1 ≤ ρ := Real.one_le_rpow_of_pos_of_le_one_of_nonpos h1' (by linarith) (by norm_num)
  have hA := ηinf_pos h1
  have hB : 1 / (1 - ϕ) = ρ ^ 2 * ηinf ϕ := by
    rw [hρ, ηinf, ← Real.rpow_natCast, ← Real.rpow_mul h1'.le, ← Real.rpow_add h1', one_div,
      ← Real.rpow_neg_one]
    norm_num
  have hs : maderSlope ϕ Ca = -2 * (1 / (1 - ϕ) - ηinf ϕ) * maderY Ca /
      ((1 + maderY Ca) * (1 + maderY Ca) * mader ϕ Ca) := by
    simp [maderSlope, ηinf, h0, h1.le]
  have hy := maderY_nonneg Ca
  rw [hs, mader_of_mem h0 h1.le, hB]
  generalize maderY Ca = y at hy ⊢
  generalize ηinf ϕ = A at hA ⊢
  have hy1 : 0 < 1 + y := by linarith
  have hd : (1 + y) * (1 + y) * (A + (ρ ^ 2 * A - A) / (1 + y)) = A * ((1 + y) * (y + ρ ^ 2)) := by
    field_simp; ring
  have hn : -2 * (ρ ^ 2 * A - A) * y = A * (-2 * (ρ ^ 2 - 1) * y) := by ring
  rw [hd, hn, mul_div_mul_left _ _ hA.ne', div_le_div_iff₀ (by linarith) (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.2 hρ1) (sq_nonneg (y - ρ))]

/-- "For a Newtonian melt with `Mader2013_Bubbles` this holds if `(1 - ϕ_b)^(-4/3) < 1 + 2n`,
`n = 1 + 2a log₁₀(1 - ϕ_x/ϕ_m)`, with `n > 0` the flow index of `Vona2011_Crystals`": under this
condition the stress of a suspension with both laws increases strictly with strain rate, so at most
one strain rate has a given stress. -/
theorem τII_vona_mader_strictMonoOn {ϕm a γ0 r Γ ϕx ϕg η : ℝ}
    (h : Admissible (.vona ϕm a γ0) (.mader r Γ) ϕx ϕg) (hη : 0 < η)
    (hn : 0 < 1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10))
    (hb : (1 - ϕg / (1 - ϕx)) ^ (-(4 / 3) : ℝ) <
      1 + 2 * (1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10))) :
    StrictMonoOn (fun ε => τII (.vona ϕm a γ0) (.mader r Γ) (newtonian η) ε ϕx ϕg) (Ici 0) := by
  have ha := h.crystals.1.2.2.1
  have hγ0 := h.crystals.1.2.2.2
  have hlt : ϕx < ϕm := h.ϕx_lt
  have hb0 := h.ϕb_nonneg
  have hb1 : ϕg / (1 - ϕx) < 1 := h.ϕb_lt
  have h1x : 0 < 1 - ϕx := by linarith [h.lt_one]
  have hm := newtonian_valid hη
  set ϕ := ϕg / (1 - ϕx) with hϕ
  set q := 1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10) with hq
  set ρ := (1 - ϕ) ^ (-(4 / 3) : ℝ) with hρ
  have hρ0 : 0 < ρ := Real.rpow_pos_of_pos (by linarith) _
  have hq1 : q ≤ 1 := by
    have hl : Real.log (1 - ϕx / ϕm) / Real.log 10 ≤ 0 :=
      div_nonpos_of_nonpos_of_nonneg (Real.log_nonpos (one_sub_div_pos h.ϕx_nonneg hlt).le
        (one_sub_div_le h.ϕx_nonneg hlt)) log_ten_pos.le
    have := mul_nonneg ha (neg_nonneg.2 hl)
    rw [hq]; linarith
  -- the stress increases with slope 1 + d ln η_r / d ln ε̇ away from the cutoff of `vona`
  have hpos : ∀ ε, 0 < ε → 2 * ε / γ0 ≠ yMin →
      0 < deriv (fun ε => τII (.vona ϕm a γ0) (.mader r Γ) (newtonian η) ε ϕx ϕg) ε := by
    intro ε hε hk
    rw [(hasDerivAt_τII h hm hε (by rintro _ _ _ ⟨⟩; exact hk)).deriv, dτII_dεII]
    refine mul_pos (mul_pos (h.ηr_pos _ _) ?_) (show 0 < 2 * η by positivity)
    have hv := vona_pos (a := a) (γ0 := γ0) h.ϕx_nonneg hlt (2 * ε)
    have hb' : 0 < √(vona ϕm a γ0 ϕx (2 * ε) / (1 - ϕx)) * ε :=
      mul_pos (Real.sqrt_pos.2 (div_pos hv h1x)) hε
    have hbs : ∀ e, 0 < e → bubbleSlope (.mader r Γ) (newtonian η) e ϕ =
        maderSlope ϕ (capillary r Γ (2 * η * e)) := by
      intro e he
      have : 2 * η * e ≠ 0 := by positivity
      simp only [bubbleSlope, newtonian, isZero_real, this, decide_false, Bool.false_eq_true,
        ite_false]
      rw [mul_assoc, mul_comm e, mul_div_assoc, div_self this, mul_one]
    simp only [ηrSlope, Law.slope, Law.η, bubbleRate_eq, h.bubbleFraction_eq, ← hϕ]
    rw [hbs _ hb']
    have hg := maderSlope_ge hb0 hb1
      (capillary r Γ (2 * η * (√(vona ϕm a γ0 ϕx (2 * ε) / (1 - ϕx)) * ε)))
    rw [← hρ, div_le_iff₀ (by linarith)] at hg
    generalize maderSlope ϕ _ = sg at hg ⊢
    have hs : vonaSlope ϕm a γ0 ϕx (2 * ε) = q - 1 ∨ vonaSlope ϕm a γ0 ϕx (2 * ε) = 0 := by
      rw [vonaSlope_of_mem h.ϕx_nonneg hlt.le]
      split_ifs
      · left; rw [hq]; ring
      · right; rfl
    refine (mul_pos_iff_of_pos_right (show 0 < ρ + 1 by linarith)).1 ?_
    rcases hs with hs | hs <;> rw [hs]
    · nlinarith [mul_le_mul_of_nonneg_right hg (show 0 ≤ (1 + q) / 2 by linarith)]
    · nlinarith
  have hcont : Continuous
      fun ε => τII (.vona ϕm a γ0) (.mader r Γ) (newtonian η) ε ϕx ϕg := by
    have hv : Continuous (vona ϕm a γ0 ϕx) := (vona_held a hγ0 h.ϕx_nonneg hlt).2.2
    have hmd : Continuous (mader ϕ) := by
      rw [funext (mader_of_mem hb0 hb1.le)]
      simp only [maderY_def]
      refine continuous_const.add (continuous_const.div (by fun_prop) fun x => ?_)
      positivity
    simp only [τII, ηr, bubbleη, Law.η, newtonian, capillary, bubbleRate_eq,
      h.bubbleFraction_eq, ← hϕ]
    fun_prop
  -- on both sides of the cutoff 2 ε̇ = yMin γ̇₀
  set εc := yMin * γ0 / 2 with hεc
  have hc0 : 0 < εc := by have := yMin_pos; positivity
  have hcut : ∀ ε, 2 * ε / γ0 = yMin → ε = εc := by
    intro ε he
    rw [div_eq_iff hγ0.ne'] at he; rw [hεc]; linarith
  have hlow := strictMonoOn_of_deriv_pos (convex_Icc 0 εc) hcont.continuousOn fun ε hε => by
    rw [interior_Icc] at hε
    exact hpos ε hε.1 fun he => hε.2.ne (hcut ε he)
  have hhigh := strictMonoOn_of_deriv_pos (convex_Ici εc) hcont.continuousOn fun ε hε => by
    rw [interior_Ici] at hε
    exact hpos ε (hc0.trans hε) fun he => (ne_of_gt hε) (hcut ε he)
  have := hlow.union hhigh (isGreatest_Icc hc0.le) isLeast_Ici
  rwa [Icc_union_Ici_eq_Ici hc0.le] at this

theorem τII_vona_mader_strictMonoOn_witness : ∃ ϕm a γ0 r Γ ϕx ϕg η : ℝ,
    Admissible (.vona ϕm a γ0) (.mader r Γ) ϕx ϕg ∧ 0 < η ∧
      0 < 1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10) ∧
      (1 - ϕg / (1 - ϕx)) ^ (-(4 / 3) : ℝ) <
        1 + 2 * (1 + 2 * a * (Real.log (1 - ϕx / ϕm) / Real.log 10)) := by
  have h : -1 ≤ Real.log (1 - 0.2 / 0.4) / Real.log 10 := by
    rw [le_div_iff₀ log_ten_pos, neg_one_mul, ← Real.log_inv]
    exact Real.log_le_log (by norm_num) (by norm_num)
  have hp : (1 - 0.1 / (1 - 0.2) : ℝ) ^ (-(4 / 3) : ℝ) ≤ (1 - 0.1 / (1 - 0.2) : ℝ) ^ (-2 : ℝ) :=
    Real.rpow_le_rpow_of_exponent_ge (by norm_num) (by norm_num) (by norm_num)
  have h2 : (1 - 0.1 / (1 - 0.2) : ℝ) ^ (-2 : ℝ) < 2 := by
    rw [show (-2 : ℝ) = ((-2 : ℤ) : ℝ) by norm_num, Real.rpow_intCast]; norm_num
  exact ⟨0.4, 0.06, 1, 1e-4, 0.3, 0.2, 0.1, 1, admissible_example_rate, one_pos, by linarith,
    by linarith⟩

def entries : List Registry.Entry := [
  { thm := ``roscoe_one_le, id := "suspension-roscoe-stiffens" },
  { thm := ``roscoe_strictMonoOn, id := "suspension-roscoe-increases-with-fraction" },
  { thm := ``roscoe_tendsto, id := "suspension-roscoe-diverges-at-packing" },
  { thm := ``roscoe_einstein, id := "suspension-roscoe-einstein-coefficient" },
  { thm := ``muellerPacking_mem, id := "suspension-mueller-packing-accepted" },
  { thm := ``mueller_strictMonoOn_aspect, id := "suspension-mueller-increases-with-aspect-ratio" },
  { thm := ``ishiiZuber_eq_roscoe, id := "suspension-ishiizuber-is-roscoe-with-packing-one" },
  { thm := ``mader_limits, id := "suspension-mader-capillary-limits" },
  { thm := ``mader_strictAntiOn, id := "suspension-mader-decreases-with-capillary-number" },
  { thm := ``mader_dilute, id := "suspension-mader-dilute-limit" },
  { thm := ``mader_slope, id := "suspension-mader-slope" },
  { thm := ``vona_power_law, id := "suspension-vona-power-law" },
  { thm := ``vona_reference, id := "suspension-vona-reference-rate" },
  { thm := ``vona_held, id := "suspension-vona-held-at-low-rate" },
  { thm := ``vona_antitoneOn, id := "suspension-vona-shear-thinning" },
  { thm := ``vona_one_le_iff, id := "suspension-vona-stiffens-below-limit-rate" },
  { thm := ``vona_strictMonoOn_fraction, id := "suspension-vona-increases-with-fraction" },
  { thm := ``vona_slope, id := "suspension-vona-slope" },
  { thm := ``τII_power_melt, id := "suspension-stress-factor" },
  { thm := ``τII_zero_fractions, id := "suspension-stress-of-melt-without-phases" },
  { thm := ``fluidity_eq_inv_ηr, id := "suspension-fluidity-inverts-viscosity" },
  { thm := ``εII_packing, id := "suspension-no-flow-at-packing" },
  { thm := ``εII_inverse, id := "suspension-rate-inverts-stress" },
  { thm := ``hasDerivAt_εII, id := "suspension-rate-derivative" },
  { thm := ``lnResidual_root, id := "suspension-residual-root-inverts-stress" },
  { thm := ``τII_odd, id := "suspension-stress-odd" },
  { thm := ``hasDerivAt_τII, id := "suspension-stress-derivative" },
  { thm := ``hasDerivAt_εII_rate, id := "suspension-rate-dependent-rate-derivative" },
  { thm := ``τII_vona_strictMonoOn, id := "suspension-vona-stress-increases-with-rate" },
  { thm := ``τII_vona_antitoneOn, id := "suspension-vona-stress-not-increasing-near-packing" },
  { thm := ``τII_mader_strictMonoOn_iff, id := "suspension-mader-stress-increases-iff" },
  { thm := ``τII_vona_mader_strictMonoOn, id := "suspension-vona-mader-stress-increases" }]

end GeoParamsSpec.Suspension

end
