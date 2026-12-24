module

public import GeoParamsSpec.CreepLaw.Suspension

/-!
# Suspensions: accepted parameters and `NaN` ranges

Which parameters the constructors in `src/CreepLaw/Suspension.jl` accept, and for which volume
fractions `compute_relative_viscosity`, `compute_εII` and `dεII_dτII` return `NaN`. The formulas are
those of `CreepLaw/Suspension.lean`.

Modules under `Domain/` state such facts in one vocabulary:

* *Accepted, rejected.* `<Constructor>Accepts … : Prop` transcribes the guards of a constructor,
  those of the constructors it calls included. Julia throws an `ArgumentError` exactly if it is
  false. The `isfinite` guards hold for every real number, so only the Julia tests cover them.
* *`NaN`.* An evaluator `f? … : Option α` returns `none` where Julia returns `NaN` and `some v`
  where it returns `v`. Its guards are those of Julia, and a `none` in any factor makes the result
  `none`.
  A division by zero that Julia turns into `NaN` needs its own guard, because `x / 0 = 0` in `ℝ`.
  `Inf` has no counterpart in `ℝ`: a theorem about a `some` value excludes the points where Julia
  returns it.
* *Entries.* Accepted parameters satisfy the hypotheses of the theorems of the law module; the
  `none` range is the documented one, stated in the arguments of the public call; `some` values have
  the documented property. A guard that only repeats the documented range is not an entry.
* *Pins.* A block that the pin file of the law module quotes is not repeated; the text before the
  first block of this module's pin file lists which definitions rely on it.
* *Tests.* Each guard has a Julia test just inside, at, and just outside its boundary.
-/

@[expose] public section

namespace GeoParamsSpec.Domain.Suspension

open Scalar GeoParamsSpec.Suspension

section Generic

variable {α : Type} [Scalar α]

/-- Upper end of the range of volume fractions that the methods of a relative viscosity check. -/
def rangeEnd : Law α → α
  | .roscoe ϕm _ | .vona ϕm _ _ => ϕm
  | _ => 1

/-- The range check `0 <= ϕ <= ϕ_max`, with `ϕ_max = 1` for bubbles and `nothing`. -/
def inRange (f : Law α) (ϕ : α) : Bool := le 0 ϕ && le ϕ (rangeEnd f)

/-- `compute_relative_viscosity(f, ϕ, x)`, or `compute_relative_viscosity(f, ϕ)` for a law that does
not depend on the rate `x`. -/
def lawη? (f : Law α) (ϕ x : α) : Option α := if inRange f ϕ then some (f.η ϕ x) else none

/-- `relative_fluidity(f, ϕ)` -/
def lawFluidity? (f : Law α) (ϕ : α) : Option α := if inRange f ϕ then some (f.fluidity ϕ) else none

/-- First result of `bubble_viscosity_and_slope(f, law, ε, ϕ, slope)` -/
def bubbleη? (g : Law α) (m : Melt α) (ε ϕ : α) : Option α :=
  if inRange g ϕ then some (bubbleη g m ε ϕ) else none

/-- First result of `relative_viscosity_and_slope(::Suspension, ε, ϕ_x, ϕ_gas, slope)`, which is
`compute_relative_viscosity(::Suspension; ϕ_x, ϕ_gas)` for laws that do not depend on the strain
rate. At `ϕ_x = 1` Julia divides `ϕ_gas` by zero, and no range check accepts the `Inf` or `NaN`. -/
def ηr? (c g : Law α) (m : Melt α) (ε ϕx ϕg : α) : Option α :=
  if isZero (1 - ϕx) then none
  else
    (lawη? c ϕx (2 * ε)).bind fun ηx =>
      (bubbleη? g m (sqrt (ηx / (1 - ϕx)) * ε) (ϕg / (1 - ϕx))).map fun ηg => ηx * ηg

/-- `relative_fluidity(::Suspension, Tc, ϕ_x, ϕ_gas)`, with the guard of `ηr?` at `ϕ_x = 1`. -/
def fluidity? (c g : Law α) (ϕx ϕg : α) : Option α :=
  if isZero (1 - ϕx) then none
  else (lawFluidity? c ϕx).bind fun φx => (lawFluidity? g (ϕg / (1 - ϕx))).map fun φg => φx * φg

/-- `compute_εII(::Suspension, τ; ϕ_x, ϕ_gas)`. For laws that depend on the strain rate this holds
where the fluidity is `NaN` or zero, or the stress is zero; elsewhere Julia iterates. -/
def εII? (c g : Law α) (m : Melt α) (τ ϕx ϕg : α) : Option α :=
  (fluidity? c g ϕx ϕg).map fun φ => m.εII τ * φ

/-- `dεII_dτII(::Suspension, τ; ϕ_x, ϕ_gas)`, with the restriction of `εII?`. -/
def dεII? (c g : Law α) (m : Melt α) (τ ϕx ϕg : α) : Option α :=
  (fluidity? c g ϕx ϕg).map fun φ => m.dεII τ * φ

end Generic

/-! ### Constructors -/

/-- `Roscoe1952_Crystals(ϕ_max, n)` -/
def RoscoeAccepts (ϕm n : ℝ) : Prop := (0 < ϕm ∧ ϕm ≤ 1) ∧ 0 < n

/-- `Mueller2010_Crystals(; aspect_ratio)`, which calls `Roscoe1952_Crystals(ϕ_m, 2)`. -/
def MuellerAccepts (rp : ℝ) : Prop := 1 ≤ rp ∧ RoscoeAccepts (muellerPacking rp) 2

/-- `Mader2013_Bubbles(r, Γ)` -/
def MaderAccepts (r Γ : ℝ) : Prop := 0 < r ∧ 0 < Γ

/-- `Vona2011_Crystals(ϕ_max, a, γ̇0)` -/
def VonaAccepts (ϕm a γ0 : ℝ) : Prop := (0 < ϕm ∧ ϕm ≤ 1) ∧ 0 ≤ a ∧ 0 < γ0

/-- `Vona2011_Crystals(; aspect_ratio, a)`, which calls `Mueller2010_Crystals(; aspect_ratio)` and
`Vona2011_Crystals(ϕ_m, a, 1 / s)`. -/
def VonaKeywordAccepts (rp a : ℝ) : Prop :=
  MuellerAccepts rp ∧ VonaAccepts (muellerPacking rp) a 1

/-- The relative viscosities that a constructor returns, and `nothing`. -/
inductive Constructed : Law ℝ → Prop where
  | none : Constructed .none
  | roscoe {ϕm n : ℝ} : RoscoeAccepts ϕm n → Constructed (.roscoe ϕm n)
  | mueller {rp : ℝ} : MuellerAccepts rp → Constructed (.roscoe (muellerPacking rp) 2)
  | ishiiZuber : Constructed .ishiiZuber
  | mader {r Γ : ℝ} : MaderAccepts r Γ → Constructed (.mader r Γ)
  | vona {ϕm a γ0 : ℝ} : VonaAccepts ϕm a γ0 → Constructed (.vona ϕm a γ0)
  | vonaKeyword {rp a : ℝ} : VonaKeywordAccepts rp a → Constructed (.vona (muellerPacking rp) a 1)

/-- `f isa AbstractCapillaryViscosity` -/
def IsCapillary : Law ℝ → Prop
  | .mader _ _ => True
  | _ => False

/-- `f isa AbstractRateDependentViscosity` -/
def IsRateDependent : Law ℝ → Prop
  | .mader _ _ | .vona _ _ _ => True
  | _ => False

/-- `Suspension(law, crystals, bubbles)` for two constructed relative viscosities or `nothing`; that
they are one of these is the first guard of the constructor. -/
def SuspensionAccepts (c g : Law ℝ) : Prop :=
  (Constructed c ∧ Constructed g) ∧ ¬IsCapillary c ∧ ¬(IsRateDependent g ∧ ¬IsCapillary g)

/-- "`aspect_ratio` must be at least 1" and "`a` must be non-negative" are the only conditions of
the keyword constructors `Mueller2010_Crystals` and `Vona2011_Crystals`: the packing fraction
computed from the aspect ratio always passes the check `0 < ϕ_max ≤ 1` of the constructor they
call. -/
theorem keyword_accepts_iff (rp a : ℝ) :
    (MuellerAccepts rp ↔ 1 ≤ rp) ∧ (VonaKeywordAccepts rp a ↔ 1 ≤ rp ∧ 0 ≤ a) := by
  have h : MuellerAccepts rp ↔ 1 ≤ rp := by
    refine ⟨And.left, fun h => ⟨h, ⟨(muellerPacking_mem h).1, ?_⟩, two_pos⟩⟩
    have := (muellerPacking_mem h).2
    norm_num at this; linarith
  refine ⟨h, ?_⟩
  rw [VonaKeywordAccepts, h]
  exact ⟨fun ⟨h1, h2⟩ => ⟨h1, h2.2.1⟩, fun ⟨h1, h2⟩ => ⟨h1, (h.2 h1).2.1, h2, one_pos⟩⟩

theorem Constructed.valid {f : Law ℝ} (h : Constructed f) : f.Valid := by
  cases h with
  | none | ishiiZuber => trivial
  | roscoe h => exact ⟨h.1.1, h.1.2, h.2⟩
  | mueller h => exact ⟨h.2.1.1, h.2.1.2, h.2.2⟩
  | mader h => exact h
  | vona h => exact ⟨h.1.1, h.1.2, h.2⟩
  | vonaKeyword h => exact ⟨h.2.1.1, h.2.1.2, h.2.2⟩

theorem SuspensionAccepts.crystals {c g : Law ℝ} (h : SuspensionAccepts c g) :
    c.Valid ∧ c.CrystalLaw := by
  refine ⟨h.1.1.valid, ?_⟩
  cases c <;> first | trivial | exact h.2.1 trivial

theorem SuspensionAccepts.bubbles {c g : Law ℝ} (h : SuspensionAccepts c g) :
    g.Valid ∧ g.BubbleLaw := by
  refine ⟨h.1.2.valid, ?_⟩
  cases g <;> first | trivial | exact h.2.2 ⟨trivial, id⟩

/-! ### Volume fractions -/

/-- The volume fractions of a suspension inside the range of its laws: "`η_r` is `NaN` outside
`0 ≤ ϕ_x ≤ ϕ_max`", and the same for the gas fraction `ϕ_b = ϕ_gas / (1 - ϕ_x)` of the bubbly melt,
written as a bound on `ϕ_gas`. It exists only for `ϕ_x < 1`. -/
structure InRange (c g : Law ℝ) (ϕx ϕg : ℝ) : Prop where
  ϕx_nonneg : 0 ≤ ϕx
  ϕx_le : ϕx ≤ c.packing
  ϕx_lt_one : ϕx < 1
  ϕg_nonneg : 0 ≤ ϕg
  ϕg_le : ϕg ≤ g.packing * (1 - ϕx)

theorem inRange_iff (f : Law ℝ) (ϕ : ℝ) : inRange f ϕ = true ↔ 0 ≤ ϕ ∧ ϕ ≤ f.packing := by
  cases f <;> simp [inRange, rangeEnd, Law.packing]

theorem inRange_both_iff {c g : Law ℝ} (hc : c.Valid) (ϕx ϕg : ℝ) :
    InRange c g ϕx ϕg ↔
      1 - ϕx ≠ 0 ∧ inRange c ϕx = true ∧ inRange g (ϕg / (1 - ϕx)) = true := by
  have hp := Law.packing_le_one hc
  rw [inRange_iff, inRange_iff]
  constructor
  · rintro ⟨h1, h2, h3, h4, h5⟩
    have h : 0 < 1 - ϕx := by linarith
    exact ⟨h.ne', ⟨h1, h2⟩, div_nonneg h4 h.le, (div_le_iff₀ h).2 h5⟩
  · rintro ⟨h0, ⟨h1, h2⟩, h4, h5⟩
    have h : 0 < 1 - ϕx := lt_of_le_of_ne (by linarith) (Ne.symm h0)
    exact ⟨h1, h2, by linarith, by simpa [h.ne'] using mul_nonneg h4 h.le, (div_le_iff₀ h).1 h5⟩

theorem fluidity?_eq {c g : Law ℝ} (hc : c.Valid) (ϕx ϕg : ℝ) [Decidable (InRange c g ϕx ϕg)] :
    fluidity? c g ϕx ϕg = if InRange c g ϕx ϕg then some (fluidity c g ϕx ϕg) else none := by
  simp only [inRange_both_iff hc, fluidity?, lawFluidity?, fluidity, isZero_real]
  by_cases h0 : 1 - ϕx = 0 <;> by_cases h1 : inRange c ϕx = true <;>
    by_cases h2 : inRange g (ϕg / (1 - ϕx)) = true <;> simp [h0, h1, h2]

theorem ηr?_eq {c g : Law ℝ} (hc : c.Valid) (m : Melt ℝ) (ε ϕx ϕg : ℝ)
    [Decidable (InRange c g ϕx ϕg)] :
    ηr? c g m ε ϕx ϕg = if InRange c g ϕx ϕg then some (ηr c g m ε ϕx ϕg) else none := by
  simp only [inRange_both_iff hc, ηr?, lawη?, bubbleη?, ηr, isZero_real]
  by_cases h0 : 1 - ϕx = 0 <;> by_cases h1 : inRange c ϕx = true <;>
    by_cases h2 : inRange g (ϕg / (1 - ϕx)) = true <;> simp [h0, h1, h2]

/-- Accepted parameters and volume fractions in the range, below maximum packing, are the hypothesis
`Admissible` of the theorems about `Suspension`: those theorems need no condition on the parameters
that the constructors do not check. -/
theorem accepted_admissible {c g : Law ℝ} (h : SuspensionAccepts c g) {ϕx ϕg : ℝ}
    (hr : InRange c g ϕx ϕg) (hx : ϕx ≠ c.packing) (hb : ϕg / (1 - ϕx) ≠ g.packing) :
    Admissible c g ϕx ϕg := by
  have h1 : 0 < 1 - ϕx := by linarith [hr.ϕx_lt_one]
  exact ⟨h.crystals, h.bubbles, hr.ϕx_nonneg, lt_of_le_of_ne hr.ϕx_le hx, hr.ϕg_nonneg,
    lt_of_le_of_ne ((div_le_iff₀ h1).2 hr.ϕg_le) hb⟩

theorem accepts_example : SuspensionAccepts (.vona 0.4 0.06 1) (.mader 1e-4 0.3) :=
  ⟨⟨.vona (by norm_num [VonaAccepts]), .mader (by norm_num [MaderAccepts])⟩, id,
    fun h => h.2 trivial⟩

theorem accepts_example_const : SuspensionAccepts (.roscoe 0.6 2.5) .ishiiZuber :=
  ⟨⟨.roscoe (by norm_num [RoscoeAccepts]), .ishiiZuber⟩, id, fun h => h.1⟩

theorem accepted_admissible_witness : ∃ c g : Law ℝ, SuspensionAccepts c g ∧ ∃ ϕx ϕg : ℝ,
    InRange c g ϕx ϕg ∧ ϕx ≠ c.packing ∧ ϕg / (1 - ϕx) ≠ g.packing :=
  ⟨_, _, accepts_example, 0.2, 0.1, by constructor <;> norm_num [Law.packing],
    by norm_num [Law.packing], by norm_num [Law.packing]⟩

/-- "[`compute_εII`] returns `NaN` for volume fractions outside their range", as does
`dεII_dτII`, for every suspension that the constructor accepts. Inside the range, maximum packing
included, it does not, for laws that do not depend on the strain rate. In terms of the fractions
passed by the caller the range is `0 ≤ ϕ_x ≤ ϕ_max`, `ϕ_x < 1` and
`0 ≤ ϕ_gas ≤ ϕ_max,g (1 - ϕ_x)`, with `ϕ_max,g = 1` for all bubble laws but
`Roscoe1952_Crystals`. -/
theorem εII_nan_range {c g : Law ℝ} (h : SuspensionAccepts c g) (m : Melt ℝ) (τ ϕx ϕg : ℝ) :
    (¬InRange c g ϕx ϕg → εII? c g m τ ϕx ϕg = none ∧ dεII? c g m τ ϕx ϕg = none) ∧
      (c.RateIndependent → g.RateIndependent → InRange c g ϕx ϕg →
        εII? c g m τ ϕx ϕg = some (εII c g m τ ϕx ϕg) ∧
          dεII? c g m τ ϕx ϕg = some (dεII_dτII c g m τ ϕx ϕg)) := by
  classical
  simp only [εII?, dεII?, fluidity?_eq h.crystals.1]
  exact ⟨fun hr => by simp [hr], fun _ _ hr => by simp [hr, εII, dεII_dτII]⟩

theorem εII_nan_range_witness : ∃ c g : Law ℝ, SuspensionAccepts c g := ⟨_, _, accepts_example⟩

/-- "`η_r` [...] is `NaN` outside `0 ≤ ϕ_x ≤ ϕ_max`", and for the bubbles outside the same range of
`ϕ_b = ϕ_gas / (1 - ϕ_x)`: the relative viscosity of a suspension is `NaN` if either fraction is
outside, for every suspension that the constructor accepts and at every strain rate. Inside the
range and below maximum packing it is a positive number. -/
theorem ηr_nan_range {c g : Law ℝ} (h : SuspensionAccepts c g) (m : Melt ℝ) (ε ϕx ϕg : ℝ) :
    (¬InRange c g ϕx ϕg → ηr? c g m ε ϕx ϕg = none) ∧
      (InRange c g ϕx ϕg → ϕx ≠ c.packing → ϕg / (1 - ϕx) ≠ g.packing →
        ∃ v, 0 < v ∧ ηr? c g m ε ϕx ϕg = some v) := by
  classical
  rw [ηr?_eq h.crystals.1]
  exact ⟨fun hr => by simp [hr],
    fun hr hx hb => ⟨_, (accepted_admissible h hr hx hb).ηr_pos m ε, by simp [hr]⟩⟩

theorem ηr_nan_range_witness : ∃ c g : Law ℝ, SuspensionAccepts c g := ⟨_, _, accepts_example⟩

theorem fluidity_mem {f : Law ℝ} (hf : f.Valid) (hc : f.RateIndependent) {ϕ : ℝ} (h0 : 0 ≤ ϕ)
    (h1 : ϕ ≤ f.packing) : 0 ≤ f.fluidity ϕ ∧ f.fluidity ϕ ≤ 1 := by
  cases f with
  | none => simp only [Law.packing] at h1; simp [Law.fluidity, noEffect_of_mem h0 h1]
  | ishiiZuber => simp only [Law.packing] at h1; simp [Law.fluidity, h0, h1]
  | roscoe ϕm n =>
    simp only [Law.packing] at h1
    have hd : ϕ / ϕm ≤ 1 := (div_le_one hf.1).2 h1
    have hd0 : 0 ≤ ϕ / ϕm := div_nonneg h0 hf.1.le
    simp only [Law.fluidity, le_real, h0, h1, decide_true, Bool.and_self, ite_true, rpow_real]
    exact ⟨Real.rpow_nonneg (by linarith) _,
      Real.rpow_le_one (by linarith) (by linarith) hf.2.2.le⟩
  | mader | vona => exact hc.elim

/-- "Creep law `law` of the melt, stiffened by suspended crystals and bubbles": where `compute_εII`
is not `NaN`, maximum packing included, the strain rate at a given stress lies between zero and that
of the melt, for laws that do not depend on the strain rate. -/
theorem εII_some_le {c g : Law ℝ} (h : SuspensionAccepts c g) (hc : c.RateIndependent)
    (hg : g.RateIndependent) {m : Melt ℝ} {τ ϕx ϕg e : ℝ} (hm : 0 ≤ m.εII τ)
    (he : εII? c g m τ ϕx ϕg = some e) : 0 ≤ e ∧ e ≤ m.εII τ := by
  classical
  by_cases hr : InRange c g ϕx ϕg
  · obtain ⟨-, hx, hb⟩ := (inRange_both_iff h.crystals.1 ϕx ϕg).1 hr
    rw [inRange_iff] at hx hb
    have h1 := fluidity_mem h.crystals.1 hc hx.1 hx.2
    have h2 := fluidity_mem h.bubbles.1 hg hb.1 hb.2
    rw [((εII_nan_range h m τ ϕx ϕg).2 hc hg hr).1, Option.some.injEq] at he
    rw [← he, εII, fluidity]
    exact ⟨mul_nonneg hm (mul_nonneg h1.1 h2.1),
      mul_le_of_le_one_right hm ((mul_le_of_le_one_right h1.1 h2.2).trans h1.2)⟩
  · rw [((εII_nan_range h m τ ϕx ϕg).1 hr).1] at he
    simp at he

theorem εII_some_le_witness : ∃ c g : Law ℝ, SuspensionAccepts c g ∧ c.RateIndependent ∧
    g.RateIndependent ∧ ∃ (m : Melt ℝ) (τ ϕx ϕg e : ℝ), 0 ≤ m.εII τ ∧
      εII? c g m τ ϕx ϕg = some e :=
  ⟨_, _, accepts_example_const, trivial, trivial, newtonian 1, 1, 0.3, 0.2, _,
    by norm_num [newtonian],
    ((εII_nan_range accepts_example_const _ _ _ _).2 trivial trivial
      (by constructor <;> norm_num [Law.packing])).1⟩

def entries : List Registry.Entry := [
  { thm := ``keyword_accepts_iff, id := "domain-suspension-aspect-ratio-accepted" },
  { thm := ``accepted_admissible, id := "domain-suspension-accepted-parameters-suffice" },
  { thm := ``εII_nan_range, id := "domain-suspension-rate-nan-range" },
  { thm := ``ηr_nan_range, id := "domain-suspension-viscosity-nan-range" },
  { thm := ``εII_some_le, id := "domain-suspension-rate-at-most-melt" }]

end GeoParamsSpec.Domain.Suspension

end
