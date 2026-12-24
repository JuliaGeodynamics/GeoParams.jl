module

public import GeoParamsSpec.CreepLaw.Suspension

/-!
# Suspensions: accepted parameters and `NaN` ranges

Which parameters the constructors in `src/CreepLaw/Suspension.jl` accept, and for which volume
fractions `compute_relative_viscosity`, `compute_εII` and `dεII_dτII` return `NaN`. The formulas are
those of `CreepLaw/Suspension.lean`.

Modules under `Domain/` state such facts in one vocabulary:

* *Accepted, rejected.* `<Constructor>Accepts … : Prop` transcribes the guards of a constructor,
  those of the constructors it calls included. For finite arguments, Julia throws an
  `ArgumentError` exactly if it is false. The `isfinite` guards hold for every real number, so only
  the Julia tests cover them.
* *`NaN`.* An evaluator `f? … : Option α` returns `none` where Julia, for finite arguments, returns
  `NaN`, and `some v` where it returns `v`. Its guards are those of Julia, and a `none` in any
  factor makes the result `none`. A division by zero that Julia turns into `NaN` needs its own
  guard, because `x / 0 = 0` in `ℝ`. `Inf` has no counterpart in `ℝ`: a theorem about a `some` value
  excludes the points where Julia returns it, and the docstring of the evaluator names the points
  where `0 * Inf` or `Inf / Inf` occurs, which it does not model.
* *Entries.* Accepted parameters satisfy the hypothesis of the theorems of the law module that
  concerns the parameters; the `none` range is the documented one, stated in the arguments of the
  public call, and decided at every endpoint; `some` values have the documented property. A guard
  that only repeats the documented range is not an entry.
* *Pins.* A block that the pin file of the law module quotes is not repeated; the text before the
  first block of this module's pin file lists which definitions rely on it.
* *Tests.* Each guard has a Julia test just inside, at, and just outside its boundary, which matches
  the message of the error. Golden vectors compare the evaluators with Julia at the boundaries, with
  `none` written as `NaN`.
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

/-- `bubble_fraction(ϕ_x, ϕ_gas)`. At `ϕ_x = 1` it is 0 without gas and 1 up to the allowance;
otherwise Julia divides by zero there, and no range check accepts the infinite quotient. -/
def bubbleFraction? (ϕx ϕg : α) : Option α :=
  if isZero (1 - ϕx) && !(le 0 ϕg && le ϕg allowance) then none else some (bubbleFraction ϕx ϕg)

/-- First result of `relative_viscosity_and_slope(::Suspension, ε, ϕ_x, ϕ_gas, slope)`, which is
`compute_relative_viscosity(::Suspension; ϕ_x, ϕ_gas)` for laws that do not depend on the strain
rate. Not modeled are crystals at maximum packing together with `Mader2013_Bubbles`, whose capillary
number is then infinite or, at zero strain rate, `NaN`; and `Vona2011_Crystals` and bubbles both at
maximum packing, which gives `0 * Inf` at high strain rates. -/
def ηr? (c g : Law α) (m : Melt α) (ε ϕx ϕg : α) : Option α :=
  (lawη? c ϕx (2 * ε)).bind fun ηx => (bubbleFraction? ϕx ϕg).bind fun ϕb =>
    (bubbleη? g m (bubbleRate ηx ε ϕx) ϕb).map fun ηg => ηx * ηg

/-- `relative_fluidity(::Suspension, Tc, ϕ_x, ϕ_gas)` -/
def fluidity? (c g : Law α) (ϕx ϕg : α) : Option α :=
  (lawFluidity? c ϕx).bind fun φx => (bubbleFraction? ϕx ϕg).bind fun ϕb =>
    (lawFluidity? g ϕb).map fun φg => φx * φg

/-- `compute_εII(::Suspension, τ; ϕ_x, ϕ_gas)`. For laws that depend on the strain rate this holds
where the fluidity is `NaN` or zero, or the stress is zero; elsewhere Julia iterates. -/
def εII? (c g : Law α) (m : Melt α) (τ ϕx ϕg : α) : Option α :=
  (fluidity? c g ϕx ϕg).map fun φ => m.εII τ * φ

/-- `dεII_dτII(::Suspension, τ; ϕ_x, ϕ_gas)`, with the restriction of `εII?`. Not modeled is
maximum packing at `τ = 0`, where a melt law with an infinite derivative gives `Inf * 0`. -/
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

/-- "`aspect_ratio` must be at least 1 and finite" and "`a` must be non-negative and finite" are
the only conditions of the keyword constructors `Mueller2010_Crystals` and `Vona2011_Crystals`: the
packing fraction computed from a finite aspect ratio always passes the check `0 < ϕ_max ≤ 1` of the
constructor they call. -/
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
written as a bound on `ϕ_gas`. "A sum up to `1 + 4ϵ` counts as `ϕ_b = 1`", which is in the range of
bubbles with maximum packing 1. -/
structure InRange (c g : Law ℝ) (ϕx ϕg : ℝ) : Prop where
  ϕx_nonneg : 0 ≤ ϕx
  ϕx_le : ϕx ≤ c.packing
  ϕg_nonneg : 0 ≤ ϕg
  ϕg_le : ϕg ≤ g.packing * (1 - ϕx) ∨ g.packing = 1 ∧ ϕx + ϕg ≤ 1 + allowance

theorem inRange_iff (f : Law ℝ) (ϕ : ℝ) : inRange f ϕ = true ↔ 0 ≤ ϕ ∧ ϕ ≤ f.packing := by
  cases f <;> simp [inRange, rangeEnd, Law.packing]

theorem packing_pos {f : Law ℝ} (hf : f.Valid) : 0 < f.packing := by
  cases f <;> simp only [Law.packing, Law.Valid] at * <;> first | exact one_pos | exact hf.1

theorem allowance_pos : (0 : ℝ) < allowance := by unfold allowance; positivity

theorem bubbleFraction?_eq (ϕx ϕg : ℝ) : bubbleFraction? ϕx ϕg =
    if 1 - ϕx = 0 ∧ ¬(0 ≤ ϕg ∧ ϕg ≤ allowance) then none else some (bubbleFraction ϕx ϕg) := by
  simp [bubbleFraction?, imp_iff_not_or]

theorem inRange_both_iff {c g : Law ℝ} (hc : c.Valid) (hg : g.Valid) (ϕx ϕg : ℝ) :
    InRange c g ϕx ϕg ↔ inRange c ϕx = true ∧ ¬(1 - ϕx = 0 ∧ ¬(0 ≤ ϕg ∧ ϕg ≤ allowance)) ∧
      inRange g (bubbleFraction ϕx ϕg) = true := by
  have hp := Law.packing_le_one hc
  have hq := Law.packing_le_one hg
  have hq0 := packing_pos hg
  have hA := allowance_pos
  rw [inRange_iff, inRange_iff]
  have key : 0 ≤ ϕx → ϕx ≤ c.packing →
      ((0 ≤ ϕg ∧ (ϕg ≤ g.packing * (1 - ϕx) ∨ g.packing = 1 ∧ ϕx + ϕg ≤ 1 + allowance)) ↔
        ¬(1 - ϕx = 0 ∧ ¬(0 ≤ ϕg ∧ ϕg ≤ allowance)) ∧
          0 ≤ bubbleFraction ϕx ϕg ∧ bubbleFraction ϕx ϕg ≤ g.packing) := by
    intro _ h2
    rcases (show 0 ≤ 1 - ϕx by linarith).eq_or_lt with hm | hm
    · have hx : ϕx = 1 := by linarith
      subst hx
      rcases eq_or_ne ϕg 0 with rfl | h0
      · simp [bubbleFraction, hq0.le, hA.le]
      · by_cases hb : 0 ≤ ϕg ∧ ϕg ≤ allowance
        · have : 0 < ϕg := lt_of_le_of_ne hb.1 (Ne.symm h0)
          have hv : bubbleFraction 1 ϕg = 1 := by simp [bubbleFraction, h0, this, hb.2]
          rw [hv]
          constructor
          · rintro ⟨-, h | h⟩
            · simp only [sub_self, mul_zero] at h; linarith
            · exact ⟨fun h' => h'.2 hb, zero_le_one, h.1.ge⟩
          · rintro ⟨-, -, h⟩
            exact ⟨hb.1, Or.inr ⟨le_antisymm hq h, by linarith [hb.2]⟩⟩
        · constructor
          · rintro ⟨h, h' | h'⟩
            · simp only [sub_self, mul_zero] at h'
              exact absurd (le_antisymm h' h) h0
            · exact absurd ⟨h, by linarith [h'.2]⟩ hb
          · rintro ⟨h, -⟩; exact absurd ⟨sub_self 1, hb⟩ h
    · by_cases h : 1 - ϕx < ϕg ∧ ϕg ≤ 1 - ϕx + allowance
      · have hv : bubbleFraction ϕx ϕg = 1 := by
          simp [bubbleFraction, hm.ne', hm.le, h.1, h.2]
        rw [hv]
        constructor
        · rintro ⟨-, h' | h'⟩
          · nlinarith [h.1]
          · exact ⟨fun h => hm.ne' h.1, zero_le_one, h'.1.ge⟩
        · rintro ⟨-, -, h'⟩
          exact ⟨by linarith [h.1], Or.inr ⟨le_antisymm hq h', by linarith [h.2]⟩⟩
      · have hv : bubbleFraction ϕx ϕg = ϕg / (1 - ϕx) := by
          simp only [bubbleFraction, isZero_real, hm.ne', decide_false, Bool.false_and,
            Bool.false_eq_true, ite_false, le_real, lt_real, hm.le, decide_true, Bool.true_and,
            Bool.and_eq_true, decide_eq_true_eq, h]
        rw [hv, div_le_iff₀ hm]
        constructor
        · rintro ⟨h0, h' | h'⟩
          · exact ⟨fun h => hm.ne' h.1, div_nonneg h0 hm.le, h'⟩
          · refine ⟨fun h => hm.ne' h.1, div_nonneg h0 hm.le, ?_⟩
            rw [h'.1, one_mul]
            by_contra hlt
            exact h ⟨not_le.1 hlt, by linarith [h'.2]⟩
        · rintro ⟨-, h0, h'⟩
          exact ⟨by simpa [hm.ne'] using mul_nonneg h0 hm.le, Or.inl h'⟩
  constructor
  · rintro ⟨h1, h2, h3, h4⟩
    exact ⟨⟨h1, h2⟩, (key h1 h2).1 ⟨h3, h4⟩⟩
  · rintro ⟨⟨h1, h2⟩, h⟩
    have := (key h1 h2).2 h
    exact ⟨h1, h2, this.1, this.2⟩

theorem fluidity?_eq {c g : Law ℝ} (hc : c.Valid) (hg : g.Valid) (ϕx ϕg : ℝ)
    [Decidable (InRange c g ϕx ϕg)] :
    fluidity? c g ϕx ϕg = if InRange c g ϕx ϕg then some (fluidity c g ϕx ϕg) else none := by
  have hi := inRange_both_iff hc hg ϕx ϕg
  have hb := bubbleFraction?_eq ϕx ϕg
  by_cases h0 : 1 - ϕx = 0 ∧ ¬(0 ≤ ϕg ∧ ϕg ≤ allowance)
  · rw [ite_eq_left h0] at hb
    rw [ite_eq_right fun hr => (hi.1 hr).2.1 h0]
    simp [fluidity?, lawFluidity?, hb]
  · rw [ite_eq_right h0] at hb
    by_cases h1 : inRange c ϕx = true <;>
      by_cases h2 : inRange g (bubbleFraction ϕx ϕg) = true
    · rw [ite_eq_left (hi.2 ⟨h1, h0, h2⟩)]; simp [fluidity?, lawFluidity?, fluidity, hb, h1, h2]
    all_goals
      rw [ite_eq_right fun hr => by simp_all]
      simp [fluidity?, lawFluidity?, hb, h1, h2]

theorem ηr?_eq {c g : Law ℝ} (hc : c.Valid) (hg : g.Valid) (m : Melt ℝ) (ε ϕx ϕg : ℝ)
    [Decidable (InRange c g ϕx ϕg)] :
    ηr? c g m ε ϕx ϕg = if InRange c g ϕx ϕg then some (ηr c g m ε ϕx ϕg) else none := by
  have hi := inRange_both_iff hc hg ϕx ϕg
  have hb := bubbleFraction?_eq ϕx ϕg
  by_cases h0 : 1 - ϕx = 0 ∧ ¬(0 ≤ ϕg ∧ ϕg ≤ allowance)
  · rw [ite_eq_left h0] at hb
    rw [ite_eq_right fun hr => (hi.1 hr).2.1 h0]
    simp [ηr?, lawη?, bubbleη?, hb]
  · rw [ite_eq_right h0] at hb
    by_cases h1 : inRange c ϕx = true <;>
      by_cases h2 : inRange g (bubbleFraction ϕx ϕg) = true
    · rw [ite_eq_left (hi.2 ⟨h1, h0, h2⟩)]; simp [ηr?, lawη?, bubbleη?, ηr, hb, h1, h2]
    all_goals
      rw [ite_eq_right fun hr => by simp_all]
      simp [ηr?, lawη?, bubbleη?, hb, h1, h2]

/-- Relative viscosities that the constructor accepts and volume fractions in their range, with
neither phase at the end of its range, satisfy `Admissible`, the hypothesis on the laws and the
fractions that the theorems about `Suspension` share. Hypotheses of those theorems on the
melt law, the strain rate or the flow index of `Vona2011_Crystals` are separate; no constructor
checks them. -/
theorem accepted_admissible {c g : Law ℝ} (h : SuspensionAccepts c g) {ϕx ϕg : ℝ}
    (hr : InRange c g ϕx ϕg) (hx : ϕx ≠ c.packing) (hb : bubbleFraction ϕx ϕg ≠ g.packing) :
    Admissible c g ϕx ϕg := by
  have hx1 : ϕx < c.packing := lt_of_le_of_ne hr.ϕx_le hx
  have h1 : 0 < 1 - ϕx := by linarith [Law.packing_le_one h.crystals.1]
  have hq := Law.packing_le_one h.bubbles.1
  obtain ⟨-, -, h3⟩ := (inRange_both_iff h.crystals.1 h.bubbles.1 ϕx ϕg).1 hr
  have hlt := lt_of_le_of_ne ((inRange_iff _ _).1 h3).2 hb
  have hle : ϕg / (1 - ϕx) ≤ 1 := by
    rw [div_le_one h1]
    rcases hr.ϕg_le with h' | ⟨h', h''⟩
    · nlinarith
    · by_contra hc
      have hv : bubbleFraction ϕx ϕg = 1 := by
        simp [bubbleFraction, h1.ne', h1.le, not_le.1 hc,
          show ϕg ≤ 1 - ϕx + allowance by linarith]
      exact hb (hv.trans h'.symm)
  rw [bubbleFraction_of_le (by linarith) hle] at hlt
  exact ⟨h.crystals, h.bubbles, hr.ϕx_nonneg, hx1, hr.ϕg_nonneg, hlt⟩

theorem accepts_example : SuspensionAccepts (.vona 0.4 0.06 1) (.mader 1e-4 0.3) :=
  ⟨⟨.vona (by norm_num [VonaAccepts]), .mader (by norm_num [MaderAccepts])⟩, id,
    fun h => h.2 trivial⟩

theorem accepts_example_const : SuspensionAccepts (.roscoe 0.6 2.5) .ishiiZuber :=
  ⟨⟨.roscoe (by norm_num [RoscoeAccepts]), .ishiiZuber⟩, id, fun h => h.1⟩

theorem accepted_admissible_witness : ∃ c g : Law ℝ, SuspensionAccepts c g ∧ ∃ ϕx ϕg : ℝ,
    InRange c g ϕx ϕg ∧ ϕx ≠ c.packing ∧ bubbleFraction ϕx ϕg ≠ g.packing :=
  ⟨_, _, accepts_example, 0.2, 0.1, by constructor <;> norm_num [Law.packing],
    by norm_num [Law.packing], by
      rw [bubbleFraction_of_le (by norm_num) (by norm_num)]; norm_num [Law.packing]⟩

/-- "[`compute_εII`] returns `NaN` for volume fractions outside their range", as does
`dεII_dτII`, for every suspension that the constructor accepts. In terms of the fractions passed by
the caller the range is `0 ≤ ϕ_x ≤ ϕ_max` and `0 ≤ ϕ_gas ≤ ϕ_max,g (1 - ϕ_x)`, or
`ϕ_x + ϕ_gas ≤ 1 + 4ϵ` for bubbles with `ϕ_max,g = 1`, which are all but `Roscoe1952_Crystals`. Both
ends of both ranges belong to it: inside, the results are not `NaN` for laws that do not depend on
the strain rate, and for all laws at maximum packing, where the fluidity is zero. Excluded are laws
that depend on the strain rate below maximum packing, where Julia iterates, and `dεII_dτII` at
maximum packing and `τ = 0`, which is `NaN` for a melt law with an infinite derivative there. -/
theorem εII_nan_range {c g : Law ℝ} (h : SuspensionAccepts c g) (m : Melt ℝ) (τ ϕx ϕg : ℝ) :
    (¬InRange c g ϕx ϕg → εII? c g m τ ϕx ϕg = none ∧ dεII? c g m τ ϕx ϕg = none) ∧
      (InRange c g ϕx ϕg → (c.RateIndependent ∧ g.RateIndependent) ∨ fluidity c g ϕx ϕg = 0 →
        εII? c g m τ ϕx ϕg = some (εII c g m τ ϕx ϕg) ∧
          (τ ≠ 0 ∨ fluidity c g ϕx ϕg ≠ 0 →
            dεII? c g m τ ϕx ϕg = some (dεII_dτII c g m τ ϕx ϕg))) := by
  classical
  simp only [εII?, dεII?, fluidity?_eq h.crystals.1 h.bubbles.1]
  exact ⟨fun hr => by simp [hr], fun hr _ => by simp [hr, εII, dεII_dτII]⟩

theorem εII_nan_range_witness : ∃ c g : Law ℝ, SuspensionAccepts c g := ⟨_, _, accepts_example⟩

/-- "`η_r` [...] is `NaN` outside `0 ≤ ϕ_x ≤ ϕ_max`", and for the bubbles outside the same range of
`ϕ_b = ϕ_gas / (1 - ϕ_x)`: the relative viscosity of a suspension is `NaN` if either fraction is
outside, for every suspension that the constructor accepts and at every strain rate. For laws that
do not depend on the strain rate it is `NaN` nowhere else: at maximum packing it is infinite, not
`NaN`. For the other laws it is not `NaN` in the range if the crystals are below maximum packing, or
if the bubbles are and do not depend on the strain rate; the remaining points are those that `ηr?`
does not model. With both phases below maximum packing it is a positive number. -/
theorem ηr_nan_range {c g : Law ℝ} (h : SuspensionAccepts c g) (m : Melt ℝ) (ε ϕx ϕg : ℝ) :
    (¬InRange c g ϕx ϕg → ηr? c g m ε ϕx ϕg = none) ∧
      (InRange c g ϕx ϕg →
        (c.RateIndependent ∧ g.RateIndependent) ∨ (c = .none ∨ ϕx ≠ c.packing) ∨
          (g.RateIndependent ∧ bubbleFraction ϕx ϕg ≠ g.packing) →
        ηr? c g m ε ϕx ϕg ≠ none) ∧
      (InRange c g ϕx ϕg → ϕx ≠ c.packing → bubbleFraction ϕx ϕg ≠ g.packing →
        ∃ v, 0 < v ∧ ηr? c g m ε ϕx ϕg = some v) := by
  classical
  rw [ηr?_eq h.crystals.1 h.bubbles.1]
  exact ⟨fun hr => by simp [hr], fun hr _ => by simp [hr],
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
  · obtain ⟨hx, -, hb⟩ := (inRange_both_iff h.crystals.1 h.bubbles.1 ϕx ϕg).1 hr
    rw [inRange_iff] at hx hb
    have h1 := fluidity_mem h.crystals.1 hc hx.1 hx.2
    have h2 := fluidity_mem h.bubbles.1 hg hb.1 hb.2
    rw [((εII_nan_range h m τ ϕx ϕg).2 hr (Or.inl ⟨hc, hg⟩)).1, Option.some.injEq] at he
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
    ((εII_nan_range accepts_example_const _ _ _ _).2
      (by constructor <;> norm_num [Law.packing]) (Or.inl ⟨trivial, trivial⟩)).1⟩

def entries : List Registry.Entry := [
  { thm := ``keyword_accepts_iff, id := "domain-suspension-aspect-ratio-accepted" },
  { thm := ``accepted_admissible, id := "domain-suspension-accepted-parameters-suffice" },
  { thm := ``εII_nan_range, id := "domain-suspension-rate-nan-range" },
  { thm := ``ηr_nan_range, id := "domain-suspension-viscosity-nan-range" },
  { thm := ``εII_some_le, id := "domain-suspension-rate-at-most-melt" }]

end GeoParamsSpec.Domain.Suspension

end
