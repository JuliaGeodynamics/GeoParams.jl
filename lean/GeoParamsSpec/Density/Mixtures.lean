module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import GeoParamsSpec.Density.EquationOfState

/-!
# Density mixtures

Specification of `PT_Density`, `Compressible_Density`, `T_Density`, `MeltDependent_Density`,
`BubbleFlow_Density`, `GasPyroclast_Density`, `ThreePhase_Density` and `compute_density_ratio` in
`src/Density/Density.jl`.

A mixture holds other density laws, its *sub-laws*, which can be any function of the pressure and
the temperature. Theorems about mixtures therefore quantify over all functions.

The constructor of `BubbleFlow_Density` rejects a volatile content outside `[0, 1]` and a negative
solubility constant, and that of `GasPyroclast_Density` rejects volume fractions outside `[0, 1]`,
with an `ArgumentError`. The solubility constant `a = 0` is accepted. It has its own branch and the
theorem `bubbleFlow_insoluble`; the other theorems about the law assume `0 < a`, because the cutoff
`c0² / a²` is infinite without solubility.
-/

@[expose] public section

namespace GeoParamsSpec.Mixtures

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- A density law as a function of the pressure and the temperature. -/
abbrev Law (α : Type) := α → α → α

/-- `PT_Density(; ρ0, α = a, β = b, T0, P0)(; P, T)` -/
def ptDensity (ρ0 a b T0 P0 : α) : Law α := fun P T => ρ0 * (1 - a * (T - T0) + b * (P - P0))

/-- `Compressible_Density(; ρ0, β = b, P0)(; P)` -/
def compressible (ρ0 b P0 P : α) : α := ρ0 * exp (b * (P - P0))

/-- `T_Density(; ρ0, α = a, T0)(; T)` -/
def tDensity (ρ0 a T0 T : α) : α := ρ0 * (1 - a * (T - T0))

/-- `MeltDependent_Density(; ρsolid, ρmelt)(; P, T, ϕ)` -/
def meltDependent (ρsolid ρmelt : Law α) (P T ϕ : α) : α := ϕ * ρmelt P T + (1 - ϕ) * ρsolid P T

/-- `abs(x)` -/
def abs' (x : α) : α := if lt x 0 then -x else x

/-- The pressure `cutoff` of `BubbleFlow_Density`, from which on all volatiles are dissolved. -/
def cutoff (c0 a : α) : α := c0 * c0 / (a * a)

/-- The dissolved volatile content `c` of `BubbleFlow_Density` -/
def dissolved (c0 a P : α) : α :=
  if isZero a then 0 else if lt P (cutoff c0 a) then a * sqrt (abs' P) else c0

/-- `BubbleFlow_Density(; ρmelt, ρgas, c0, a)(; P, T)`. The gas law is only evaluated if there is
free gas. -/
def bubbleFlow (ρmelt ρgas : Law α) (c0 a P T : α) : α :=
  let c := dissolved c0 a P
  if isZero (c0 - c) then ρmelt P T + 0
  else ((c0 - c) / ρgas P T + (1 - (c0 - c)) / ρmelt P T)⁻¹ + 0

/-- `GasPyroclast_Density(; ρmelt, ρgas, δ, β = b)(; P, T)` -/
def gasPyroclast (ρmelt ρgas : Law α) (δ b P T : α) : α :=
  ρgas P T * δ + ρmelt P T * (1 - b) * (1 - δ)

/-- `ThreePhase_Density(; ρmelt, ρsolid, ρgas)(; P, T, ϕ_gas, ϕ_x)` -/
def threePhase (ρmelt ρsolid ρgas : Law α) (P T ϕ_gas ϕ_x : α) : α :=
  let ρg := if isZero ϕ_gas then 0 else ρgas P T + 0
  let ϕ_m := 1 - ϕ_x - ϕ_gas
  ϕ_m * ρmelt P T + ϕ_gas * ρg + ϕ_x * ρsolid P T

/-- `compute_density_ratio(phase_ratios, MatParam, args)`, given for each phase its ratio and its
density at `args`. The sum starts from the first phase; without phases Julia throws a
`BoundsError`, so theorems exclude the empty list, where this is `0`. -/
def phaseAverage : List (α × α) → α
  | [] => 0
  | p :: ps => ps.foldl (fun val q => val + q.1 * q.2) (p.1 * p.2)

end Generic

/-! ## Theorems over ℝ -/

section Real

open Set

private theorem mul_neg_iff_right {c x : ℝ} (hc : 0 < c) : c * x < 0 ↔ x < 0 :=
  ⟨fun h => by by_contra hx; nlinarith [mul_nonneg hc.le (not_lt.1 hx)],
    mul_neg_of_pos_of_neg hc⟩

/-! ### Laws of pressure and temperature -/

/-- "ρ0 is the density at reference temperature T0 and pressure P0, α is the temperature dependence
of density and β the pressure dependence": relative to `ρ0`, the density falls by `α` per kelvin and
rises by `β` per pascal, at every state. -/
theorem ptDensity_partials (ρ0 a b T0 P0 P T : ℝ) :
    ptDensity ρ0 a b T0 P0 P0 T0 = ρ0 ∧
      HasDerivAt (fun T => ptDensity ρ0 a b T0 P0 P T) (-(ρ0 * a)) T ∧
      HasDerivAt (fun P => ptDensity ρ0 a b T0 P0 P T) (ρ0 * b) P := by
  refine ⟨by simp [ptDensity], ?_, ?_⟩
  · have h := ((((hasDerivAt_id' T).sub_const T0).const_mul a).const_sub 1).add_const (b * (P - P0))
    exact (h.const_mul ρ0).congr_deriv (by ring)
  · have h := (((hasDerivAt_id' P).sub_const P0).const_mul b).const_add (1 - a * (T - T0))
    exact (h.const_mul ρ0).congr_deriv (by ring)

/-- "The law is linear and has no lower bound: the density is negative where
α (T - T0) > 1 + β (P - P0)", and only there. The reference density is taken positive, as a density
is. -/
theorem ptDensity_neg_iff (ρ0 a b T0 P0 P T : ℝ) (hρ : 0 < ρ0) :
    ptDensity ρ0 a b T0 P0 P T < 0 ↔ 1 + b * (P - P0) < a * (T - T0) := by
  simp only [ptDensity]
  rw [mul_neg_iff_right hρ]
  constructor <;> intro h <;> linarith

/-- "ρ0 is the density at reference pressure P0 and β the pressure dependence" of
`Compressible_Density`: `β` is the compressibility `(dρ/dP) / ρ` at every pressure. -/
theorem compressible_deriv (ρ0 b P0 P : ℝ) :
    compressible ρ0 b P0 P0 = ρ0 ∧
      HasDerivAt (compressible ρ0 b P0) (b * compressible ρ0 b P0 P) P := by
  refine ⟨by simp [compressible], ?_⟩
  have h := (((hasDerivAt_id' P).sub_const P0).const_mul b).exp.const_mul ρ0
  exact h.congr_deriv (by simp only [compressible, Scalar.exp_real]; ring)

/-- Invariant: at the reference temperature, the linear pressure dependence of `PT_Density` is the
tangent of `Compressible_Density` at `P0`, with the same density and the same slope `ρ0 β` there,
and lies below it at every other pressure. The reference density is taken positive, as densities
are. -/
theorem ptDensity_lt_compressible (ρ0 a b T0 P0 : ℝ) (hρ : 0 < ρ0) (hb : b ≠ 0) :
    ptDensity ρ0 a b T0 P0 P0 T0 = compressible ρ0 b P0 P0 ∧
      HasDerivAt (fun P => ptDensity ρ0 a b T0 P0 P T0) (ρ0 * b) P0 ∧
      HasDerivAt (compressible ρ0 b P0) (ρ0 * b) P0 ∧
      ∀ P, P ≠ P0 → ptDensity ρ0 a b T0 P0 P T0 < compressible ρ0 b P0 P := by
  have hpt := ptDensity_partials ρ0 a b T0 P0 P0 T0
  have hc := compressible_deriv ρ0 b P0 P0
  refine ⟨hpt.1.trans hc.1.symm, hpt.2.2, hc.2.congr_deriv (by rw [hc.1, mul_comm]), ?_⟩
  intro P hP
  have h := Real.add_one_lt_exp (mul_ne_zero hb (sub_ne_zero.2 hP))
  simp only [ptDensity, compressible, Scalar.exp_real]
  exact mul_lt_mul_of_pos_left (by linarith) hρ

/-- Invariant: `T_Density` is `PT_Density` at its reference pressure, whatever its pressure
dependence. -/
theorem tDensity_eq_ptDensity (ρ0 a b T0 P0 T : ℝ) :
    tDensity ρ0 a T0 T = ptDensity ρ0 a b T0 P0 P0 T := by
  simp [tDensity, ptDensity]

/-! ### Melt and solid -/

/-- "The average density of a partially molten rock", and "any density formulation can be used for
melt and solid": for a melt fraction between 0 and 1 it lies between the densities of the two laws
at the same pressure and temperature, and reaches them at `ϕ = 0` (solid) and `ϕ = 1` (melt). -/
theorem meltDependent_between (ρsolid ρmelt : Law ℝ) (P T ϕ : ℝ) (hϕ : ϕ ∈ Icc 0 1) :
    meltDependent ρsolid ρmelt P T ϕ ∈
        Icc (min (ρsolid P T) (ρmelt P T)) (max (ρsolid P T) (ρmelt P T)) ∧
      meltDependent ρsolid ρmelt P T 0 = ρsolid P T ∧
      meltDependent ρsolid ρmelt P T 1 = ρmelt P T := by
  refine ⟨?_, by simp [meltDependent], by simp [meltDependent]⟩
  have h0 : 0 ≤ ϕ := hϕ.1
  have h1 : 0 ≤ 1 - ϕ := sub_nonneg.2 hϕ.2
  simp only [meltDependent]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left (min_le_right (ρsolid P T) (ρmelt P T)) h0,
      mul_le_mul_of_nonneg_left (min_le_left (ρsolid P T) (ρmelt P T)) h1]
  · nlinarith [mul_le_mul_of_nonneg_left (le_max_right (ρsolid P T) (ρmelt P T)) h0,
      mul_le_mul_of_nonneg_left (le_max_left (ρsolid P T) (ρmelt P T)) h1]

/-- Invariant: where the melt is lighter than the solid, melting lowers the density. -/
theorem meltDependent_strictAnti (ρsolid ρmelt : Law ℝ) (P T : ℝ) (h : ρmelt P T < ρsolid P T) :
    StrictAnti (meltDependent ρsolid ρmelt P T) := by
  intro x y hxy
  simp only [meltDependent]
  nlinarith

/-! ### Bubbly flow -/

/-- `BubbleFlow_Density` accepts these parameters, and also `a = 0`. -/
abbrev ValidBubbleFlow (c0 a : ℝ) : Prop := c0 ∈ Icc 0 1 ∧ 0 < a

private theorem dissolved_eq_min {c0 a P : ℝ} (hv : ValidBubbleFlow c0 a) (hP : 0 ≤ P) :
    dissolved c0 a P = min (a * √P) c0 := by
  have ha := hv.2
  have hc : 0 ≤ c0 := hv.1.1
  have hiff : P < c0 * c0 / (a * a) ↔ a * √P < c0 := by
    rw [lt_div_iff₀ (by positivity)]
    have hs : (a * √P) ^ 2 = P * (a * a) := by rw [mul_pow, Real.sq_sqrt hP]; ring
    rw [← hs, ← sq, sq_lt_sq₀ (by positivity) hc]
  simp only [dissolved, cutoff, abs', Scalar.isZero_real, ha.ne', Scalar.lt_real,
    Scalar.sqrt_real, decide_eq_true_eq, not_lt.2 hP, ite_false, hiff]
  split_ifs with h
  · exact (min_eq_left h.le).symm
  · exact (min_eq_right (not_lt.1 h)).symm

/-- The free gas content is a mass fraction. -/
private theorem free_mem {c0 a P : ℝ} (hv : ValidBubbleFlow c0 a) (hP : 0 ≤ P) :
    c0 - dissolved c0 a P ∈ Icc 0 1 := by
  have h1 : 0 ≤ a * √P := mul_nonneg hv.2.le (Real.sqrt_nonneg P)
  have hc := hv.1
  rw [dissolved_eq_min hv hP]
  constructor
  · linarith [min_le_right (a * √P) c0]
  · linarith [le_min h1 hc.1, hc.2]

/-- Not evaluating the gas law without free gas does not change the formula in `ℝ`. -/
private theorem bubbleFlow_eq (ρmelt ρgas : Law ℝ) (c0 a P T : ℝ) :
    bubbleFlow ρmelt ρgas c0 a P T = ((c0 - dissolved c0 a P) / ρgas P T +
      (1 - (c0 - dissolved c0 a P)) / ρmelt P T)⁻¹ := by
  simp only [bubbleFlow, Scalar.isZero_real, decide_eq_true_eq, add_zero]
  split_ifs with h
  · simp [h]
  · rfl

private theorem specificVolume_pos {x g m : ℝ} (hx : x ∈ Icc (0 : ℝ) 1) (hg : 0 < g) (hm : 0 < m) :
    0 < x / g + (1 - x) / m := by
  rcases hx.1.eq_or_lt with rfl | h
  · simpa using hm
  · have : 0 ≤ (1 - x) / m := div_nonneg (sub_nonneg.2 hx.2) hm.le
    positivity

/-- The docstring: "ρ = 1 / ((c0 - c) / ρg + (1 - (c0 - c)) / ρm)" with "c = a P^{1/2} for
P < c0² / a²" and "c = c0 for P ≥ c0² / a²". The dissolved content `c` is the smaller of the
solubility `a √P` and the total content `c0`, so at the cutoff the two branches agree. "Both
densities must be positive". -/
theorem bubbleFlow_formula (ρmelt ρgas : Law ℝ) (c0 a P T : ℝ) (hv : ValidBubbleFlow c0 a)
    (hP : 0 ≤ P) (_hg : 0 < ρgas P T) (_hm : 0 < ρmelt P T) :
    let c := min (a * √P) c0
    bubbleFlow ρmelt ρgas c0 a P T =
      1 / ((c0 - c) / ρgas P T + (1 - (c0 - c)) / ρmelt P T) := by
  simp only [bubbleFlow_eq, dissolved_eq_min hv hP, one_div]

/-- Invariant: the density lies between those of the gas and the melt at the same pressure and
temperature, which "must be positive". -/
theorem bubbleFlow_between (ρmelt ρgas : Law ℝ) (c0 a P T : ℝ) (hv : ValidBubbleFlow c0 a)
    (hP : 0 ≤ P) (hg : 0 < ρgas P T) (hm : 0 < ρmelt P T) :
    bubbleFlow ρmelt ρgas c0 a P T ∈
      Icc (min (ρgas P T) (ρmelt P T)) (max (ρgas P T) (ρmelt P T)) := by
  have hx := free_mem hv hP
  simp only [bubbleFlow_eq]
  set x := c0 - dissolved c0 a P
  set g := ρgas P T
  set m := ρmelt P T
  have hV := specificVolume_pos hx hg hm
  have hx0 : 0 ≤ x := hx.1
  have hx1 : 0 ≤ 1 - x := sub_nonneg.2 hx.2
  have hlo : 0 < min g m := lt_min hg hm
  have hhi : 0 < max g m := hg.trans_le (le_max_left _ _)
  constructor
  · rw [le_inv_comm₀ hlo hV]
    have h1 : x / g ≤ x / min g m := div_le_div_of_nonneg_left hx0 hlo (min_le_left _ _)
    have h2 : (1 - x) / m ≤ (1 - x) / min g m :=
      div_le_div_of_nonneg_left hx1 hlo (min_le_right _ _)
    calc _ ≤ x / min g m + (1 - x) / min g m := add_le_add h1 h2
      _ = (min g m)⁻¹ := by rw [← add_div]; simp
  · rw [inv_le_comm₀ hV hhi]
    have h1 : x / max g m ≤ x / g := div_le_div_of_nonneg_left hx0 hg (le_max_left _ _)
    have h2 : (1 - x) / max g m ≤ (1 - x) / m :=
      div_le_div_of_nonneg_left hx1 hm (le_max_right _ _)
    calc (max g m)⁻¹ = x / max g m + (1 - x) / max g m := by rw [← add_div]; simp
      _ ≤ _ := add_le_add h1 h2

/-- Invariant: the density is continuous in the pressure, in particular at the cutoff `c0² / a²`
where the docstring switches from `c = a P^{1/2}` to `c = c0`. It is stated on any set `s` of
pressures that are not negative and on which the sub-laws are continuous and positive. For `T > 0`
these are all `P > 0` for `IdealGas_Density`, all `P ≥ 0` for `ConstantDensity` and
`Compressible_Density` with `ρ0 > 0`, and the pressures where the linear `PT_Density` is positive.
`HalbachChatterjee_Density` has a jump below 694 K, which the mixture inherits. -/
theorem bubbleFlow_continuousOn (ρmelt ρgas : Law ℝ) (c0 a T : ℝ) (s : Set ℝ)
    (hv : ValidBubbleFlow c0 a) (hs : s ⊆ Ici 0) (hgc : ContinuousOn (fun P => ρgas P T) s)
    (hmc : ContinuousOn (fun P => ρmelt P T) s) (hg : ∀ P ∈ s, 0 < ρgas P T)
    (hm : ∀ P ∈ s, 0 < ρmelt P T) :
    ContinuousOn (fun P => bubbleFlow ρmelt ρgas c0 a P T) s := by
  have hd : ContinuousOn (dissolved c0 a) s :=
    ContinuousOn.congr (f := fun P => min (a * √P) c0) (by fun_prop)
      fun P hP => dissolved_eq_min hv (hs hP)
  simp only [bubbleFlow_eq]
  refine ContinuousOn.inv₀ ?_ fun P hP =>
    (specificVolume_pos (free_mem hv (hs hP)) (hg P hP) (hm P hP)).ne'
  exact ((continuousOn_const.sub hd).div hgc fun P hP => (hg P hP).ne').add
    ((continuousOn_const.sub (continuousOn_const.sub hd)).div hmc fun P hP => (hm P hP).ne')

/-- "c = c0 for P ≥ c0² / a²": from the cutoff on all volatiles are dissolved, and the density is
that of the melt at the same pressure and temperature, "whatever the gas law returns". The melt
density "must be positive". -/
theorem bubbleFlow_above_cutoff (ρmelt ρgas : Law ℝ) (c0 a P T : ℝ) (hv : ValidBubbleFlow c0 a)
    (hP : c0 ^ 2 / a ^ 2 ≤ P) (_hm : 0 < ρmelt P T) :
    bubbleFlow ρmelt ρgas c0 a P T = ρmelt P T := by
  have h : ¬ P < c0 * c0 / (a * a) := by rw [not_lt, ← sq, ← sq]; exact hP
  simp [bubbleFlow_eq, dissolved, cutoff, hv.2.ne', h]

/-- "With `a = 0` all volatiles are free gas at any pressure": the mass fraction of the gas is the
total content `c0`. "Both densities must be positive". -/
theorem bubbleFlow_insoluble (ρmelt ρgas : Law ℝ) (c0 P T : ℝ) (_hc : c0 ∈ Icc 0 1) (_hP : 0 ≤ P)
    (_hg : 0 < ρgas P T) (_hm : 0 < ρmelt P T) :
    bubbleFlow ρmelt ρgas c0 0 P T = 1 / (c0 / ρgas P T + (1 - c0) / ρmelt P T) := by
  simp [bubbleFlow_eq, dissolved]

/-- Invariant: the density increases with the pressure up to the cutoff, because gas dissolves. It
is stated on any set `s` of such pressures on which the gas density is positive and below that of
the melt, and neither density decreases with the pressure. `ConstantDensity`, `IdealGas_Density` for
`T > 0`, and `PT_Density` and `Compressible_Density` for `ρ0 > 0` and `β ≥ 0` do not decrease.
`RedlichKwong_Density` does not qualify at low pressure, where the fit decreases with pressure. -/
theorem bubbleFlow_strictMonoOn (ρmelt ρgas : Law ℝ) (c0 a T : ℝ) (s : Set ℝ)
    (hv : ValidBubbleFlow c0 a) (hs : s ⊆ Icc 0 (c0 ^ 2 / a ^ 2))
    (hgm : MonotoneOn (fun P => ρgas P T) s) (hmm : MonotoneOn (fun P => ρmelt P T) s)
    (hg : ∀ P ∈ s, 0 < ρgas P T) (hlt : ∀ P ∈ s, ρgas P T < ρmelt P T) :
    StrictMonoOn (fun P => bubbleFlow ρmelt ρgas c0 a P T) s := by
  intro P hP Q hQ hPQ
  have ha := hv.2
  have hc : 0 ≤ c0 := hv.1.1
  have hsol : ∀ x ∈ s, dissolved c0 a x = a * √x := fun x hx => by
    rw [dissolved_eq_min hv (hs hx).1]
    refine min_eq_left ?_
    have : √x ≤ c0 / a := Real.sqrt_le_iff.2 ⟨by positivity, by rw [div_pow]; exact (hs hx).2⟩
    rw [le_div_iff₀ ha] at this; linarith
  have hd : dissolved c0 a P < dissolved c0 a Q := by
    rw [hsol P hP, hsol Q hQ]
    exact mul_lt_mul_of_pos_left (Real.sqrt_lt_sqrt (hs hP).1 hPQ) ha
  have hgP := hg P hP
  have hmP := hgP.trans (hlt P hP)
  have hxQ := free_mem hv (hs hQ).1
  simp only [bubbleFlow_eq]
  refine inv_strictAnti₀ (specificVolume_pos hxQ (hg Q hQ) ((hg Q hQ).trans (hlt Q hQ))) ?_
  have hinv : 1 / ρmelt P T < 1 / ρgas P T := one_div_lt_one_div_of_lt hgP (hlt P hP)
  calc (c0 - dissolved c0 a Q) / ρgas Q T + (1 - (c0 - dissolved c0 a Q)) / ρmelt Q T
      ≤ (c0 - dissolved c0 a Q) / ρgas P T + (1 - (c0 - dissolved c0 a Q)) / ρmelt P T :=
        add_le_add (div_le_div_of_nonneg_left hxQ.1 hgP (hgm hP hQ hPQ.le))
          (div_le_div_of_nonneg_left (sub_nonneg.2 hxQ.2) hmP (hmm hP hQ hPQ.le))
    _ < (c0 - dissolved c0 a P) / ρgas P T + (1 - (c0 - dissolved c0 a P)) / ρmelt P T := by
        rw [← sub_pos]
        calc 0 < (dissolved c0 a Q - dissolved c0 a P) * (1 / ρgas P T - 1 / ρmelt P T) :=
              mul_pos (sub_pos.2 hd) (sub_pos.2 hinv)
          _ = _ := by ring

/-- "`ρmelt` and `ρgas` receive the same arguments as the mixture, so an equation of state is
evaluated at its `P` and `T`": exchanging a sub-law changes the density of the mixture exactly if it
changes the density of that constituent at this pressure and temperature. The gas counts below the
cutoff, where some of it is free. Sub-laws evaluated at another pressure would not satisfy this. -/
theorem bubbleFlow_sublaw_state (ρmelt ρmelt' ρgas ρgas' : Law ℝ) (c0 a P T : ℝ)
    (hv : ValidBubbleFlow c0 a) (hP : 0 < P) (_hg : 0 < ρgas P T) (_hg' : 0 < ρgas' P T)
    (_hm : 0 < ρmelt P T) (_hm' : 0 < ρmelt' P T) :
    (bubbleFlow ρmelt ρgas c0 a P T = bubbleFlow ρmelt' ρgas c0 a P T ↔
        ρmelt P T = ρmelt' P T) ∧
      (P < c0 ^ 2 / a ^ 2 → (bubbleFlow ρmelt ρgas c0 a P T = bubbleFlow ρmelt ρgas' c0 a P T ↔
        ρgas P T = ρgas' P T)) := by
  have hs : 0 < a * √P := mul_pos hv.2 (Real.sqrt_pos.2 hP)
  have hd := dissolved_eq_min hv hP.le
  constructor
  · have hx : 1 - (c0 - dissolved c0 a P) ≠ 0 := by
      rw [hd]
      rcases hv.1.1.eq_or_lt with h | h
      · rw [← h, min_eq_right hs.le]; norm_num
      · linarith [lt_min hs h, hv.1.2]
    simp only [bubbleFlow_eq, inv_inj, add_right_inj, div_eq_mul_inv _ (ρmelt P T),
      div_eq_mul_inv _ (ρmelt' P T), mul_right_inj' hx]
  · intro hlt
    have hx : c0 - dissolved c0 a P ≠ 0 := by
      have h : P < c0 * c0 / (a * a) := by rw [← sq, ← sq]; exact hlt
      have hne : a * √P < c0 := by
        rw [lt_div_iff₀ (mul_pos hv.2 hv.2)] at h
        refine lt_of_pow_lt_pow_left₀ 2 hv.1.1 ?_
        rw [mul_pow, Real.sq_sqrt hP.le]; linarith
      rw [hd, min_eq_left hne.le]; exact (sub_pos.2 hne).ne'
    simp only [bubbleFlow_eq, inv_inj, add_left_inj, div_eq_mul_inv _ (ρgas P T),
      div_eq_mul_inv _ (ρgas' P T), mul_right_inj' hx]

/-! ### Gas and pyroclasts -/

/-- `GasPyroclast_Density` accepts these parameters. -/
abbrev ValidGasPyroclast (δ b : ℝ) : Prop := δ ∈ Icc 0 1 ∧ b ∈ Icc 0 1

/-- The docstring: "ρ = ρg δ + ρp (1 - δ)" with "ρp = ρm (1 - β) + ρg β ≈ ρm (1 - β)", and "the law
uses the approximation [...]. The density is therefore too low by ρg β (1 - δ)". -/
theorem gasPyroclast_deficit (ρmelt ρgas : Law ℝ) (δ b P T : ℝ) :
    let ρp := ρmelt P T * (1 - b) + ρgas P T * b
    gasPyroclast ρmelt ρgas δ b P T =
      ρgas P T * δ + ρp * (1 - δ) - ρgas P T * b * (1 - δ) := by
  simp only [gasPyroclast]; ring

/-- Invariant: the density is not negative and not above both the gas and the melt density, which
are not negative. -/
theorem gasPyroclast_bounds (ρmelt ρgas : Law ℝ) (δ b P T : ℝ) (hv : ValidGasPyroclast δ b)
    (hg : 0 ≤ ρgas P T) (hm : 0 ≤ ρmelt P T) :
    gasPyroclast ρmelt ρgas δ b P T ∈ Icc 0 (max (ρgas P T) (ρmelt P T)) := by
  obtain ⟨⟨hδ, hδ'⟩, hb, hb'⟩ := hv
  have hδ' := sub_nonneg.2 hδ'
  have hb' := sub_nonneg.2 hb'
  simp only [gasPyroclast]
  refine ⟨by positivity, ?_⟩
  have h1 := mul_le_mul_of_nonneg_right (le_max_left (ρgas P T) (ρmelt P T)) hδ
  have h2 : ρmelt P T * (1 - b) ≤ max (ρgas P T) (ρmelt P T) :=
    (mul_le_of_le_one_right hm (by linarith)).trans (le_max_right _ _)
  nlinarith [mul_le_mul_of_nonneg_right h2 hδ']

/-- "It is below ρg where β > 1 - ρg / ρm", and only there: unlike a mixture, the law leaves the
range between gas and melt. At `δ = 1` there are no particles and the density is that of the gas. -/
theorem gasPyroclast_lt_gas_iff (ρmelt ρgas : Law ℝ) (δ b P T : ℝ) (hδ : δ < 1)
    (hm : 0 < ρmelt P T) :
    gasPyroclast ρmelt ρgas δ b P T < ρgas P T ↔ 1 - ρgas P T / ρmelt P T < b := by
  have h : gasPyroclast ρmelt ρgas δ b P T - ρgas P T =
      (1 - δ) * (ρmelt P T * (1 - b) - ρgas P T) := by simp only [gasPyroclast]; ring
  rw [← sub_neg, h, mul_neg_iff_right (sub_pos.2 hδ), sub_neg, sub_lt_comm,
    lt_div_iff₀ hm, mul_comm]

/-! ### Melt, crystals and gas -/

/-- The docstring: "ρ = εm ρm + εg ρg + εx ρx, εm = 1 - εx - εg". Not evaluating the gas law without
gas does not change this. -/
theorem threePhase_formula (ρmelt ρsolid ρgas : Law ℝ) (P T ϕ_gas ϕ_x : ℝ) :
    threePhase ρmelt ρsolid ρgas P T ϕ_gas ϕ_x =
      (1 - ϕ_x - ϕ_gas) * ρmelt P T + ϕ_gas * ρgas P T + ϕ_x * ρsolid P T := by
  simp only [threePhase, Scalar.isZero_real, decide_eq_true_eq]
  split_ifs with h
  · simp [h]
  · rw [add_zero]

/-- Invariant: for volume fractions that are not negative and add up to 1, the density lies within
any bounds on the densities of the phases. The gas density needs to be within them only if there is
gas. -/
theorem threePhase_between (ρmelt ρsolid ρgas : Law ℝ) (P T ϕ_gas ϕ_x lo hi : ℝ)
    (hg : 0 ≤ ϕ_gas) (hx : 0 ≤ ϕ_x) (hsum : ϕ_x + ϕ_gas ≤ 1) (hρm : ρmelt P T ∈ Icc lo hi)
    (hρx : ρsolid P T ∈ Icc lo hi) (hρg : ϕ_gas ≠ 0 → ρgas P T ∈ Icc lo hi) :
    threePhase ρmelt ρsolid ρgas P T ϕ_gas ϕ_x ∈ Icc lo hi := by
  rw [threePhase_formula]
  have hm : 0 ≤ 1 - ϕ_x - ϕ_gas := by linarith
  have h1 := mul_le_mul_of_nonneg_left hρm.1 hm
  have h2 := mul_le_mul_of_nonneg_left hρm.2 hm
  have h3 := mul_le_mul_of_nonneg_left hρx.1 hx
  have h4 := mul_le_mul_of_nonneg_left hρx.2 hx
  have h5 : ϕ_gas * lo ≤ ϕ_gas * ρgas P T ∧ ϕ_gas * ρgas P T ≤ ϕ_gas * hi := by
    by_cases h : ϕ_gas = 0
    · simp [h]
    · exact ⟨mul_le_mul_of_nonneg_left (hρg h).1 hg, mul_le_mul_of_nonneg_left (hρg h).2 hg⟩
  constructor <;> nlinarith [h5.1, h5.2]

/-- "A cell with no exsolved gas never depends on the gas closure at all": without gas the density
is that of `MeltDependent_Density` with the melt fraction `1 - ϕ_x`, for any gas law. -/
theorem threePhase_without_gas (ρmelt ρsolid ρgas : Law ℝ) (P T ϕ_x : ℝ) :
    threePhase ρmelt ρsolid ρgas P T 0 ϕ_x = meltDependent ρsolid ρmelt P T (1 - ϕ_x) := by
  simp only [threePhase, meltDependent, Scalar.isZero_real, decide_true, ite_true]; ring

/-! ### Averages over phases -/

private theorem foldl_eq (phases : List (ℝ × ℝ)) (s : ℝ) :
    phases.foldl (fun val p => val + p.1 * p.2) s = s + (phases.map fun p => p.1 * p.2).sum := by
  induction phases generalizing s with
  | nil => simp
  | cons p ps ih => simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih]; ring

private theorem phaseAverage_eq (phases : List (ℝ × ℝ)) :
    phaseAverage phases = (phases.map fun p => p.1 * p.2).sum := by
  cases phases with
  | nil => rfl
  | cons p ps => simp only [phaseAverage, foldl_eq, List.map_cons, List.sum_cons]

/-- "The phase-fraction-weighted average density", where "the fractions must add up to 1": for
fractions that are not negative, it lies within any bounds on the densities of the phases. -/
theorem phaseAverage_between (phases : List (ℝ × ℝ)) (lo hi : ℝ)
    (hr : ∀ p ∈ phases, 0 ≤ p.1) (hsum : (phases.map Prod.fst).sum = 1)
    (hρ : ∀ p ∈ phases, p.2 ∈ Icc lo hi) : phaseAverage phases ∈ Icc lo hi := by
  suffices h : (phases.map Prod.fst).sum * lo ≤ phaseAverage phases ∧
      phaseAverage phases ≤ (phases.map Prod.fst).sum * hi by simpa [hsum] using h
  rw [phaseAverage_eq]
  clear hsum
  induction phases with
  | nil => simp
  | cons p ps ih =>
    have := ih (fun q hq => hr q (.tail _ hq)) (fun q hq => hρ q (.tail _ hq))
    have h0 := hr p (.head _)
    have h1 := hρ p (.head _)
    simp only [List.map_cons, List.sum_cons]
    constructor <;>
      nlinarith [mul_le_mul_of_nonneg_left h1.1 h0, mul_le_mul_of_nonneg_left h1.2 h0]

/-- "The fractions [...] are not normalized": if all phases have the density `ρ`, the result is `ρ`
times the sum of the fractions. There is at least one phase. -/
theorem phaseAverage_not_normalized (ratios : List ℝ) (ρ : ℝ) (_h : ratios ≠ []) :
    phaseAverage (ratios.map fun r => (r, ρ)) = ratios.sum * ρ := by
  rw [phaseAverage_eq, List.map_map]
  clear _h
  induction ratios with
  | nil => simp
  | cons r rs ih => simp only [List.map_cons, List.sum_cons, ih, Function.comp]; ring

/-! ### Witnesses -/

private theorem bubbleFlow_valid : ValidBubbleFlow 0.05 4.1e-6 := by norm_num [ValidBubbleFlow]

theorem ptDensity_neg_iff_witness : ∃ ρ0 _a _b _T0 _P0 _P _T : ℝ, 0 < ρ0 :=
  ⟨2900, 3e-5, 1e-9, 273.15, 0, 1e8, 1000, by norm_num⟩

theorem ptDensity_lt_compressible_witness : ∃ ρ0 _a b _T0 _P0 : ℝ, 0 < ρ0 ∧ b ≠ 0 :=
  ⟨2900, 3e-5, 1e-9, 273.15, 0, by norm_num⟩

theorem meltDependent_between_witness :
    ∃ (_ρsolid _ρmelt : Law ℝ) (_P _T ϕ : ℝ), ϕ ∈ Icc 0 1 :=
  ⟨ptDensity 2900 3e-5 1e-9 273.15 0, fun _ _ => 2200, 1e8, 1000, 0.2, by norm_num⟩

theorem meltDependent_strictAnti_witness :
    ∃ (ρsolid ρmelt : Law ℝ) (P T : ℝ), ρmelt P T < ρsolid P T :=
  ⟨fun _ _ => 2900, fun _ _ => 2200, 1e8, 1000, by norm_num⟩

theorem bubbleFlow_formula_witness : ∃ (ρmelt ρgas : Law ℝ) (c0 a P T : ℝ),
    ValidBubbleFlow c0 a ∧ 0 ≤ P ∧ 0 < ρgas P T ∧ 0 < ρmelt P T :=
  ⟨fun _ _ => 2200, EquationOfState.idealGas 461.5, 0.05, 4.1e-6, 1e8, 1000, bubbleFlow_valid,
    by norm_num [EquationOfState.idealGas]⟩

theorem bubbleFlow_between_witness : ∃ (ρmelt ρgas : Law ℝ) (c0 a P T : ℝ),
    ValidBubbleFlow c0 a ∧ 0 ≤ P ∧ 0 < ρgas P T ∧ 0 < ρmelt P T := bubbleFlow_formula_witness

theorem bubbleFlow_continuousOn_witness : ∃ (ρmelt ρgas : Law ℝ) (c0 a T : ℝ) (s : Set ℝ),
    ValidBubbleFlow c0 a ∧ s ⊆ Ici 0 ∧ ContinuousOn (fun P => ρgas P T) s ∧
      ContinuousOn (fun P => ρmelt P T) s ∧ (∀ P ∈ s, 0 < ρgas P T) ∧ ∀ P ∈ s, 0 < ρmelt P T := by
  refine ⟨fun _ _ => 2200, EquationOfState.idealGas 461.5, 0.05, 4.1e-6, 1000, Ioi 0,
    bubbleFlow_valid, Ioi_subset_Ici_self, ?_, continuousOn_const, fun P hP => ?_,
    fun _ _ => by norm_num⟩
  · unfold EquationOfState.idealGas; exact (continuous_id.div_const _).continuousOn
  · exact div_pos hP (by norm_num)

theorem bubbleFlow_above_cutoff_witness : ∃ (ρmelt _ρgas : Law ℝ) (c0 a P T : ℝ),
    ValidBubbleFlow c0 a ∧ c0 ^ 2 / a ^ 2 ≤ P ∧ 0 < ρmelt P T :=
  ⟨fun _ _ => 2200, EquationOfState.idealGas 461.5, 0.05, 4.1e-6, 1e9, 1000, bubbleFlow_valid,
    by norm_num⟩

theorem bubbleFlow_insoluble_witness : ∃ (ρmelt ρgas : Law ℝ) (c0 P T : ℝ),
    c0 ∈ Icc 0 1 ∧ 0 ≤ P ∧ 0 < ρgas P T ∧ 0 < ρmelt P T :=
  ⟨fun _ _ => 2200, EquationOfState.idealGas 461.5, 0.05, 1e8, 1000,
    by norm_num [EquationOfState.idealGas]⟩

theorem bubbleFlow_strictMonoOn_witness : ∃ (ρmelt ρgas : Law ℝ) (c0 a T : ℝ) (s : Set ℝ),
    ValidBubbleFlow c0 a ∧ s ⊆ Icc 0 (c0 ^ 2 / a ^ 2) ∧ MonotoneOn (fun P => ρgas P T) s ∧
      MonotoneOn (fun P => ρmelt P T) s ∧ (∀ P ∈ s, 0 < ρgas P T) ∧
      ∀ P ∈ s, ρgas P T < ρmelt P T := by
  refine ⟨fun _ _ => 2200, EquationOfState.idealGas 461.5, 0.05, 4.1e-6, 1000, Ioc 0 1e8,
    bubbleFlow_valid, fun P hP => ⟨hP.1.le, hP.2.trans (by norm_num)⟩, fun P _ Q _ h => ?_,
    fun _ _ _ _ _ => le_rfl, fun P hP => div_pos hP.1 (by norm_num), fun P hP => ?_⟩
  · exact div_le_div_of_nonneg_right h (by norm_num)
  · have := hP.2
    simp only [EquationOfState.idealGas]
    rw [div_lt_iff₀ (by norm_num)]; linarith

theorem bubbleFlow_sublaw_state_witness :
    ∃ (ρmelt ρmelt' ρgas ρgas' : Law ℝ) (c0 a P T : ℝ), ValidBubbleFlow c0 a ∧ 0 < P ∧
      0 < ρgas P T ∧ 0 < ρgas' P T ∧ 0 < ρmelt P T ∧ 0 < ρmelt' P T :=
  ⟨ptDensity 2200 0 1e-9 273.15 0, fun _ _ => 2200, EquationOfState.idealGas 461.5, fun _ _ => 1,
    0.05, 4.1e-6, 1e8, 1000, bubbleFlow_valid,
    by norm_num [EquationOfState.idealGas, ptDensity]⟩

theorem gasPyroclast_bounds_witness : ∃ (ρmelt ρgas : Law ℝ) (δ b P T : ℝ),
    ValidGasPyroclast δ b ∧ 0 ≤ ρgas P T ∧ 0 ≤ ρmelt P T :=
  ⟨fun _ _ => 2200, EquationOfState.idealGas 461.5, 0.2, 0.3, 1e8, 1000,
    by norm_num [ValidGasPyroclast], by norm_num [EquationOfState.idealGas], by norm_num⟩

theorem gasPyroclast_lt_gas_iff_witness :
    ∃ (ρmelt _ρgas : Law ℝ) (δ _b P T : ℝ), δ < 1 ∧ 0 < ρmelt P T :=
  ⟨fun _ _ => 2200, fun _ _ => 1, 0.2, 0.3, 1e8, 1000, by norm_num⟩

theorem threePhase_between_witness :
    ∃ (ρmelt ρsolid ρgas : Law ℝ) (P T ϕ_gas ϕ_x lo hi : ℝ), 0 ≤ ϕ_gas ∧ 0 ≤ ϕ_x ∧
      ϕ_x + ϕ_gas ≤ 1 ∧ ρmelt P T ∈ Icc lo hi ∧ ρsolid P T ∈ Icc lo hi ∧
      (ϕ_gas ≠ 0 → ρgas P T ∈ Icc lo hi) :=
  ⟨fun _ _ => 2300, fun _ _ => 2600, EquationOfState.idealGas 461.5, 1e8, 1000, 0.1, 0.3, 0, 3000,
    by norm_num [EquationOfState.idealGas]⟩

theorem phaseAverage_not_normalized_witness : ∃ (ratios : List ℝ) (_ρ : ℝ), ratios ≠ [] :=
  ⟨[0.3, 0.6], 2900, by simp⟩

theorem phaseAverage_between_witness : ∃ (phases : List (ℝ × ℝ)) (lo hi : ℝ),
    (∀ p ∈ phases, 0 ≤ p.1) ∧ (phases.map Prod.fst).sum = 1 ∧ ∀ p ∈ phases, p.2 ∈ Icc lo hi :=
  ⟨[(0.3, 2900), (0.7, 2200)], 2000, 3000, by norm_num⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``ptDensity_partials, id := "mixtures-pt-dependence" },
  { thm := ``ptDensity_neg_iff, id := "mixtures-pt-negative" },
  { thm := ``compressible_deriv, id := "mixtures-compressible-compressibility" },
  { thm := ``ptDensity_lt_compressible, id := "mixtures-pt-below-compressible" },
  { thm := ``tDensity_eq_ptDensity, id := "mixtures-t-reference-pressure" },
  { thm := ``meltDependent_between, id := "mixtures-melt-between" },
  { thm := ``meltDependent_strictAnti, id := "mixtures-melt-decreasing" },
  { thm := ``bubbleFlow_formula, id := "mixtures-bubble-formula" },
  { thm := ``bubbleFlow_between, id := "mixtures-bubble-between" },
  { thm := ``bubbleFlow_continuousOn, id := "mixtures-bubble-continuous" },
  { thm := ``bubbleFlow_above_cutoff, id := "mixtures-bubble-above-cutoff" },
  { thm := ``bubbleFlow_insoluble, id := "mixtures-bubble-insoluble" },
  { thm := ``bubbleFlow_strictMonoOn, id := "mixtures-bubble-increasing" },
  { thm := ``bubbleFlow_sublaw_state, id := "mixtures-bubble-sublaw-state" },
  { thm := ``gasPyroclast_deficit, id := "mixtures-pyroclast-deficit" },
  { thm := ``gasPyroclast_bounds, id := "mixtures-pyroclast-bounds" },
  { thm := ``gasPyroclast_lt_gas_iff, id := "mixtures-pyroclast-below-gas" },
  { thm := ``threePhase_formula, id := "mixtures-threephase-formula" },
  { thm := ``threePhase_between, id := "mixtures-threephase-between" },
  { thm := ``threePhase_without_gas, id := "mixtures-threephase-without-gas" },
  { thm := ``phaseAverage_between, id := "mixtures-average-between" },
  { thm := ``phaseAverage_not_normalized, id := "mixtures-average-not-normalized" }]

end GeoParamsSpec.Mixtures

end
