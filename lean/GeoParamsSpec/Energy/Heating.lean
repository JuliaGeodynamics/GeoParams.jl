module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.LinearAlgebra.Matrix.Symmetric
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-!
# Radioactive and shear heating

Specification of `ExpDepthDependentRadioactiveHeat` in `src/Energy/RadioactiveHeat.jl` and of
`ConstantShearheating` in `src/Energy/Shearheating.jl`.

The constructors reject `h_r ≤ 0` and `Χ` outside `[0, 1]` with an `ArgumentError`.

`shearSum` is the sum over the entries of the arguments that Julia computes for a `Matrix` or for a
tuple of all components. `shearVoigt2` and `shearVoigt3` are the methods for tuples of 3 and 6
entries, which hold a symmetric tensor in Voigt notation. Arguments of different lengths, for which
Julia throws a `DimensionMismatch`, cannot be written here: the length is part of their type.
-/

@[expose] public section

namespace GeoParamsSpec.Heating

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- `ExpDepthDependentRadioactiveHeat(; H_0 = H0, h_r = hr, z_0 = z0)(; z)` -/
def radioactive (H0 hr z0 z : α) : α := H0 * exp (-(z - z0) / hr)

/-- `sum(x)`, from the left as for a tuple in Julia -/
def sumList (x : List α) : α := x.foldl (· + ·) 0

/-- `_contract(τ, ε, ε_el)`, entry by entry. `none` stands for `ε_el = nothing`. -/
def shearSum {n : ℕ} (τ ε : Fin n → α) (εel : Option (Fin n → α)) : α :=
  match εel with
  | none => sumList (List.ofFn fun i => τ i * ε i)
  | some e => sumList (List.ofFn fun i => τ i * (ε i - e i))

/-- `_full_tensor(x)` of a 3-tuple -/
def expand2 (x : Fin 3 → α) : Fin 4 → α := ![x 0, x 1, x 2, x 2]

/-- `_full_tensor(x)` of a 6-tuple -/
def expand3 (x : Fin 6 → α) : Fin 9 → α := ![x 0, x 1, x 2, x 3, x 4, x 5, x 3, x 4, x 5]

/-- `_compute_shearheating(τ, ε, ε_el)` for 3-tuples -/
def shearVoigt2 (τ ε : Fin 3 → α) (εel : Option (Fin 3 → α)) : α :=
  shearSum (expand2 τ) (expand2 ε) (εel.map expand2)

/-- `_compute_shearheating(τ, ε, ε_el)` for 6-tuples -/
def shearVoigt3 (τ ε : Fin 6 → α) (εel : Option (Fin 6 → α)) : α :=
  shearSum (expand3 τ) (expand3 ε) (εel.map expand3)

/-- `compute_shearheating(ConstantShearheating(X), τ, ε, ε_el)`, where `W` is the result of
`_compute_shearheating(τ, ε, ε_el)` -/
def shearHeating (X W : α) : α := X * W

end Generic

/-! ## Theorems over ℝ -/

section Real

open Filter MeasureTheory Set Topology

/-! ### Radioactive heat -/

/-- "``H_0`` is the radioactive heat source at ``z = z_0`` which decays with depth over a
characteristic distance ``h_r``": each `h_r` divides the source by `e`, from any depth. -/
theorem radioactive_decay (H0 hr z0 z : ℝ) (hh : 0 < hr) :
    radioactive H0 hr z0 z0 = H0 ∧
      radioactive H0 hr z0 (z + hr) = radioactive H0 hr z0 z / Real.exp 1 := by
  simp only [radioactive, Scalar.exp_real]
  refine ⟨by simp, ?_⟩
  have : -(z + hr - z0) / hr = -(z - z0) / hr - 1 := by field_simp; ring
  rw [this, Real.exp_sub, mul_div_assoc]

/-- "decays with depth": a positive source decreases with `z` and stays positive. -/
theorem radioactive_strictAnti (H0 hr z0 : ℝ) (hH : 0 < H0) (hh : 0 < hr) :
    StrictAnti (radioactive H0 hr z0) ∧ ∀ z, 0 < radioactive H0 hr z0 z := by
  refine ⟨fun x y hxy => ?_, fun z => mul_pos hH (Real.exp_pos _)⟩
  have : -(y - z0) / hr < -(x - z0) / hr := by gcongr
  exact mul_lt_mul_of_pos_left (Real.exp_lt_exp.2 this) hH

private theorem radioactive_hasDerivAt (H0 hr z0 z : ℝ) (hh : 0 < hr) :
    HasDerivAt (fun z => -hr * radioactive H0 hr z0 z) (radioactive H0 hr z0 z) z := by
  simp only [radioactive, Scalar.exp_real]
  have hi : HasDerivAt (fun z => -(z - z0) / hr) (-1 / hr) z :=
    ((hasDerivAt_id' z).sub_const z0).neg.div_const hr
  convert (hi.exp.const_mul H0).const_mul (-hr) using 1
  field_simp

private theorem radioactive_tendsto (H0 hr z0 : ℝ) (hh : 0 < hr) :
    Tendsto (fun z => -hr * radioactive H0 hr z0 z) atTop (𝓝 0) := by
  have h1 : Tendsto (fun z : ℝ => (z - z0) / hr) atTop atTop :=
    (tendsto_atTop_add_const_right _ (-z0) tendsto_id).atTop_div_const hh
  have h2 := ((Real.tendsto_exp_neg_atTop_nhds_zero.comp h1).const_mul H0).const_mul (-hr)
  simp only [mul_zero] at h2
  refine h2.congr fun z => ?_
  simp only [radioactive, Scalar.exp_real, Function.comp_apply, neg_div]

/-- Invariant: the source below depth `z` adds up to the finite heat flux `h_r H_r(z)`. -/
theorem radioactive_integral (H0 hr z0 z : ℝ) (hh : 0 < hr) :
    IntegrableOn (radioactive H0 hr z0) (Ioi z) ∧
      ∫ x in Ioi z, radioactive H0 hr z0 x = hr * radioactive H0 hr z0 z := by
  have h1 : IntegrableOn (radioactive 1 hr z0) (Ioi z) :=
    integrableOn_Ioi_deriv_of_nonneg' (fun x _ => radioactive_hasDerivAt 1 hr z0 x hh)
      (fun x _ => mul_nonneg zero_le_one (Real.exp_pos _).le) (radioactive_tendsto 1 hr z0 hh)
  have hi : IntegrableOn (radioactive H0 hr z0) (Ioi z) := by
    refine (h1.const_mul H0).congr (.of_forall fun x => ?_)
    simp [radioactive]
  refine ⟨hi, ?_⟩
  rw [integral_Ioi_of_hasDerivAt_of_tendsto'
    (fun x _ => radioactive_hasDerivAt H0 hr z0 x hh) hi (radioactive_tendsto H0 hr z0 hh)]
  ring

/-- Invariant: the law nondimensionalizes. With a unit of length `L` and of volumetric heating `Q`,
the scaled law at the scaled depth is the scaled source. -/
theorem radioactive_homogeneous (H0 hr z0 z L Q : ℝ) (hh : 0 < hr) (hL : 0 < L) (_hQ : 0 < Q) :
    radioactive (H0 / Q) (hr / L) (z0 / L) (z / L) = radioactive H0 hr z0 z / Q := by
  simp only [radioactive, Scalar.exp_real]
  have : -(z / L - z0 / L) / (hr / L) = -(z - z0) / hr := by field_simp
  rw [this]; ring

/-! ### Shear heating -/

open Matrix

private theorem shearSum_eq {n : ℕ} (τ ε : Fin n → ℝ) (εel : Option (Fin n → ℝ)) :
    shearSum τ ε εel = ∑ i, τ i * (ε i - εel.getD 0 i) := by
  cases εel <;> simp [shearSum, sumList, ← List.sum_eq_foldl, List.sum_ofFn]

/-- The entries of a matrix in the order in which Julia stores and sums them, column by column -/
def entriesOf {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) (k : Fin (n * n)) : ℝ :=
  A (finProdFinEquiv.symm k).2 (finProdFinEquiv.symm k).1

/-- The documented tuple `(xx, yy, xy)` of a symmetric tensor -/
def voigt2 (A : Matrix (Fin 2) (Fin 2) ℝ) : Fin 3 → ℝ := ![A 0 0, A 1 1, A 0 1]

/-- The documented tuple `(xx, yy, zz, yz, xz, xy)` of a symmetric tensor -/
def voigt3 (A : Matrix (Fin 3) (Fin 3) ℝ) : Fin 6 → ℝ :=
  ![A 0 0, A 1 1, A 2 2, A 1 2, A 0 2, A 0 1]

/-- "``H_s = Χ τ_ij (ε_ij - ε^el_ij)``" with "the full deviatoric stress tensor [4 components in 2D;
9 in 3D]", symmetric or not. A call without `ε_el` is one with `ε_el = 0`. Julia throws for `n = 0`,
a tensor without components. -/
theorem shear_full {n : ℕ} (_hn : 0 < n) (X : ℝ) (τ ε : Matrix (Fin n) (Fin n) ℝ)
    (e : Option (Matrix (Fin n) (Fin n) ℝ)) :
    shearHeating X (shearSum (entriesOf τ) (entriesOf ε) (e.map entriesOf)) =
      X * ∑ i, ∑ j, τ i j * (ε i j - e.getD 0 i j) := by
  have h : ∀ k, (e.map entriesOf).getD 0 k = entriesOf (e.getD 0) k := by
    cases e <;> intro k <;> rfl
  rw [shearHeating, shearSum_eq, Finset.sum_comm, ← Fintype.sum_prod_type',
    ← finProdFinEquiv.symm.sum_comp]
  simp only [h, entriesOf]

/-- "A symmetric tensor can also be given in Voigt notation, as the tuple `(xx, yy, xy)` in 2D [...]
each shear component then counts twice": the result is the full contraction. -/
theorem shear_voigt2 (X : ℝ) (τ ε : Matrix (Fin 2) (Fin 2) ℝ)
    (e : Option (Matrix (Fin 2) (Fin 2) ℝ)) (hτ : τ.IsSymm) (hε : ε.IsSymm)
    (he : (e.getD 0).IsSymm) :
    shearHeating X (shearVoigt2 (voigt2 τ) (voigt2 ε) (e.map voigt2)) =
      X * ∑ i, ∑ j, τ i j * (ε i j - e.getD 0 i j) := by
  have h1 := hτ.apply 0 1
  have h2 := hε.apply 0 1
  have h3 := he.apply 0 1
  rw [shearHeating, shearVoigt2, shearSum_eq]
  cases e <;> simp only [Option.map_none, Option.map_some, Option.getD_none, Option.getD_some,
    Fin.sum_univ_four, Fin.sum_univ_two, expand2, voigt2, Pi.zero_apply, Matrix.zero_apply,
    Matrix.cons_val, h1, h2] at h3 ⊢
  · ring
  · rw [h3]; ring

/-- "[...] or `(xx, yy, zz, yz, xz, xy)` in 3D; each shear component then counts twice": the result
is the full contraction. -/
theorem shear_voigt3 (X : ℝ) (τ ε : Matrix (Fin 3) (Fin 3) ℝ)
    (e : Option (Matrix (Fin 3) (Fin 3) ℝ)) (hτ : τ.IsSymm) (hε : ε.IsSymm)
    (he : (e.getD 0).IsSymm) :
    shearHeating X (shearVoigt3 (voigt3 τ) (voigt3 ε) (e.map voigt3)) =
      X * ∑ i, ∑ j, τ i j * (ε i j - e.getD 0 i j) := by
  have h1 := hτ.apply
  have h2 := hε.apply
  have h3 := he.apply
  rw [shearHeating, shearVoigt3, shearSum_eq]
  cases e <;> simp only [Option.map_none, Option.map_some, Option.getD_none, Option.getD_some,
    Fin.sum_univ_castSucc (n := 8), Fin.sum_univ_eight, Fin.sum_univ_three, expand3, voigt3,
    Pi.zero_apply, Matrix.zero_apply, h1 0 1, h1 0 2, h1 1 2, h2 0 1, h2 0 2, h2 1 2] at h3 ⊢
  · congr 1; simp [Fin.castSucc, Fin.last]; ring
  · rw [h3 0 1, h3 0 2, h3 1 2]; congr 1; simp [Fin.castSucc, Fin.last]; ring

/-- "``Χ``: The efficiency of shear heating (between 0-1)": for a viscous stress
`τ = 2 η (ε - ε_el)` in Voigt notation, heating is the fraction `Χ` of the dissipation `4 η ε_II²`
of the inelastic strain rate, where `ε_II² = ε_ij ε_ij / 2`. It is never negative and never exceeds
the dissipation. -/
theorem shear_viscous (X η : ℝ) (ε e : Matrix (Fin 3) (Fin 3) ℝ) (hX : 0 ≤ X ∧ X ≤ 1)
    (hη : 0 ≤ η) (hε : ε.IsSymm) (he : e.IsSymm) :
    shearHeating X (shearVoigt3 (voigt3 ((2 * η) • (ε - e))) (voigt3 ε) (some (voigt3 e))) =
        X * (4 * η * ((∑ i, ∑ j, (ε i j - e i j) ^ 2) / 2)) ∧
      shearHeating X (shearVoigt3 (voigt3 ((2 * η) • (ε - e))) (voigt3 ε) (some (voigt3 e))) ∈
        Set.Icc 0 (4 * η * ((∑ i, ∑ j, (ε i j - e i j) ^ 2) / 2)) := by
  have h := shear_voigt3 X ((2 * η) • (ε - e)) ε (some e) ((hε.sub he).smul _) hε he
  have h' : ∑ i, ∑ j, ((2 * η) • (ε - e)) i j * (ε i j - (some e).getD 0 i j) =
      4 * η * ((∑ i, ∑ j, (ε i j - e i j) ^ 2) / 2) := by
    rw [show ∀ S : ℝ, 4 * η * (S / 2) = 2 * η * S by intro S; ring, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul, Option.getD_some]
    ring
  rw [h', Option.map_some] at h
  rw [h]
  have h0 : 0 ≤ 4 * η * ((∑ i, ∑ j, (ε i j - e i j) ^ 2) / 2) := by positivity
  exact ⟨rfl, mul_nonneg hX.1 h0, mul_le_of_le_one_left h0 hX.2⟩

/-! ### The hypotheses can hold -/

theorem radioactive_decay_witness : ∃ _H0 hr _z0 _z : ℝ, 0 < hr :=
  ⟨1e-6, 10000, 0, 0, by norm_num⟩

theorem radioactive_strictAnti_witness : ∃ H0 hr _z0 : ℝ, 0 < H0 ∧ 0 < hr :=
  ⟨1e-6, 10000, 0, by norm_num, by norm_num⟩

theorem radioactive_integral_witness : ∃ _H0 hr _z0 _z : ℝ, 0 < hr :=
  ⟨1e-6, 10000, 0, 0, by norm_num⟩

theorem radioactive_homogeneous_witness : ∃ _H0 hr _z0 _z L Q : ℝ, 0 < hr ∧ 0 < L ∧ 0 < Q :=
  ⟨1e-6, 10000, 0, 0, 1000, 1e-6, by norm_num, by norm_num, by norm_num⟩

theorem shear_full_witness : ∃ n : ℕ, 0 < n := ⟨3, by norm_num⟩

theorem shear_voigt2_witness : ∃ (_X : ℝ) (τ ε : Matrix (Fin 2) (Fin 2) ℝ)
    (e : Option (Matrix (Fin 2) (Fin 2) ℝ)), τ.IsSymm ∧ ε.IsSymm ∧ (e.getD 0).IsSymm :=
  ⟨1, 1, 1, some 1, isSymm_one, isSymm_one, isSymm_one⟩

theorem shear_voigt3_witness : ∃ (_X : ℝ) (τ ε : Matrix (Fin 3) (Fin 3) ℝ)
    (e : Option (Matrix (Fin 3) (Fin 3) ℝ)), τ.IsSymm ∧ ε.IsSymm ∧ (e.getD 0).IsSymm :=
  ⟨1, 1, 1, some 1, isSymm_one, isSymm_one, isSymm_one⟩

theorem shear_viscous_witness : ∃ (X η : ℝ) (ε e : Matrix (Fin 3) (Fin 3) ℝ),
    (0 ≤ X ∧ X ≤ 1) ∧ 0 ≤ η ∧ ε.IsSymm ∧ e.IsSymm :=
  ⟨1, 1, 1, 0, by norm_num, by norm_num, isSymm_one, isSymm_zero⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``radioactive_decay, id := "heating-radioactive-decay" },
  { thm := ``radioactive_strictAnti, id := "heating-radioactive-decreasing" },
  { thm := ``radioactive_integral, id := "heating-radioactive-integral" },
  { thm := ``radioactive_homogeneous, id := "heating-radioactive-homogeneous" },
  { thm := ``shear_full, id := "heating-shear-full-tensor" },
  { thm := ``shear_voigt2, id := "heating-shear-voigt-2d" },
  { thm := ``shear_voigt3, id := "heating-shear-voigt-3d" },
  { thm := ``shear_viscous, id := "heating-shear-viscous-dissipation" }]

end GeoParamsSpec.Heating

end
