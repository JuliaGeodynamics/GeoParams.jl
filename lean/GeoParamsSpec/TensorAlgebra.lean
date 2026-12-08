module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.LinearAlgebra.Matrix.Notation
public import Mathlib.LinearAlgebra.Matrix.Trace

/-!
# Tensor algebra

Specification of `src/TensorAlgebra/TensorAlgebra.jl`. 2D tensors are in Voigt
order `(xx, yy, xy)` with plane-strain `zz = -xx - yy`; 3D tensors are in
Voigt order `(xx, yy, zz, yz, xz, xy)`.
-/

@[expose] public section

namespace GeoParamsSpec.TensorAlgebra

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- `doubledot(A::NTuple{3}, B::NTuple{3})` -/
def doubledot2 (axx ayy axy bxx byy bxy : α) : α :=
  let azz := -axx - ayy
  let bzz := -bxx - byy
  (axx * bxx + ayy * byy + azz * bzz) + 2 * (axy * bxy)

/-- `doubledot(A::NTuple{6}, B::NTuple{6})` -/
def doubledot3 (a₁ a₂ a₃ a₄ a₅ a₆ b₁ b₂ b₃ b₄ b₅ b₆ : α) : α :=
  (a₁ * b₁ + a₂ * b₂ + a₃ * b₃) + 2 * (a₄ * b₄ + a₅ * b₅ + a₆ * b₆)

/-- `second_invariant(A::NTuple{3})` -/
def secondInvariantVoigt2 (xx yy xy : α) : α :=
  sqrt (doubledot2 xx yy xy xx yy xy / 2)

/-- `second_invariant(A::NTuple{6})` -/
def secondInvariantVoigt3 (xx yy zz yz xz xy : α) : α :=
  sqrt (doubledot3 xx yy zz yz xz xy xx yy zz yz xz xy / 2)

/-- `second_invariant(xx, yy, xy)` -/
def secondInvariant2 (xx yy xy : α) : α :=
  sqrt ((xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + xy * xy)

/-- `second_invariant(xx, yy, zz, yz, xz, xy)` -/
def secondInvariant3 (xx yy zz yz xz xy : α) : α :=
  sqrt ((xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz)

/-- `average_pow2(x::NTuple{4})` -/
def averagePow2 (a b c d : α) : α :=
  (a * a + b * b + c * c + d * d) / 4

/-- `second_invariant_staggered(Aii::NTuple{2}, Axy::NTuple{4})` -/
def secondInvariantStaggered2 (xx yy xy₁ xy₂ xy₃ xy₄ : α) : α :=
  sqrt ((xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + averagePow2 xy₁ xy₂ xy₃ xy₄)

/-- `second_invariant_staggered(Aii::NTuple{3}, Ayz::NTuple{4}, Axz::NTuple{4}, Axy::NTuple{4})` -/
def secondInvariantStaggered3 (xx yy zz : α) (yz xz xy : α × α × α × α) : α :=
  sqrt ((xx * xx + yy * yy + zz * zz) / 2 +
    averagePow2 yz.1 yz.2.1 yz.2.2.1 yz.2.2.2 +
    averagePow2 xz.1 xz.2.1 xz.2.2.1 xz.2.2.2 +
    averagePow2 xy.1 xy.2.1 xy.2.2.1 xy.2.2.2)

/-- `second_invariant_staggered(Axx::NTuple{4}, Ayy::NTuple{4}, Axy::Number)` -/
def secondInvariantStaggeredDiag2 (xx yy : α × α × α × α) (xy : α) : α :=
  let zz : α × α × α × α :=
    (-xx.1 - yy.1, -xx.2.1 - yy.2.1, -xx.2.2.1 - yy.2.2.1, -xx.2.2.2 - yy.2.2.2)
  sqrt ((averagePow2 xx.1 xx.2.1 xx.2.2.1 xx.2.2.2 + averagePow2 yy.1 yy.2.1 yy.2.2.1 yy.2.2.2 +
    averagePow2 zz.1 zz.2.1 zz.2.2.1 zz.2.2.2) / 2 + xy * xy)

/-- `second_invariant_staggered(Axx::NTuple{4}, Ayy::NTuple{4}, Azz::NTuple{4}, Aij::NTuple{3})` -/
def secondInvariantStaggeredDiag3 (xx yy zz : α × α × α × α) (yz xz xy : α) : α :=
  sqrt ((averagePow2 xx.1 xx.2.1 xx.2.2.1 xx.2.2.2 + averagePow2 yy.1 yy.2.1 yy.2.2.1 yy.2.2.2 +
    averagePow2 zz.1 zz.2.1 zz.2.2.1 zz.2.2.2) / 2 + yz * yz + xz * xz + xy * xy)

/-- `tensor_rotation(τ, s, c)`: `R τ Rᵀ` with `R = [c -s; s c]`. -/
def tensorRotation (xx yy xy s c : α) : α × α × α :=
  let s2 := s * s
  let c2 := c * c
  let sc2 := 2 * c * s
  (c2 * xx + s2 * yy - sc2 * xy, s2 * xx + c2 * yy + sc2 * xy, (c2 - s2) * xy + c * s * (xx - yy))

/-- `rotate_elastic_stress2D(ω, τ, dt)` -/
def rotateElasticStress2D (ω xx yy xy dt : α) : α × α × α :=
  let θ := ω * dt
  tensorRotation xx yy xy (sin θ) (cos θ)

/-- `rodrigues_euler(θ, n)` with `s, c = sincos(θ)`, as a function of row and column. -/
def rodriguesSC (s c n₁ n₂ n₃ : α) : Fin 3 → Fin 3 → α :=
  let n : Fin 3 → α := ![n₁, n₂, n₃]
  let r₁ : Fin 3 → Fin 3 → α :=
    ![![c, -(s * n₃), s * n₂], ![s * n₃, c, -(s * n₁)], ![-(s * n₂), s * n₁, c]]
  fun i j => r₁ i j + (1 - c) * (n i * n j)

/-- `voigt2tensor(A::NTuple{6})` -/
def voigt2tensor3 (xx yy zz yz xz xy : α) : Fin 3 → Fin 3 → α :=
  ![![xx, xy, xz], ![xy, yy, yz], ![xz, yz, zz]]

/-- 3×3 matrix product. -/
def mul3 (A B : Fin 3 → Fin 3 → α) : Fin 3 → Fin 3 → α :=
  fun i j => A i 0 * B 0 j + A i 1 * B 1 j + A i 2 * B 2 j

/-- `rotate_elastic_stress3D(ω, τ, dt)`, returning Voigt order. -/
def rotateElasticStress3D (ω₁ ω₂ ω₃ xx yy zz yz xz xy dt : α) : α × α × α × α × α × α :=
  let ω := sqrt (ω₁ * ω₁ + ω₂ * ω₂ + ω₃ * ω₃)
  if isZero ω then (xx, yy, zz, yz, xz, xy) else
  let θ := dt * ω / 2
  let R := rodriguesSC (sin θ) (cos θ) (ω⁻¹ * ω₁) (ω⁻¹ * ω₂) (ω⁻¹ * ω₃)
  let τ := mul3 R (mul3 (voigt2tensor3 xx yy zz yz xz xy) (fun i j => R j i))
  (τ 0 0, τ 1 1, τ 2 2, τ 1 2, τ 0 2, τ 0 1)

end Generic

/-! ## Theorems over ℝ -/

section Real

open Matrix

variable (xx yy zz yz xz xy : ℝ)

/-- The Voigt-tuple and component forms of the 2D second invariant agree. -/
theorem secondInvariantVoigt2_eq : secondInvariantVoigt2 xx yy xy = secondInvariant2 xx yy xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [doubledot2]; ring

/-- The Voigt-tuple and component forms of the 3D second invariant agree. -/
theorem secondInvariantVoigt3_eq :
    secondInvariantVoigt3 xx yy zz yz xz xy = secondInvariant3 xx yy zz yz xz xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [doubledot3]; ring

theorem secondInvariant2_nonneg : 0 ≤ secondInvariant2 xx yy xy := Real.sqrt_nonneg _

theorem secondInvariant2_eq_zero :
    secondInvariant2 xx yy xy = 0 ↔ xx = 0 ∧ yy = 0 ∧ xy = 0 := by
  change Real.sqrt _ = 0 ↔ _
  rw [Real.sqrt_eq_zero']
  constructor
  · intro h
    have hx : xx = 0 := by nlinarith [sq_nonneg xx, sq_nonneg yy, sq_nonneg (xx + yy), sq_nonneg xy]
    have hy : yy = 0 := by nlinarith [sq_nonneg xx, sq_nonneg yy, sq_nonneg (xx + yy), sq_nonneg xy]
    subst hx hy
    exact ⟨rfl, rfl, by nlinarith [sq_nonneg xy]⟩
  · rintro ⟨rfl, rfl, rfl⟩; norm_num

theorem secondInvariant3_eq_zero :
    secondInvariant3 xx yy zz yz xz xy = 0 ↔
      xx = 0 ∧ yy = 0 ∧ zz = 0 ∧ yz = 0 ∧ xz = 0 ∧ xy = 0 := by
  change Real.sqrt _ = 0 ↔ _
  rw [Real.sqrt_eq_zero']
  constructor
  · intro h
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
      nlinarith [sq_nonneg xx, sq_nonneg yy, sq_nonneg zz, sq_nonneg yz, sq_nonneg xz,
        sq_nonneg xy]
  · rintro ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩; norm_num

/-! Staggered forms reduce to the collocated invariant when the averaged
components are uniform over the four neighbors. -/

theorem secondInvariantStaggered2_const :
    secondInvariantStaggered2 xx yy xy xy xy xy = secondInvariant2 xx yy xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [averagePow2]; ring

theorem secondInvariantStaggered3_const :
    secondInvariantStaggered3 xx yy zz (yz, yz, yz, yz) (xz, xz, xz, xz) (xy, xy, xy, xy) =
      secondInvariant3 xx yy zz yz xz xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [averagePow2]; ring

theorem secondInvariantStaggeredDiag2_const :
    secondInvariantStaggeredDiag2 (xx, xx, xx, xx) (yy, yy, yy, yy) xy =
      secondInvariant2 xx yy xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [averagePow2]; ring

theorem secondInvariantStaggeredDiag3_const :
    secondInvariantStaggeredDiag3 (xx, xx, xx, xx) (yy, yy, yy, yy) (zz, zz, zz, zz) yz xz xy =
      secondInvariant3 xx yy zz yz xz xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [averagePow2]; ring

/-! ### 2D rotation -/

variable {xx yy xy} {s c : ℝ}

theorem tensorRotation_trace (h : s * s + c * c = 1) :
    (tensorRotation xx yy xy s c).1 + (tensorRotation xx yy xy s c).2.1 = xx + yy := by
  simp only [tensorRotation]
  linear_combination (xx + yy) * h

/-- `tensor_rotation` preserves the second invariant. -/
theorem tensorRotation_secondInvariant (h : s * s + c * c = 1) :
    secondInvariant2 (tensorRotation xx yy xy s c).1 (tensorRotation xx yy xy s c).2.1
      (tensorRotation xx yy xy s c).2.2 = secondInvariant2 xx yy xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1
  simp only [tensorRotation]
  linear_combination
    ((xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + xy * xy) * (s * s + c * c + 1) * h

/-- `rotate_elastic_stress2D` preserves the second invariant. -/
theorem rotateElasticStress2D_secondInvariant (ω dt : ℝ) :
    let r := rotateElasticStress2D ω xx yy xy dt
    secondInvariant2 r.1 r.2.1 r.2.2 = secondInvariant2 xx yy xy := by
  have h : Real.sin (ω * dt) * Real.sin (ω * dt) + Real.cos (ω * dt) * Real.cos (ω * dt) = 1 := by
    nlinarith [Real.sin_sq_add_cos_sq (ω * dt)]
  exact tensorRotation_secondInvariant h

/-! ### 3D rotation -/

/-- Entries of `Rᵀ R` for the Rodrigues matrix, before using `s² + c² = 1`
or `|n| = 1`. -/
theorem rodriguesSC_gram (s c n₁ n₂ n₃ : ℝ) (i j : Fin 3) :
    ∑ k, rodriguesSC s c n₁ n₂ n₃ k i * rodriguesSC s c n₁ n₂ n₃ k j =
      (if i = j then c * c + s * s * (n₁ * n₁ + n₂ * n₂ + n₃ * n₃) else 0) +
        ![n₁, n₂, n₃] i * ![n₁, n₂, n₃] j *
          (-(s * s) + 2 * c - 2 * c * c + (1 - c) * (1 - c) * (n₁ * n₁ + n₂ * n₂ + n₃ * n₃)) := by
  fin_cases i <;> fin_cases j <;> simp [rodriguesSC, Fin.sum_univ_three] <;> ring

/-- `rodrigues_euler` is orthogonal for a unit axis. -/
theorem rodriguesSC_orthogonal {s c n₁ n₂ n₃ : ℝ} (h : s * s + c * c = 1)
    (hn : n₁ * n₁ + n₂ * n₂ + n₃ * n₃ = 1) :
    (Matrix.of (rodriguesSC s c n₁ n₂ n₃))ᵀ * Matrix.of (rodriguesSC s c n₁ n₂ n₃) = 1 := by
  ext i j
  rw [Matrix.mul_apply]
  simp only [Matrix.transpose_apply, Matrix.of_apply, rodriguesSC_gram, hn, Matrix.one_apply]
  have hK : -(s * s) + 2 * c - 2 * c * c + (1 - c) * (1 - c) * 1 = 0 := by
    linear_combination -h
  have hD : c * c + s * s * 1 = 1 := by linear_combination h
  rw [hK, hD]; simp

theorem mul3_eq (A B : Fin 3 → Fin 3 → ℝ) :
    mul3 A B = Matrix.of A * Matrix.of B := by
  funext i j; simp [mul3, Matrix.mul_apply, Fin.sum_univ_three]

/-- An orthogonal congruence preserves `tr(M Mᵀ) = ∑ Mᵢⱼ²`. -/
theorem trace_congr_orthogonal {R M : Matrix (Fin 3) (Fin 3) ℝ} (hR : Rᵀ * R = 1) :
    Matrix.trace (R * M * Rᵀ * (R * M * Rᵀ)ᵀ) = Matrix.trace (M * Mᵀ) := by
  have : R * M * Rᵀ * (R * M * Rᵀ)ᵀ = R * (M * Mᵀ) * Rᵀ := by
    simp only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Rᵀ R, hR, Matrix.one_mul]
  rw [this, Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc, hR, Matrix.mul_one]

/-- `second_invariant` of a symmetric tensor's Voigt form is `√(½ ∑ Mᵢⱼ²)`. -/
theorem secondInvariantVoigt3_of_symm (M : Matrix (Fin 3) (Fin 3) ℝ) (hM : Mᵀ = M) :
    secondInvariantVoigt3 (M 0 0) (M 1 1) (M 2 2) (M 1 2) (M 0 2) (M 0 1) =
      Real.sqrt (Matrix.trace (M * Mᵀ) / 2) := by
  have h10 : M 1 0 = M 0 1 := congrFun (congrFun hM 0) 1
  have h20 : M 2 0 = M 0 2 := congrFun (congrFun hM 0) 2
  have h21 : M 2 1 = M 1 2 := congrFun (congrFun hM 1) 2
  change Real.sqrt _ = _
  congr 1
  simp only [doubledot3, Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.transpose_apply,
    Fin.sum_univ_three, h10, h20, h21]
  ring

/-- `rotate_elastic_stress3D` preserves the second invariant. -/
theorem rotateElasticStress3D_secondInvariant (ω₁ ω₂ ω₃ xx yy zz yz xz xy dt : ℝ) :
    let r := rotateElasticStress3D ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
    secondInvariantVoigt3 r.1 r.2.1 r.2.2.1 r.2.2.2.1 r.2.2.2.2.1 r.2.2.2.2.2 =
      secondInvariantVoigt3 xx yy zz yz xz xy := by
  intro r
  simp only [r, rotateElasticStress3D, Scalar.sqrt_real, Scalar.sin_real, Scalar.cos_real,
    Scalar.isZero_real]
  set w := ω₁ * ω₁ + ω₂ * ω₂ + ω₃ * ω₃ with hw
  split_ifs with h0
  · rfl
  have hω : Real.sqrt w ≠ 0 := by simpa using h0
  have hn : (Real.sqrt w)⁻¹ * ω₁ * ((Real.sqrt w)⁻¹ * ω₁) + (Real.sqrt w)⁻¹ * ω₂ *
      ((Real.sqrt w)⁻¹ * ω₂) + (Real.sqrt w)⁻¹ * ω₃ * ((Real.sqrt w)⁻¹ * ω₃) = 1 := by
    have hw0 : 0 ≤ w :=
      add_nonneg (add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)) (mul_self_nonneg _)
    have hsq := Real.sq_sqrt hw0
    field_simp
    linear_combination -hsq
  set θ := dt * Real.sqrt w / 2
  have hsc : Real.sin θ * Real.sin θ + Real.cos θ * Real.cos θ = 1 := by
    nlinarith [Real.sin_sq_add_cos_sq θ]
  set Rf := rodriguesSC (Real.sin θ) (Real.cos θ) ((Real.sqrt w)⁻¹ * ω₁)
    ((Real.sqrt w)⁻¹ * ω₂) ((Real.sqrt w)⁻¹ * ω₃)
  set Mf := voigt2tensor3 xx yy zz yz xz xy
  have hR : (Matrix.of Rf)ᵀ * Matrix.of Rf = 1 := rodriguesSC_orthogonal hsc hn
  have hM : (Matrix.of Mf)ᵀ = Matrix.of Mf := by
    ext i j; fin_cases i <;> fin_cases j <;> rfl
  have key : mul3 Rf (mul3 Mf (fun i j => Rf j i)) =
      Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ := by
    rw [mul3_eq, mul3_eq, Matrix.mul_assoc]; rfl
  have hsym : (Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ)ᵀ =
      Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ := by
    simp only [Matrix.transpose_mul, Matrix.transpose_transpose, hM, Matrix.mul_assoc]
  have lhs := secondInvariantVoigt3_of_symm _ hsym
  have rhs := secondInvariantVoigt3_of_symm _ hM
  rw [trace_congr_orthogonal hR] at lhs
  rw [key]
  exact lhs.trans rhs.symm

set_option linter.flexible false in
/-- A Rodrigues rotation about `±z` acts on the xy block as `tensor_rotation`. -/
theorem rodriguesSC_planar {s c n : ℝ} (hn : n * n = 1) (xx yy zz xy : ℝ) :
    let Rf := rodriguesSC s c 0 0 n
    let τ := mul3 Rf (mul3 (voigt2tensor3 xx yy zz 0 0 xy) fun i j => Rf j i)
    (τ 0 0, τ 1 1, τ 2 2, τ 1 2, τ 0 2, τ 0 1) =
      let r := tensorRotation xx yy xy (s * n) c
      (r.1, r.2.1, zz, 0, 0, r.2.2) := by
  rcases mul_self_eq_one_iff.mp hn with rfl | rfl <;>
    simp [mul3, rodriguesSC, voigt2tensor3, tensorRotation] <;>
    (repeat' constructor) <;> ring

/-- `rotate_elastic_stress3D` with vorticity `(0, 0, 2ω)` agrees with
`rotate_elastic_stress2D` with vorticity `ω` and leaves `zz` unchanged. -/
theorem rotateElasticStress3D_planar (ω xx yy zz xy dt : ℝ) :
    rotateElasticStress3D 0 0 (2 * ω) xx yy zz 0 0 xy dt =
      let r := rotateElasticStress2D ω xx yy xy dt
      (r.1, r.2.1, zz, 0, 0, r.2.2) := by
  have hw : Real.sqrt (0 * 0 + 0 * 0 + 2 * ω * (2 * ω)) = 2 * |ω| := by
    rw [show 0 * 0 + 0 * 0 + 2 * ω * (2 * ω) = (2 * |ω|) * (2 * |ω|) by
      nlinarith [abs_mul_abs_self ω]]
    exact Real.sqrt_mul_self (by positivity)
  simp only [rotateElasticStress3D, rotateElasticStress2D, Scalar.sqrt_real, Scalar.sin_real,
    Scalar.cos_real, Scalar.isZero_real, hw]
  rcases eq_or_ne ω 0 with rfl | h0
  · simp [tensorRotation]
  have ha : 2 * |ω| ≠ 0 := by positivity
  simp only [ha, decide_false, Bool.false_eq_true, ↓reduceIte]
  have hθ : dt * (2 * |ω|) / 2 = dt * |ω| := by ring
  simp only [mul_zero, hθ]
  have hn : (2 * |ω|)⁻¹ * (2 * ω) * ((2 * |ω|)⁻¹ * (2 * ω)) = 1 := by
    field_simp; nlinarith [abs_mul_abs_self ω]
  rw [rodriguesSC_planar hn]
  have hs : Real.sin (dt * |ω|) * ((2 * |ω|)⁻¹ * (2 * ω)) = Real.sin (ω * dt) := by
    rcases lt_or_gt_of_ne h0 with h | h
    · rw [abs_of_neg h, show dt * -ω = -(ω * dt) by ring, Real.sin_neg]
      field_simp
    · rw [abs_of_pos h, mul_comm dt]; field_simp
  have hc : Real.cos (dt * |ω|) = Real.cos (ω * dt) := by
    rcases lt_or_gt_of_ne h0 with h | h
    · rw [abs_of_neg h, show dt * -ω = -(ω * dt) by ring, Real.cos_neg]
    · rw [abs_of_pos h, mul_comm dt]
  rw [hs, hc]

end Real

end GeoParamsSpec.TensorAlgebra

end
