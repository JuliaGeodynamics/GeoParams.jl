module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.LinearAlgebra.Matrix.Notation
public import Mathlib.LinearAlgebra.Matrix.Trace

/-!
# Tensor algebra

Specification of `src/TensorAlgebra/TensorAlgebra.jl`. 2D tensors are in Voigt
order `(xx, yy, xy)` with plane-strain `zz = -xx - yy`; 3D tensors are in
Voigt order `(xx, yy, zz, yz, xz, xy)`.

`second_invariant` is documented as "the second invariant √(½ Aᵢⱼ Aᵢⱼ) of a deviatoric tensor `A`",
given "as an `NTuple` [...] or by its independent components (Voigt order)".
`rotate_elastic_stress` "applies the Jaumann co-rotation to the elastic stress tensor `τ` (in Voigt
notation) over a time step `dt`, given the vorticity `ω`".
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

/-- "The tensor may be given as an `NTuple` [...] or by its independent components": both 2D forms,
which the code evaluates with different formulas, agree. -/
theorem secondInvariantVoigt2_eq : secondInvariantVoigt2 xx yy xy = secondInvariant2 xx yy xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [doubledot2]; ring

/-- Both 3D forms of `second_invariant`, as a tuple and as components, agree. -/
theorem secondInvariantVoigt3_eq :
    secondInvariantVoigt3 xx yy zz yz xz xy = secondInvariant3 xx yy zz yz xz xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; simp only [doubledot3]; ring

/-- The 2D second invariant is the 3D one in plane strain, `zz = -xx - yy` and `yz = xz = 0`. -/
theorem secondInvariant2_eq_planar :
    secondInvariant2 xx yy xy = secondInvariant3 xx yy (-xx - yy) 0 0 xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1; ring

/-- Invariant: the 2D second invariant vanishes only for zero stress. -/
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

/-- Invariant: the 3D second invariant vanishes only for zero stress. -/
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

/-! `second_invariant_staggered` takes some components at the four points around the vertex where
the others are given. It averages their squares: its square is the mean of the squared collocated
invariants of the four neighbors. For four equal values it is the collocated invariant. -/

private theorem secondInvariant2_sq (xx yy xy : ℝ) :
    secondInvariant2 xx yy xy ^ 2 =
      (xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + xy * xy :=
  Real.sq_sqrt (by nlinarith [sq_nonneg xx, sq_nonneg yy, sq_nonneg (xx + yy), sq_nonneg xy])

private theorem secondInvariant3_sq (xx yy zz yz xz xy : ℝ) :
    secondInvariant3 xx yy zz yz xz xy ^ 2 =
      (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz :=
  Real.sq_sqrt (by
    nlinarith [sq_nonneg xx, sq_nonneg yy, sq_nonneg zz, sq_nonneg yz, sq_nonneg xz,
      sq_nonneg xy])

/-- A nonnegative root whose radicand is the mean of four squares. -/
private theorem sqrt_eq_rms {q a b c d : ℝ} (h : q = (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) / 4) :
    Real.sqrt q ^ 2 = (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) / 4 := by
  rw [← h]; exact Real.sq_sqrt (h ▸ by positivity)

/-- 2D, "when its off-diagonal components need to be mapped". -/
theorem secondInvariantStaggered2_rms (xx yy a b c d : ℝ) :
    secondInvariantStaggered2 xx yy a b c d ^ 2 =
      (secondInvariant2 xx yy a ^ 2 + secondInvariant2 xx yy b ^ 2 +
        secondInvariant2 xx yy c ^ 2 + secondInvariant2 xx yy d ^ 2) / 4 := by
  refine sqrt_eq_rms ?_
  simp only [secondInvariant2_sq, averagePow2]; ring

/-- 3D, "when its off-diagonal components need to be mapped". -/
theorem secondInvariantStaggered3_rms (xx yy zz : ℝ) (yz xz xy : ℝ × ℝ × ℝ × ℝ) :
    secondInvariantStaggered3 xx yy zz yz xz xy ^ 2 =
      (secondInvariant3 xx yy zz yz.1 xz.1 xy.1 ^ 2 +
        secondInvariant3 xx yy zz yz.2.1 xz.2.1 xy.2.1 ^ 2 +
        secondInvariant3 xx yy zz yz.2.2.1 xz.2.2.1 xy.2.2.1 ^ 2 +
        secondInvariant3 xx yy zz yz.2.2.2 xz.2.2.2 xy.2.2.2 ^ 2) / 4 := by
  refine sqrt_eq_rms ?_
  simp only [secondInvariant3_sq, averagePow2]; ring

/-- 2D, "when its diagonal components need to be mapped". -/
theorem secondInvariantStaggeredDiag2_rms (xx yy : ℝ × ℝ × ℝ × ℝ) (xy : ℝ) :
    secondInvariantStaggeredDiag2 xx yy xy ^ 2 =
      (secondInvariant2 xx.1 yy.1 xy ^ 2 + secondInvariant2 xx.2.1 yy.2.1 xy ^ 2 +
        secondInvariant2 xx.2.2.1 yy.2.2.1 xy ^ 2 +
        secondInvariant2 xx.2.2.2 yy.2.2.2 xy ^ 2) / 4 := by
  refine sqrt_eq_rms ?_
  simp only [secondInvariant2_sq, averagePow2]; ring

/-- 3D, "when its diagonal components need to be mapped". -/
theorem secondInvariantStaggeredDiag3_rms (xx yy zz : ℝ × ℝ × ℝ × ℝ) (yz xz xy : ℝ) :
    secondInvariantStaggeredDiag3 xx yy zz yz xz xy ^ 2 =
      (secondInvariant3 xx.1 yy.1 zz.1 yz xz xy ^ 2 +
        secondInvariant3 xx.2.1 yy.2.1 zz.2.1 yz xz xy ^ 2 +
        secondInvariant3 xx.2.2.1 yy.2.2.1 zz.2.2.1 yz xz xy ^ 2 +
        secondInvariant3 xx.2.2.2 yy.2.2.2 zz.2.2.2 yz xz xy ^ 2) / 4 := by
  refine sqrt_eq_rms ?_
  simp only [secondInvariant3_sq, averagePow2]; ring

/-! ### 2D rotation -/

variable {xx yy xy} {s c : ℝ}

private theorem tensorRotation_trace (h : s * s + c * c = 1) :
    (tensorRotation xx yy xy s c).1 + (tensorRotation xx yy xy s c).2.1 = xx + yy := by
  simp only [tensorRotation]
  linear_combination (xx + yy) * h

/-- `tensor_rotation` preserves the second invariant. -/
private theorem tensorRotation_secondInvariant (h : s * s + c * c = 1) :
    secondInvariant2 (tensorRotation xx yy xy s c).1 (tensorRotation xx yy xy s c).2.1
      (tensorRotation xx yy xy s c).2.2 = secondInvariant2 xx yy xy := by
  change Real.sqrt _ = Real.sqrt _
  congr 1
  simp only [tensorRotation]
  linear_combination
    ((xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + xy * xy) * (s * s + c * c + 1) * h

/-- "Bi-dimensional rotation of the elastic stress [...] and ω = 1/2(duy/dx - dux/dy)": the result
is `R τ Rᵀ` with `R` the counterclockwise rotation by the angle `ω dt`. -/
theorem rotateElasticStress2D_eq_congr (ω xx yy xy dt : ℝ) :
    let r := rotateElasticStress2D ω xx yy xy dt
    let R := !![Real.cos (ω * dt), -Real.sin (ω * dt); Real.sin (ω * dt), Real.cos (ω * dt)]
    !![r.1, r.2.2; r.2.2, r.2.1] = R * !![xx, xy; xy, yy] * Rᵀ := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [rotateElasticStress2D, tensorRotation, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

/-- Invariant: a rotation preserves the sum of the diagonal components, so that in plane strain
`zz = -xx - yy` does not change either. -/
theorem rotateElasticStress2D_trace (ω xx yy xy dt : ℝ) :
    let r := rotateElasticStress2D ω xx yy xy dt
    r.1 + r.2.1 = xx + yy := by
  have h : Real.sin (ω * dt) * Real.sin (ω * dt) + Real.cos (ω * dt) * Real.cos (ω * dt) = 1 := by
    nlinarith [Real.sin_sq_add_cos_sq (ω * dt)]
  exact tensorRotation_trace h

/-- Invariant: a rotation preserves the second invariant. -/
theorem rotateElasticStress2D_secondInvariant (ω dt : ℝ) :
    let r := rotateElasticStress2D ω xx yy xy dt
    secondInvariant2 r.1 r.2.1 r.2.2 = secondInvariant2 xx yy xy := by
  have h : Real.sin (ω * dt) * Real.sin (ω * dt) + Real.cos (ω * dt) * Real.cos (ω * dt) = 1 := by
    nlinarith [Real.sin_sq_add_cos_sq (ω * dt)]
  exact tensorRotation_secondInvariant h

/-! ### 3D rotation -/

/-- Entries of `Rᵀ R` for the Rodrigues matrix, before using `s² + c² = 1`
or `|n| = 1`. -/
private theorem rodriguesSC_gram (s c n₁ n₂ n₃ : ℝ) (i j : Fin 3) :
    ∑ k, rodriguesSC s c n₁ n₂ n₃ k i * rodriguesSC s c n₁ n₂ n₃ k j =
      (if i = j then c * c + s * s * (n₁ * n₁ + n₂ * n₂ + n₃ * n₃) else 0) +
        ![n₁, n₂, n₃] i * ![n₁, n₂, n₃] j *
          (-(s * s) + 2 * c - 2 * c * c + (1 - c) * (1 - c) * (n₁ * n₁ + n₂ * n₂ + n₃ * n₃)) := by
  fin_cases i <;> fin_cases j <;> simp [rodriguesSC, Fin.sum_univ_three] <;> ring

/-- Invariant: the matrix of `rodrigues_euler(θ, n)`, "Euler Rodrigues rotation matrix", is
orthogonal. `rotate_elastic_stress3D` calls it with `s, c = sincos(θ)` and with the vorticity
divided by its norm as `n`, for which both hypotheses hold. -/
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

theorem rodriguesSC_orthogonal_witness :
    ∃ s c n₁ n₂ n₃ : ℝ, s * s + c * c = 1 ∧ n₁ * n₁ + n₂ * n₂ + n₃ * n₃ = 1 :=
  ⟨3 / 5, 4 / 5, 0, 3 / 5, 4 / 5, by norm_num, by norm_num⟩

private theorem mul3_eq (A B : Fin 3 → Fin 3 → ℝ) :
    mul3 A B = Matrix.of A * Matrix.of B := by
  funext i j; simp [mul3, Matrix.mul_apply, Fin.sum_univ_three]

/-- An orthogonal congruence preserves `tr(M Mᵀ) = ∑ Mᵢⱼ²`. -/
private theorem trace_congr_orthogonal {R M : Matrix (Fin 3) (Fin 3) ℝ} (hR : Rᵀ * R = 1) :
    Matrix.trace (R * M * Rᵀ * (R * M * Rᵀ)ᵀ) = Matrix.trace (M * Mᵀ) := by
  have : R * M * Rᵀ * (R * M * Rᵀ)ᵀ = R * (M * Mᵀ) * Rᵀ := by
    simp only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Rᵀ R, hR, Matrix.one_mul]
  rw [this, Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc, hR, Matrix.mul_one]

/-- "Computes the second invariant √(½ Aᵢⱼ Aᵢⱼ)": the Voigt form of a symmetric tensor counts each
shear component twice. -/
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

theorem secondInvariantVoigt3_of_symm_witness : ∃ M : Matrix (Fin 3) (Fin 3) ℝ, Mᵀ = M :=
  ⟨1, Matrix.transpose_one⟩

/-- "Tri-dimensional rotation of the elastic stress": the result is `R τ Rᵀ` with `R` orthogonal,
for every vorticity, also zero. -/
theorem rotateElasticStress3D_eq_congr (ω₁ ω₂ ω₃ xx yy zz yz xz xy dt : ℝ) :
    let r := rotateElasticStress3D ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
    ∃ R : Matrix (Fin 3) (Fin 3) ℝ, Rᵀ * R = 1 ∧
      Matrix.of (voigt2tensor3 r.1 r.2.1 r.2.2.1 r.2.2.2.1 r.2.2.2.2.1 r.2.2.2.2.2) =
        R * Matrix.of (voigt2tensor3 xx yy zz yz xz xy) * Rᵀ := by
  intro r
  simp only [r, rotateElasticStress3D, Scalar.sqrt_real, Scalar.sin_real, Scalar.cos_real,
    Scalar.isZero_real]
  set w := ω₁ * ω₁ + ω₂ * ω₂ + ω₃ * ω₃ with hw
  split_ifs with h0
  · exact ⟨1, by simp, by simp⟩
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
  set Mf := voigt2tensor3 xx yy zz yz xz xy with hMf
  refine ⟨Matrix.of Rf, rodriguesSC_orthogonal hsc hn, ?_⟩
  have key : mul3 Rf (mul3 Mf (fun i j => Rf j i)) =
      Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ := by
    rw [mul3_eq, mul3_eq, Matrix.mul_assoc]; rfl
  have hM : (Matrix.of Mf)ᵀ = Matrix.of Mf := by
    ext i j; fin_cases i <;> fin_cases j <;> rfl
  have hsym : (Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ)ᵀ =
      Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ := by
    simp only [Matrix.transpose_mul, Matrix.transpose_transpose, hM, Matrix.mul_assoc]
  rw [key]
  generalize Matrix.of Rf * Matrix.of Mf * (Matrix.of Rf)ᵀ = N at hsym
  ext i j
  have h (i j) : N j i = N i j := congrFun (congrFun hsym i) j
  fin_cases i <;> fin_cases j <;> simp [voigt2tensor3, h 0 1, h 0 2, h 1 2]

/-- Invariant: `rotate_elastic_stress3D` preserves the sum of the diagonal components. -/
theorem rotateElasticStress3D_trace (ω₁ ω₂ ω₃ xx yy zz yz xz xy dt : ℝ) :
    let r := rotateElasticStress3D ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
    r.1 + r.2.1 + r.2.2.1 = xx + yy + zz := by
  intro r
  obtain ⟨R, hR, h⟩ := rotateElasticStress3D_eq_congr ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
  have ht := congrArg Matrix.trace h
  rw [Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc, hR, Matrix.mul_one] at ht
  simpa [Matrix.trace, Fin.sum_univ_three, voigt2tensor3] using ht

/-- Invariant: `rotate_elastic_stress3D` preserves the second invariant. -/
theorem rotateElasticStress3D_secondInvariant (ω₁ ω₂ ω₃ xx yy zz yz xz xy dt : ℝ) :
    let r := rotateElasticStress3D ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
    secondInvariantVoigt3 r.1 r.2.1 r.2.2.1 r.2.2.2.1 r.2.2.2.2.1 r.2.2.2.2.2 =
      secondInvariantVoigt3 xx yy zz yz xz xy := by
  intro r
  obtain ⟨R, hR, h⟩ := rotateElasticStress3D_eq_congr ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
  have hM (a b c d e f : ℝ) :
      (Matrix.of (voigt2tensor3 a b c d e f))ᵀ = Matrix.of (voigt2tensor3 a b c d e f) := by
    ext i j; fin_cases i <;> fin_cases j <;> rfl
  have e (a b c d e f : ℝ) := secondInvariantVoigt3_of_symm _ (hM a b c d e f)
  refine (e ..).trans (Eq.trans ?_ (e ..).symm)
  rw [h, trace_congr_orthogonal hR]

/-- Rate of an entry of `R M Rᵀ` where `R` is the identity and has the rate `W`. -/
private theorem hasDerivAt_congr {R : ℝ → Fin 3 → Fin 3 → ℝ} {W : Fin 3 → Fin 3 → ℝ}
    (hR : ∀ i j, HasDerivAt (fun t => R t i j) (W i j) 0)
    (h0 : ∀ i j, R 0 i j = if i = j then 1 else 0) (M : Fin 3 → Fin 3 → ℝ) (i j : Fin 3) :
    HasDerivAt (fun t => mul3 (R t) (mul3 M fun i j => R t j i) i j)
      (∑ k, (W i k * M k j + M i k * W j k)) 0 := by
  have h (k l : Fin 3) : HasDerivAt (fun t => R t i k * (M k l * R t j l))
      (W i k * (M k l * R 0 j l) + R 0 i k * (M k l * W j l)) 0 :=
    (hR i k).mul ((hR j l).const_mul (M k l))
  have hs := HasDerivAt.fun_sum (u := Finset.univ) fun k _ =>
    HasDerivAt.fun_sum (u := Finset.univ) fun l _ => h k l
  convert hs using 1
  · funext t; simp only [mul3, Fin.sum_univ_three]; ring
  · simp only [h0, Finset.sum_add_distrib, mul_ite, mul_one, mul_zero, ite_mul, one_mul, zero_mul,
      Finset.sum_ite_eq, Finset.sum_ite_irrel, Finset.sum_const_zero, Finset.mem_univ, ite_true]

/-- "Applies the Jaumann co-rotation [...] given the vorticity `ω`", with "ω = [duz/dy - duy/dz,
dux/dz - duz/dx, duy/dx - dux/dy]": at `dt = 0` the stress changes at the Jaumann rate
`W τ - τ W`, where `W = ½ (∇u - ∇uᵀ)` has the components `W₃₂ = ω₁ / 2`, `W₁₃ = ω₂ / 2` and
`W₂₁ = ω₃ / 2`. This fixes the sense, the axis and the speed of the rotation for every
vorticity. -/
theorem rotateElasticStress3D_hasDerivAt (ω₁ ω₂ ω₃ xx yy zz yz xz xy : ℝ) :
    let r := rotateElasticStress3D ω₁ ω₂ ω₃ xx yy zz yz xz xy
    let W : Matrix (Fin 3) (Fin 3) ℝ :=
      !![0, -ω₃ / 2, ω₂ / 2; ω₃ / 2, 0, -ω₁ / 2; -ω₂ / 2, ω₁ / 2, 0]
    let τ := Matrix.of (voigt2tensor3 xx yy zz yz xz xy)
    let J := W * τ - τ * W
    HasDerivAt (fun dt => (r dt).1) (J 0 0) 0 ∧ HasDerivAt (fun dt => (r dt).2.1) (J 1 1) 0 ∧
      HasDerivAt (fun dt => (r dt).2.2.1) (J 2 2) 0 ∧
      HasDerivAt (fun dt => (r dt).2.2.2.1) (J 1 2) 0 ∧
      HasDerivAt (fun dt => (r dt).2.2.2.2.1) (J 0 2) 0 ∧
      HasDerivAt (fun dt => (r dt).2.2.2.2.2) (J 0 1) 0 := by
  intro r W τ J
  by_cases h0 : Real.sqrt (ω₁ * ω₁ + ω₂ * ω₂ + ω₃ * ω₃) = 0
  · have hw := Real.sqrt_eq_zero'.1 h0
    have h1 : ω₁ = 0 := by nlinarith [mul_self_nonneg ω₁, mul_self_nonneg ω₂, mul_self_nonneg ω₃]
    have h2 : ω₂ = 0 := by nlinarith [mul_self_nonneg ω₁, mul_self_nonneg ω₂, mul_self_nonneg ω₃]
    have h3 : ω₃ = 0 := by nlinarith [mul_self_nonneg ω₁, mul_self_nonneg ω₂, mul_self_nonneg ω₃]
    have hJ : J = 0 := by
      have hW : W = 0 := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [W, h1, h2, h3]
      simp [J, hW]
    simp only [r, rotateElasticStress3D, Scalar.sqrt_real, Scalar.isZero_real, h0, decide_true,
      ↓reduceIte, hJ, Matrix.zero_apply]
    exact ⟨hasDerivAt_const _ _, hasDerivAt_const _ _, hasDerivAt_const _ _, hasDerivAt_const _ _,
      hasDerivAt_const _ _, hasDerivAt_const _ _⟩
  · simp only [r, rotateElasticStress3D, Scalar.sqrt_real, Scalar.isZero_real, h0, decide_false,
      Bool.false_eq_true, ↓reduceIte, Scalar.sin_real, Scalar.cos_real]
    set w := Real.sqrt (ω₁ * ω₁ + ω₂ * ω₂ + ω₃ * ω₃)
    have hθ : HasDerivAt (fun t : ℝ => t * w / 2) (w / 2) 0 := by
      simpa using ((hasDerivAt_id (0 : ℝ)).mul_const w).div_const 2
    have hsin : HasDerivAt (fun t : ℝ => Real.sin (t * w / 2)) (w / 2) 0 := by
      simpa using hθ.sin
    have hcos : HasDerivAt (fun t : ℝ => Real.cos (t * w / 2)) 0 0 := by
      simpa using hθ.cos
    have key (i j : Fin 3) := hasDerivAt_congr
      (R := fun t => rodriguesSC (Real.sin (t * w / 2)) (Real.cos (t * w / 2)) (w⁻¹ * ω₁)
        (w⁻¹ * ω₂) (w⁻¹ * ω₃)) (W := W)
      (fun i j => by
        have h1 (a b c : ℝ) : HasDerivAt (fun t : ℝ => a * Real.sin (t * w / 2) +
            b * Real.cos (t * w / 2) + c * (1 - Real.cos (t * w / 2))) (a * (w / 2)) 0 := by
          convert ((hsin.const_mul a).add (hcos.const_mul b)).add
            ((hcos.const_sub 1).const_mul c) using 1
          ring
        have hn (x : ℝ) : w⁻¹ * x * (w / 2) = x / 2 := by field_simp
        fin_cases i <;> fin_cases j
        · convert h1 0 1 (w⁻¹ * ω₁ * (w⁻¹ * ω₁)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W]
        · convert h1 (-(w⁻¹ * ω₃)) 0 (w⁻¹ * ω₁ * (w⁻¹ * ω₂)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W, neg_mul, hn, neg_div]
        · convert h1 (w⁻¹ * ω₂) 0 (w⁻¹ * ω₁ * (w⁻¹ * ω₃)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W, hn]
        · convert h1 (w⁻¹ * ω₃) 0 (w⁻¹ * ω₂ * (w⁻¹ * ω₁)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W, hn]
        · convert h1 0 1 (w⁻¹ * ω₂ * (w⁻¹ * ω₂)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W]
        · convert h1 (-(w⁻¹ * ω₁)) 0 (w⁻¹ * ω₂ * (w⁻¹ * ω₃)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W, neg_mul, hn, neg_div]
        · convert h1 (-(w⁻¹ * ω₂)) 0 (w⁻¹ * ω₃ * (w⁻¹ * ω₁)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W, neg_mul, hn, neg_div]
        · convert h1 (w⁻¹ * ω₁) 0 (w⁻¹ * ω₃ * (w⁻¹ * ω₂)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W, hn]
        · convert h1 0 1 (w⁻¹ * ω₃ * (w⁻¹ * ω₃)) using 1
          · funext t; simp [rodriguesSC]; ring
          · simp [W])
      (fun i j => by fin_cases i <;> fin_cases j <;> simp [rodriguesSC])
      (voigt2tensor3 xx yy zz yz xz xy) i j
    have hJ (i j : Fin 3) : J i j = ∑ k, (W i k * voigt2tensor3 xx yy zz yz xz xy k j +
        voigt2tensor3 xx yy zz yz xz xy i k * W j k) := by
      have hW (k : Fin 3) : W j k = -W k j := by
        fin_cases j <;> fin_cases k <;> simp [W] <;> ring
      rw [show J i j = (W * τ) i j - (τ * W) i j from rfl, Matrix.mul_apply, Matrix.mul_apply]
      simp only [hW, mul_neg, ← sub_eq_add_neg, Finset.sum_sub_distrib]
      rfl
    simp only [hJ]
    exact ⟨key 0 0, key 1 1, key 2 2, key 1 2, key 0 2, key 0 1⟩

set_option linter.flexible false in
/-- A Rodrigues rotation about `±z` acts on the xy block as `tensor_rotation`. -/
private theorem rodriguesSC_planar {s c n : ℝ} (hn : n * n = 1) (xx yy zz xy : ℝ) :
    let Rf := rodriguesSC s c 0 0 n
    let τ := mul3 Rf (mul3 (voigt2tensor3 xx yy zz 0 0 xy) fun i j => Rf j i)
    (τ 0 0, τ 1 1, τ 2 2, τ 1 2, τ 0 2, τ 0 1) =
      let r := tensorRotation xx yy xy (s * n) c
      (r.1, r.2.1, zz, 0, 0, r.2.2) := by
  rcases mul_self_eq_one_iff.mp hn with rfl | rfl <;>
    simp [mul3, rodriguesSC, voigt2tensor3, tensorRotation] <;>
    (repeat' constructor) <;> ring

/-- The two docstrings define `ω` as half of `duy/dx - dux/dy` in 2D and as all of it in 3D.
`rotate_elastic_stress3D` with vorticity `(0, 0, 2ω)` agrees with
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

def entries : List Registry.Entry := [
  { thm := ``secondInvariantVoigt2_eq, id := "tensoralgebra-invariant-forms-2d" },
  { thm := ``secondInvariantVoigt3_eq, id := "tensoralgebra-invariant-forms-3d" },
  { thm := ``secondInvariantVoigt3_of_symm, id := "tensoralgebra-invariant-definition" },
  { thm := ``secondInvariant2_eq_planar, id := "tensoralgebra-invariant-plane-strain" },
  { thm := ``secondInvariant2_eq_zero, id := "tensoralgebra-invariant-zero-2d" },
  { thm := ``secondInvariant3_eq_zero, id := "tensoralgebra-invariant-zero-3d" },
  { thm := ``secondInvariantStaggered2_rms, id := "tensoralgebra-staggered-shear-2d" },
  { thm := ``secondInvariantStaggered3_rms, id := "tensoralgebra-staggered-shear-3d" },
  { thm := ``secondInvariantStaggeredDiag2_rms, id := "tensoralgebra-staggered-diagonal-2d" },
  { thm := ``secondInvariantStaggeredDiag3_rms, id := "tensoralgebra-staggered-diagonal-3d" },
  { thm := ``rotateElasticStress2D_eq_congr, id := "tensoralgebra-rotation-2d" },
  { thm := ``rotateElasticStress2D_trace, id := "tensoralgebra-rotation-2d-trace" },
  { thm := ``rotateElasticStress2D_secondInvariant, id := "tensoralgebra-rotation-2d-invariant" },
  { thm := ``rodriguesSC_orthogonal, id := "tensoralgebra-rodrigues-orthogonal" },
  { thm := ``rotateElasticStress3D_eq_congr, id := "tensoralgebra-rotation-3d" },
  { thm := ``rotateElasticStress3D_trace, id := "tensoralgebra-rotation-3d-trace" },
  { thm := ``rotateElasticStress3D_secondInvariant, id := "tensoralgebra-rotation-3d-invariant" },
  { thm := ``rotateElasticStress3D_hasDerivAt, id := "tensoralgebra-rotation-3d-jaumann" },
  { thm := ``rotateElasticStress3D_planar, id := "tensoralgebra-rotation-planar" }]

end GeoParamsSpec.TensorAlgebra

end
