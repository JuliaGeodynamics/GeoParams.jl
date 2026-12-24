module

public import GeoParamsSpec.TensorAlgebra
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Drucker–Prager plasticity

Specification of `DruckerPrager` (without softening) in
`src/Plasticity/DruckerPrager.jl` and of the plastic strain in
`src/Plasticity/Plasticity.jl`.

`∂Q∂τ` is the gradient of `Q = τII` with respect to the independent Voigt
components, so its shear entries are engineering strains (twice the tensor
component). The 2D form is the 3D gradient restricted to plane strain. Its keyword `τII`, "a
previously computed second invariant of `τij`", is modeled at its default. "At zero stress, the apex
of the cone, `Q` has no gradient and zeros are returned by convention"; `divideByInvariant` has the
same branch.
-/

@[expose] public section

namespace GeoParamsSpec.DruckerPrager

open Scalar TensorAlgebra

section Generic

variable {α : Type} [Scalar α]

/-- `compute_yieldfunction(::DruckerPrager; P, τII, Pf, perturbation_C)` -/
def yieldFunction (sinϕ cosϕ C τII P Pf perturbationC : α) : α :=
  let C := C * perturbationC
  τII - cosϕ * C - sinϕ * (P - Pf)

/-- `divide_by_invariant(x, τII)`: the quotient, or zero at zero stress. -/
def divideByInvariant (x τII : α) : α :=
  if isZero τII then 0 else x / τII

/-- `∂Q∂τ(::DruckerPrager, τij::NTuple{3})` -/
def dQdτ2 (xx yy xy : α) : α × α × α :=
  let invτII := divideByInvariant 1 (secondInvariantVoigt2 xx yy xy)
  let half := invτII / 2
  (xx * half, yy * half, xy * invτII)

/-- `∂Q∂τ(::DruckerPrager, τij::NTuple{6})` -/
def dQdτ3 (xx yy zz yz xz xy : α) : α × α × α × α × α × α :=
  let invτII := divideByInvariant 1 (secondInvariantVoigt3 xx yy zz yz xz xy)
  let half := invτII / 2
  (xx * half, yy * half, zz * half, yz * invτII, xz * invτII, xy * invτII)

/-- Equivalent plastic strain `√(2/3 ε:ε)` of a 2D plane-strain Voigt strain
with engineering shear `exy = 2 εxy`. -/
def equivalentStrain2 (exx eyy exy : α) : α :=
  let t := exy / 2
  sqrt (2 * doubledot2 exx eyy t exx eyy t / 3)

/-- Equivalent plastic strain `√(2/3 ε:ε)` of a 3D Voigt strain with
engineering shear. -/
def equivalentStrain3 (exx eyy ezz eyz exz exy : α) : α :=
  sqrt (2 * doubledot3 exx eyy ezz (eyz / 2) (exz / 2) (exy / 2)
    exx eyy ezz (eyz / 2) (exz / 2) (exy / 2) / 3)

/-- `plastic_strain(::DruckerPrager, τij::NTuple{3}, λ̇)` -/
def plasticStrain2 (xx yy xy lam : α) : α :=
  let v := dQdτ2 xx yy xy
  equivalentStrain2 (v.1 * lam) (v.2.1 * lam) (v.2.2 * lam)

/-- `plastic_strain(::DruckerPrager, τij::NTuple{6}, λ̇)` -/
def plasticStrain3 (xx yy zz yz xz xy lam : α) : α :=
  let v := dQdτ3 xx yy zz yz xz xy
  equivalentStrain3 (v.1 * lam) (v.2.1 * lam) (v.2.2.1 * lam) (v.2.2.2.1 * lam)
    (v.2.2.2.2.1 * lam) (v.2.2.2.2.2 * lam)

/-- `lambda(F, ::DruckerPrager, ηve, ηvp; K, dt, h, τij)` with
`ps = plastic_strain(p, τij, 1)`. -/
def lambda (sinϕ cosϕ sinΨ F ηve ηvp K dt h ps : α) : α :=
  let dilation := if isZero sinΨ then 0 else K * dt * sinΨ * sinϕ
  F * (ηve + ηvp + dilation + h * cosϕ * dt * ps)⁻¹

end Generic

/-! ## Theorems over ℝ -/

section Real

/-- Over the reals the branch at zero stress agrees with `0⁻¹ = 0`. -/
private theorem divideByInvariant_one (τII : ℝ) : divideByInvariant 1 τII = τII⁻¹ := by
  by_cases h : τII = 0 <;> simp [divideByInvariant, h]

/-- Derivative of `y ↦ √(S y)` for a quadratic `S y = a y² + b`. -/
private theorem hasDerivAt_sqrt_quad {a b x : ℝ} (S : ℝ → ℝ) (hS : ∀ y, S y = a * y * y + b)
    (h : 0 < S x) : HasDerivAt (fun y => Real.sqrt (S y)) (a * x / Real.sqrt (S x)) x := by
  have hq : HasDerivAt S (a * x + a * x) x := by
    have := ((hasDerivAt_id' x).const_mul a).mul (hasDerivAt_id' x) |>.add_const b
    rw [show S = fun y => a * y * y + b from funext hS]
    convert this using 1; ring
  convert hq.sqrt h.ne' using 1
  field_simp
  ring

/-- "In plane strain this is the Mohr-Coulomb criterion: τII exceeds σ_y when, on some plane, the
shear stress exceeds C + σn tan(ϕ), with σn the effective normal stress on that plane". On the plane
at angle `θ` of the Mohr circle with center `P - Pf` and radius `τII`, the normal stress is
`P - Pf - τII sin θ` and the shear stress `τII cos θ`. `C * pert` is the perturbed cohesion;
`0 < cos ϕ` holds because the constructor requires `0 ≤ ϕ < 90` in degrees, and `τII` is a square
root. -/
theorem yieldFunction_pos_iff_coulomb (C P Pf pert : ℝ) {ϕ τII : ℝ} (hϕ : 0 < Real.cos ϕ)
    (hτ : 0 ≤ τII) :
    0 < yieldFunction (Real.sin ϕ) (Real.cos ϕ) C τII P Pf pert ↔
      ∃ θ, C * pert + (P - Pf - τII * Real.sin θ) * Real.tan ϕ < τII * Real.cos θ := by
  have ht : Real.tan ϕ * Real.cos ϕ = Real.sin ϕ := Real.tan_mul_cos hϕ.ne'
  have hsc := Real.sin_sq_add_cos_sq ϕ
  simp only [yieldFunction]
  constructor
  · intro h
    refine ⟨ϕ, lt_of_mul_lt_mul_right ?_ hϕ.le⟩
    have : (C * pert + (P - Pf - τII * Real.sin ϕ) * Real.tan ϕ) * Real.cos ϕ =
        C * pert * Real.cos ϕ + (P - Pf - τII * Real.sin ϕ) * Real.sin ϕ := by
      rw [← ht]; ring
    rw [this]
    nlinarith [congrArg (τII * ·) hsc]
  · rintro ⟨θ, h⟩
    have h' := mul_lt_mul_of_pos_right h hϕ
    have : (C * pert + (P - Pf - τII * Real.sin θ) * Real.tan ϕ) * Real.cos ϕ =
        C * pert * Real.cos ϕ + (P - Pf - τII * Real.sin θ) * Real.sin ϕ := by
      rw [← ht]; ring
    rw [this] at h'
    have hle := mul_le_mul_of_nonneg_left (Real.cos_le_one (θ - ϕ)) hτ
    rw [Real.cos_sub] at hle
    nlinarith

theorem yieldFunction_pos_iff_coulomb_witness :
    ∃ _C _P _Pf _pert ϕ τII : ℝ, 0 < Real.cos ϕ ∧ 0 ≤ τII :=
  ⟨1e7, 1e8, 3e7, 1, 0, 1e6, by simp, by norm_num⟩

variable {xx yy zz yz xz xy : ℝ}

/-- `τII²` in the six Voigt components. -/
private noncomputable abbrev Q3 (xx yy zz yz xz xy : ℝ) : ℝ :=
  (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz

private theorem inv3_eq (xx yy zz yz xz xy : ℝ) :
    secondInvariantVoigt3 xx yy zz yz xz xy = Real.sqrt (Q3 xx yy zz yz xz xy) := by
  rw [secondInvariantVoigt3_eq]; rfl

/-- "Returns the gradient of the plastic flow potential `Q` with respect to the deviatoric stress
tensor `τij`": `Q = τII - sin(Ψ)(P - Pf)` depends on the stress through `τII`, and the 3D `∂Q∂τ` is
the gradient of `τII` in the six independent Voigt components. Zero stress, where `Q` has no
gradient, is excluded. -/
theorem dQdτ3_hasDerivAt (h : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0) :
    let g := dQdτ3 xx yy zz yz xz xy
    HasDerivAt (fun x => secondInvariantVoigt3 x yy zz yz xz xy) g.1 xx ∧
    HasDerivAt (fun y => secondInvariantVoigt3 xx y zz yz xz xy) g.2.1 yy ∧
    HasDerivAt (fun z => secondInvariantVoigt3 xx yy z yz xz xy) g.2.2.1 zz ∧
    HasDerivAt (fun v => secondInvariantVoigt3 xx yy zz v xz xy) g.2.2.2.1 yz ∧
    HasDerivAt (fun v => secondInvariantVoigt3 xx yy zz yz v xy) g.2.2.2.2.1 xz ∧
    HasDerivAt (fun v => secondInvariantVoigt3 xx yy zz yz xz v) g.2.2.2.2.2 xy := by
  rw [inv3_eq, Real.sqrt_ne_zero'] at h
  simp only [dQdτ3, divideByInvariant_one, inv3_eq]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · convert hasDerivAt_sqrt_quad (a := 1 / 2)
      (b := (yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz)
      (fun x => Q3 x yy zz yz xz xy)
      (fun _ => by ring) h using 1; ring
  · convert hasDerivAt_sqrt_quad (a := 1 / 2)
      (b := (xx * xx + zz * zz) / 2 + xy * xy + yz * yz + xz * xz)
      (fun y => Q3 xx y zz yz xz xy)
      (fun _ => by ring) h using 1; ring
  · convert hasDerivAt_sqrt_quad (a := 1 / 2)
      (b := (xx * xx + yy * yy) / 2 + xy * xy + yz * yz + xz * xz)
      (fun z => Q3 xx yy z yz xz xy)
      (fun _ => by ring) h using 1; ring
  · convert hasDerivAt_sqrt_quad (a := 1)
      (b := (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + xz * xz)
      (fun v => Q3 xx yy zz v xz xy)
      (fun _ => by ring) h using 1; ring
  · convert hasDerivAt_sqrt_quad (a := 1)
      (b := (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz)
      (fun v => Q3 xx yy zz yz v xy)
      (fun _ => by ring) h using 1; ring
  · convert hasDerivAt_sqrt_quad (a := 1)
      (b := (xx * xx + yy * yy + zz * zz) / 2 + yz * yz + xz * xz)
      (fun v => Q3 xx yy zz yz xz v)
      (fun _ => by ring) h using 1; ring

theorem dQdτ3_hasDerivAt_witness :
    ∃ xx yy zz yz xz xy : ℝ, secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0 :=
  ⟨0, 0, 0, 0, 0, 1, by rw [secondInvariantVoigt3_eq, Ne, secondInvariant3_eq_zero]; norm_num⟩

/-- The 2D `∂Q∂τ` is the 3D one under plane strain (`zz = -xx - yy`,
`yz = xz = 0`), restricted to `(xx, yy, xy)`. At zero stress both are zero, which is not a
gradient but the documented convention: "zeros are returned". -/
theorem dQdτ2_eq_planar (xx yy xy : ℝ) :
    let g := dQdτ3 xx yy (-xx - yy) 0 0 xy
    dQdτ2 xx yy xy = (g.1, g.2.1, g.2.2.2.2.2) := by
  have : secondInvariantVoigt3 xx yy (-xx - yy) 0 0 xy = secondInvariantVoigt2 xx yy xy := by
    rw [secondInvariantVoigt3_eq, secondInvariantVoigt2_eq, secondInvariant2_eq_planar]
  simp only [dQdτ3, dQdτ2, this]

/-- Invariant: `plastic_strain`, "√(2/3 ε:ε)" of the plastic strain rate `λ̇ ∂Q/∂τ`, is `|λ̇| / √3`
in 2D for every nonzero stress. At zero stress it is zero, by the convention for `∂Q∂τ`. -/
theorem plasticStrain2_eq (h : secondInvariantVoigt2 xx yy xy ≠ 0) (lam : ℝ) :
    plasticStrain2 xx yy xy lam = |lam| / Real.sqrt 3 := by
  set q := (xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + xy * xy with hq
  have hinv : secondInvariantVoigt2 xx yy xy = Real.sqrt q := secondInvariantVoigt2_eq xx yy xy
  rw [hinv, Real.sqrt_ne_zero'] at h
  have hS : Real.sqrt q * Real.sqrt q = q := Real.mul_self_sqrt h.le
  have hS0 : Real.sqrt q ≠ 0 := (Real.sqrt_pos.mpr h).ne'
  simp only [plasticStrain2, dQdτ2, divideByInvariant_one, equivalentStrain2, hinv,
    Scalar.sqrt_real]
  have harg : ∀ S : ℝ, S * S = q → S ≠ 0 →
      2 * doubledot2 (xx * (S⁻¹ / 2) * lam) (yy * (S⁻¹ / 2) * lam) (xy * S⁻¹ * lam / 2)
        (xx * (S⁻¹ / 2) * lam) (yy * (S⁻¹ / 2) * lam) (xy * S⁻¹ * lam / 2) / 3 = lam * lam / 3 := by
    intro S hSS hS0
    have e : 2 * doubledot2 (xx * (S⁻¹ / 2) * lam) (yy * (S⁻¹ / 2) * lam) (xy * S⁻¹ * lam / 2)
        (xx * (S⁻¹ / 2) * lam) (yy * (S⁻¹ / 2) * lam) (xy * S⁻¹ * lam / 2) / 3 =
        lam * lam * q / (S * S) / 3 := by
      simp only [doubledot2, hq]; field_simp
    rw [e, hSS]; field_simp
  rw [harg _ hS hS0, Real.sqrt_div (mul_self_nonneg lam), Real.sqrt_mul_self_eq_abs]

theorem plasticStrain2_eq_witness : ∃ xx yy xy : ℝ, secondInvariantVoigt2 xx yy xy ≠ 0 :=
  ⟨0, 0, 1, by rw [secondInvariantVoigt2_eq, Ne, secondInvariant2_eq_zero]; norm_num⟩

/-- Invariant: `plastic_strain` is `|λ̇| / √3` in 3D as well, for every nonzero stress. -/
theorem plasticStrain3_eq (h : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0) (lam : ℝ) :
    plasticStrain3 xx yy zz yz xz xy lam = |lam| / Real.sqrt 3 := by
  set q := Q3 xx yy zz yz xz xy with hq
  rw [inv3_eq, Real.sqrt_ne_zero'] at h
  have hq0 : q ≠ 0 := h.ne'
  have hS : Real.sqrt q * Real.sqrt q = q := Real.mul_self_sqrt h.le
  have hS0 : Real.sqrt q ≠ 0 := (Real.sqrt_pos.mpr h).ne'
  simp only [plasticStrain3, dQdτ3, divideByInvariant_one, equivalentStrain3, inv3_eq,
    Scalar.sqrt_real]
  have harg : ∀ S : ℝ, S * S = q → S ≠ 0 →
      2 * doubledot3 (xx * (S⁻¹ / 2) * lam) (yy * (S⁻¹ / 2) * lam) (zz * (S⁻¹ / 2) * lam)
        (yz * S⁻¹ * lam / 2) (xz * S⁻¹ * lam / 2) (xy * S⁻¹ * lam / 2) (xx * (S⁻¹ / 2) * lam)
        (yy * (S⁻¹ / 2) * lam) (zz * (S⁻¹ / 2) * lam) (yz * S⁻¹ * lam / 2) (xz * S⁻¹ * lam / 2)
        (xy * S⁻¹ * lam / 2) / 3 = lam * lam / 3 := by
    intro S hSS hS0
    have e : 2 * doubledot3 (xx * (S⁻¹ / 2) * lam) (yy * (S⁻¹ / 2) * lam) (zz * (S⁻¹ / 2) * lam)
        (yz * S⁻¹ * lam / 2) (xz * S⁻¹ * lam / 2) (xy * S⁻¹ * lam / 2) (xx * (S⁻¹ / 2) * lam)
        (yy * (S⁻¹ / 2) * lam) (zz * (S⁻¹ / 2) * lam) (yz * S⁻¹ * lam / 2) (xz * S⁻¹ * lam / 2)
        (xy * S⁻¹ * lam / 2) / 3 = lam * lam * q / (S * S) / 3 := by
      simp only [doubledot3, hq, Q3]; field_simp; ring
    rw [e, hSS]; field_simp
  rw [harg _ hS hS0, Real.sqrt_div (mul_self_nonneg lam), Real.sqrt_mul_self_eq_abs]

theorem plasticStrain3_eq_witness :
    ∃ xx yy zz yz xz xy : ℝ, secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0 :=
  ⟨0, 0, 0, 0, 0, 1, by rw [secondInvariantVoigt3_eq, Ne, secondInvariant3_eq_zero]; norm_num⟩

/-- "Compute the plastic multiplier λ for a Drucker-Prager yield surface. `F` is the trial yield
surface, `ηve` is the visco-elastic effective viscosity, `ηvp` is a regularization term, `K` is the
elastic bulk modulus", and `h` is the hardening. After correcting the stress by `ηve λ̇`, the
pressure by `K dt sinΨ λ̇` and the perturbed cohesion by the hardening `h dt λ̇ ps`, the yield
function equals the regularization `ηvp λ̇`; without regularization the stress returns to the yield
surface.

`ηve` is a positive viscosity and the other coefficients are not negative. The constructor requires
`0 ≤ ϕ < 90` in degrees. It does not restrict the sign of the dilation angle, which here lies
between 0 and 90°. `ps = plastic_strain(p, τij, 1)` is a square root. -/
theorem lambda_consistency (C τII P Pf pert : ℝ) {sinϕ cosϕ sinΨ ηve ηvp K dt h ps : ℝ}
    (hsϕ : 0 ≤ sinϕ) (hcϕ : 0 ≤ cosϕ) (hsΨ : 0 ≤ sinΨ) (hve : 0 < ηve) (hvp : 0 ≤ ηvp)
    (hK : 0 ≤ K) (hdt : 0 ≤ dt) (hh : 0 ≤ h) (hps : 0 ≤ ps) :
    let F := yieldFunction sinϕ cosϕ C τII P Pf pert
    let l := lambda sinϕ cosϕ sinΨ F ηve ηvp K dt h ps
    yieldFunction sinϕ cosϕ (C * pert + h * dt * (l * ps)) (τII - ηve * l) (P + K * dt * sinΨ * l)
      Pf 1 = ηvp * l := by
  intro F l
  have hD : ηve + ηvp + K * dt * sinΨ * sinϕ + h * cosϕ * dt * ps ≠ 0 := by positivity
  have hl : l * (ηve + ηvp + K * dt * sinΨ * sinϕ + h * cosϕ * dt * ps) = F := by
    have hdil : (if Scalar.isZero sinΨ then 0 else K * dt * sinΨ * sinϕ) =
        K * dt * sinΨ * sinϕ := by
      by_cases h0 : sinΨ = 0 <;> simp [h0]
    simp only [l, lambda, hdil]; rw [mul_assoc, inv_mul_cancel₀ hD, mul_one]
  simp only [F, yieldFunction] at hl ⊢
  linear_combination -hl

theorem lambda_consistency_witness :
    ∃ _C _τII _P _Pf _pert sinϕ cosϕ sinΨ ηve ηvp K dt h ps : ℝ,
      0 ≤ sinϕ ∧ 0 ≤ cosϕ ∧ 0 ≤ sinΨ ∧ 0 < ηve ∧ 0 ≤ ηvp ∧ 0 ≤ K ∧ 0 ≤ dt ∧ 0 ≤ h ∧ 0 ≤ ps :=
  ⟨1e7, 1e8, 0, 0, 1, 3 / 5, 4 / 5, 0, 1e21, 1e19, 3e10, 1e10, 1e7, 1, by norm_num, by norm_num,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``yieldFunction_pos_iff_coulomb, id := "druckerprager-coulomb" },
  { thm := ``dQdτ3_hasDerivAt, id := "druckerprager-flow-gradient" },
  { thm := ``dQdτ2_eq_planar, id := "druckerprager-flow-plane-strain" },
  { thm := ``plasticStrain2_eq, id := "druckerprager-plastic-strain-2d" },
  { thm := ``plasticStrain3_eq, id := "druckerprager-plastic-strain-3d" },
  { thm := ``lambda_consistency, id := "druckerprager-multiplier" }]

end GeoParamsSpec.DruckerPrager

end
