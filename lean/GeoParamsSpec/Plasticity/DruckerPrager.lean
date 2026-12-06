module

public import GeoParamsSpec.TensorAlgebra
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Drucker–Prager plasticity

Specification of `DruckerPrager` (without softening) in
`src/Plasticity/DruckerPrager.jl` and of the plastic strain in
`src/Plasticity/Plasticity.jl`.

`∂Q∂τ` is the gradient of `Q = τII` with respect to the independent Voigt
components, so its shear entries are engineering strains (twice the tensor
component). The 2D form is the 3D gradient restricted to plane strain.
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

/-- `∂Q∂τ(::DruckerPrager, τij::NTuple{3})` -/
def dQdτ2 (xx yy xy : α) : α × α × α :=
  let τII := secondInvariantVoigt2 xx yy xy
  (xx / (2 * τII), yy / (2 * τII), xy / τII)

/-- `∂Q∂τ(::DruckerPrager, τij::NTuple{6})` -/
def dQdτ3 (xx yy zz yz xz xy : α) : α × α × α × α × α × α :=
  let τII := secondInvariantVoigt3 xx yy zz yz xz xy
  (xx / (2 * τII), yy / (2 * τII), zz / (2 * τII), yz / τII, xz / τII, xy / τII)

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
  F * (ηve + ηvp + K * dt * sinΨ * sinϕ + h * cosϕ * dt * ps)⁻¹

end Generic

/-! ## Theorems over ℝ -/

section Real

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

variable {xx yy zz yz xz xy : ℝ}

/-- `τII²` in the six Voigt components. -/
private noncomputable abbrev Q3 (xx yy zz yz xz xy : ℝ) : ℝ :=
  (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz

private theorem inv3_eq (xx yy zz yz xz xy : ℝ) :
    secondInvariantVoigt3 xx yy zz yz xz xy = Real.sqrt (Q3 xx yy zz yz xz xy) := by
  rw [secondInvariantVoigt3_eq]; rfl

/-- The 3D `∂Q∂τ` is the gradient of `τII` in the six independent Voigt
components. -/
theorem dQdτ3_hasDerivAt (h : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0) :
    let g := dQdτ3 xx yy zz yz xz xy
    HasDerivAt (fun x => secondInvariantVoigt3 x yy zz yz xz xy) g.1 xx ∧
    HasDerivAt (fun y => secondInvariantVoigt3 xx y zz yz xz xy) g.2.1 yy ∧
    HasDerivAt (fun z => secondInvariantVoigt3 xx yy z yz xz xy) g.2.2.1 zz ∧
    HasDerivAt (fun v => secondInvariantVoigt3 xx yy zz v xz xy) g.2.2.2.1 yz ∧
    HasDerivAt (fun v => secondInvariantVoigt3 xx yy zz yz v xy) g.2.2.2.2.1 xz ∧
    HasDerivAt (fun v => secondInvariantVoigt3 xx yy zz yz xz v) g.2.2.2.2.2 xy := by
  rw [inv3_eq, Real.sqrt_ne_zero'] at h
  simp only [dQdτ3, inv3_eq]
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

/-- The 2D `∂Q∂τ` is the 3D one under plane strain (`zz = -xx - yy`,
`yz = xz = 0`), restricted to `(xx, yy, xy)`. -/
theorem dQdτ2_eq_planar (xx yy xy : ℝ) :
    let g := dQdτ3 xx yy (-xx - yy) 0 0 xy
    dQdτ2 xx yy xy = (g.1, g.2.1, g.2.2.2.2.2) := by
  have : secondInvariantVoigt3 xx yy (-xx - yy) 0 0 xy = secondInvariantVoigt2 xx yy xy := by
    rw [secondInvariantVoigt3_eq, secondInvariantVoigt2_eq]
    change Real.sqrt _ = Real.sqrt _
    congr 1; ring
  simp only [dQdτ3, dQdτ2, this]

/-- For `λ̇ = lam`, the equivalent plastic strain of Drucker–Prager flow is
`|lam| / √3`, independent of the stress state. -/
theorem plasticStrain2_eq (h : secondInvariantVoigt2 xx yy xy ≠ 0) (lam : ℝ) :
    plasticStrain2 xx yy xy lam = |lam| / Real.sqrt 3 := by
  set q := (xx * xx + yy * yy + (-xx - yy) * (-xx - yy)) / 2 + xy * xy with hq
  have hinv : secondInvariantVoigt2 xx yy xy = Real.sqrt q := secondInvariantVoigt2_eq xx yy xy
  rw [hinv, Real.sqrt_ne_zero'] at h
  have hS : Real.sqrt q * Real.sqrt q = q := Real.mul_self_sqrt h.le
  have hS0 : Real.sqrt q ≠ 0 := (Real.sqrt_pos.mpr h).ne'
  simp only [plasticStrain2, dQdτ2, equivalentStrain2, hinv, Scalar.sqrt_real]
  have harg : ∀ S : ℝ, S * S = q → S ≠ 0 →
      2 * doubledot2 (xx / (2 * S) * lam) (yy / (2 * S) * lam) (xy / S * lam / 2)
        (xx / (2 * S) * lam) (yy / (2 * S) * lam) (xy / S * lam / 2) / 3 = lam * lam / 3 := by
    intro S hSS hS0
    have e : 2 * doubledot2 (xx / (2 * S) * lam) (yy / (2 * S) * lam) (xy / S * lam / 2)
        (xx / (2 * S) * lam) (yy / (2 * S) * lam) (xy / S * lam / 2) / 3 =
        lam * lam * q / (S * S) / 3 := by
      simp only [doubledot2, hq]; field_simp
    rw [e, hSS]; field_simp
  rw [harg _ hS hS0, Real.sqrt_div (mul_self_nonneg lam), Real.sqrt_mul_self_eq_abs]

/-- For `λ̇ = lam`, the 3D equivalent plastic strain is `|lam| / √3`. -/
theorem plasticStrain3_eq (h : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0) (lam : ℝ) :
    plasticStrain3 xx yy zz yz xz xy lam = |lam| / Real.sqrt 3 := by
  set q := Q3 xx yy zz yz xz xy with hq
  rw [inv3_eq, Real.sqrt_ne_zero'] at h
  have hq0 : q ≠ 0 := h.ne'
  have hS : Real.sqrt q * Real.sqrt q = q := Real.mul_self_sqrt h.le
  have hS0 : Real.sqrt q ≠ 0 := (Real.sqrt_pos.mpr h).ne'
  simp only [plasticStrain3, dQdτ3, equivalentStrain3, inv3_eq, Scalar.sqrt_real]
  have harg : ∀ S : ℝ, S * S = q → S ≠ 0 →
      2 * doubledot3 (xx / (2 * S) * lam) (yy / (2 * S) * lam) (zz / (2 * S) * lam)
        (yz / S * lam / 2) (xz / S * lam / 2) (xy / S * lam / 2) (xx / (2 * S) * lam)
        (yy / (2 * S) * lam) (zz / (2 * S) * lam) (yz / S * lam / 2) (xz / S * lam / 2)
        (xy / S * lam / 2) / 3 = lam * lam / 3 := by
    intro S hSS hS0
    have e : 2 * doubledot3 (xx / (2 * S) * lam) (yy / (2 * S) * lam) (zz / (2 * S) * lam)
        (yz / S * lam / 2) (xz / S * lam / 2) (xy / S * lam / 2) (xx / (2 * S) * lam)
        (yy / (2 * S) * lam) (zz / (2 * S) * lam) (yz / S * lam / 2) (xz / S * lam / 2)
        (xy / S * lam / 2) / 3 = lam * lam * q / (S * S) / 3 := by
      simp only [doubledot3, hq, Q3]; field_simp; ring
    rw [e, hSS]; field_simp
  rw [harg _ hS hS0, Real.sqrt_div (mul_self_nonneg lam), Real.sqrt_mul_self_eq_abs]

/-- `lambda` is the viscoplastic consistency multiplier: after correcting
stress by `ηve λ̇`, pressure by `K dt sinΨ λ̇` and cohesion by hardening
`h dt λ̇ ps`, the yield function equals the regularization `ηvp λ̇`. -/
theorem lambda_consistency {sinϕ cosϕ sinΨ C τII P Pf ηve ηvp K dt h ps : ℝ}
    (hD : ηve + ηvp + K * dt * sinΨ * sinϕ + h * cosϕ * dt * ps ≠ 0) :
    let F := yieldFunction sinϕ cosϕ C τII P Pf 1
    let l := lambda sinϕ cosϕ sinΨ F ηve ηvp K dt h ps
    yieldFunction sinϕ cosϕ (C + h * dt * (l * ps)) (τII - ηve * l) (P + K * dt * sinΨ * l) Pf 1 =
      ηvp * l := by
  intro F l
  have hl : l * (ηve + ηvp + K * dt * sinΨ * sinϕ + h * cosϕ * dt * ps) = F := by
    simp only [l, lambda]; rw [mul_assoc, inv_mul_cancel₀ hD, mul_one]
  simp only [F, yieldFunction] at hl ⊢
  linear_combination -hl

end Real

end GeoParamsSpec.DruckerPrager

end
