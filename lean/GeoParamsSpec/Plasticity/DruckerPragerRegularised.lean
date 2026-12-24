module

public import GeoParamsSpec.Plasticity.DruckerPrager
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add

/-!
# Regularized Drucker–Prager plasticity

Specification of `DruckerPrager_regularised` in `src/Plasticity/DruckerPrager_regularised.jl`, whose
yield stress grows with the plastic strain rate. The gradient `∂Q∂τ` is the method that it shares
with `DruckerPrager`, modeled in `GeoParamsSpec.Plasticity.DruckerPrager`.

The law has no branches in `P` and `τII`. The flow potential `Q` is documented but has no Julia
function; `flowPotential` transcribes the docstring.
-/

@[expose] public section

namespace GeoParamsSpec.DruckerPragerRegularised

open Scalar TensorAlgebra

section Generic

variable {α : Type} [Scalar α]

/-- Fields of a `DruckerPrager_regularised` that the calculation routines use. -/
structure Law (α : Type) where
  sinϕ : α
  cosϕ : α
  sinΨ : α
  ηvp : α

/-- What the softening laws give at the accumulated strain `EII`: `sincosd(softening_ϕ(EII, ϕ))` and
`softening_C(EII, C)`. -/
structure Softened (α : Type) where
  sinϕ : α
  cosϕ : α
  C : α

/-- Sine and cosine of the friction angle in effect: of the stored one at zero strain. -/
def friction (l : Law α) (s : Softened α) (EII : α) : α × α :=
  if isZero EII then (l.sinϕ, l.cosϕ) else (s.sinϕ, s.cosϕ)

/-- `∂Q∂τII(::DruckerPrager_regularised, τII)` -/
def dQdτII : α := 1 / 2

/-- `compute_yieldfunction(::DruckerPrager_regularised; P, τII, Pf, λ, EII, perturbation_C)` -/
def yieldFunction (l : Law α) (s : Softened α) (EII pert P τII Pf lam : α) : α :=
  let C := s.C * pert
  let f := friction l s EII
  let rate := lam * dQdτII
  τII - f.2 * C - f.1 * (P - Pf) - 2 * l.ηvp * rate

/-- `∂F∂τII(::DruckerPrager_regularised, τII)` -/
def dFdτII : α := 1

/-- `∂F∂P(::DruckerPrager_regularised, P; EII)` -/
def dFdP (l : Law α) (s : Softened α) (EII : α) : α := -(friction l s EII).1

/-- `∂F∂λ(::DruckerPrager_regularised, τII)` -/
def dFdlam (l : Law α) : α := -(2 * l.ηvp * dQdτII)

/-- `∂Q∂P(::DruckerPrager_regularised, args)` -/
def dQdP (l : Law α) : α := -l.sinΨ

/-- `Q = τII - sin(Ψ) (P - Pf)` of the docstring. -/
def flowPotential (l : Law α) (P τII Pf : α) : α := τII - l.sinΨ * (P - Pf)

/-- `compute_εII(::DruckerPrager_regularised, λdot, τII, args)` -/
def plasticInvariant (l : Law α) (s : Softened α) (EII pert P Pf lam τII : α) : α :=
  if lt 0 (yieldFunction l s EII pert P τII Pf lam) then lam * dQdτII else 0

end Generic

/-! ## Theorems over ℝ -/

section Real

variable (l : Law ℝ) (s : Softened ℝ) (EII pert : ℝ)

/-- "F = τII - cos(ϕ) C - sin(ϕ) (P - Pf) - 2 η_vp ε̇pl", with ε̇pl "= λ̇/2 the invariant of the
plastic strain rate": the yield function is that of Drucker-Prager plasticity minus twice the
regularization viscosity times the second invariant of the tensor `λ̇ ∂Q/∂τ`, whose shear
components are half the engineering ones of `∂Q∂τ`. `λ̇ ≥ 0` in plastic flow, and at zero stress
`∂Q∂τ` is zero by convention. -/
theorem yieldFunction_eq_overstress {xx yy zz yz xz xy lam : ℝ} (hl : 0 ≤ lam)
    (hτ : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0) (P Pf : ℝ) :
    let τII := secondInvariantVoigt3 xx yy zz yz xz xy
    let g := DruckerPrager.dQdτ3 xx yy zz yz xz xy
    let f := friction l s EII
    yieldFunction l s EII pert P τII Pf lam =
      DruckerPrager.yieldFunction f.1 f.2 s.C τII P Pf pert -
        2 * l.ηvp * secondInvariantVoigt3 (lam * g.1) (lam * g.2.1) (lam * g.2.2.1)
          (lam * g.2.2.2.1 / 2) (lam * g.2.2.2.2.1 / 2) (lam * g.2.2.2.2.2 / 2) := by
  have hsq : secondInvariantVoigt3 xx yy zz yz xz xy * secondInvariantVoigt3 xx yy zz yz xz xy =
      (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz := by
    rw [secondInvariantVoigt3_eq]
    refine Real.mul_self_sqrt ?_
    nlinarith [mul_self_nonneg xx, mul_self_nonneg yy, mul_self_nonneg zz, mul_self_nonneg xy,
      mul_self_nonneg yz, mul_self_nonneg xz]
  simp only [yieldFunction, DruckerPrager.yieldFunction, DruckerPrager.dQdτ3,
    DruckerPrager.divideByInvariant, Scalar.isZero_real, hτ, decide_false, Bool.false_eq_true,
    ite_false, dQdτII]
  generalize secondInvariantVoigt3 xx yy zz yz xz xy = I at *
  rw [secondInvariantVoigt3_eq]
  congr 2
  change _ = Real.sqrt _
  rw [eq_comm, ← Real.sqrt_mul_self (show 0 ≤ lam * (1 / 2) by positivity)]
  congr 1
  field_simp
  linear_combination -2 * lam ^ 2 * hsq

theorem yieldFunction_eq_overstress_witness :
    ∃ (_l : Law ℝ) (_s : Softened ℝ) (_EII _pert xx yy zz yz xz xy lam : ℝ), 0 ≤ lam ∧
      secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0 :=
  ⟨⟨1 / 2, 4 / 5, 0, 1e20⟩, ⟨1 / 2, 4 / 5, 1e7⟩, 0, 1, 0, 0, 0, 0, 0, 1, 1e-15, by norm_num, by
    rw [secondInvariantVoigt3_eq, Ne, secondInvariant3_eq_zero]; norm_num⟩

/-- "Returns the derivative of the yield function `F`" with respect to the pressure, the second
invariant of the deviatoric stress and the plastic multiplier, at any accumulated strain. -/
theorem yieldFunction_hasDerivAt (P τII Pf lam : ℝ) :
    HasDerivAt (fun p => yieldFunction l s EII pert p τII Pf lam) (dFdP l s EII) P ∧
      HasDerivAt (fun t => yieldFunction l s EII pert P t Pf lam) dFdτII τII ∧
      HasDerivAt (fun x => yieldFunction l s EII pert P τII Pf x) (dFdlam l) lam := by
  simp only [yieldFunction, dFdP, dFdτII, dFdlam]
  refine ⟨?_, ?_, ?_⟩
  · simpa using ((((hasDerivAt_id' P).sub_const Pf).const_mul (friction l s EII).1).const_sub
      (τII - (friction l s EII).2 * (s.C * pert))).sub_const (2 * l.ηvp * (lam * dQdτII))
  · exact (((hasDerivAt_id' τII).sub_const _).sub_const _).sub_const _
  · convert (((hasDerivAt_id' lam).mul_const (dQdτII : ℝ)).const_mul (2 * l.ηvp)).const_sub _
      using 1
    ring

/-- "Returns the derivative of the plastic flow potential `Q` with respect to pressure" and "half
the derivative [...] with respect to the second invariant of the deviatoric stress", for the
documented "Q = τII - sin(Ψ) (P - Pf)" and any dilation angle. -/
theorem flowPotential_hasDerivAt (P τII Pf : ℝ) :
    HasDerivAt (fun p => flowPotential l p τII Pf) (dQdP l) P ∧
      HasDerivAt (fun t => flowPotential l P t Pf) (2 * dQdτII) τII := by
  simp only [flowPotential, dQdP, dQdτII]
  refine ⟨?_, ?_⟩
  · simpa using (((hasDerivAt_id' P).sub_const Pf).const_mul l.sinΨ).const_sub τII
  · convert (hasDerivAt_id' τII).sub_const (l.sinΨ * (P - Pf)) using 1
    norm_num

/-- "Returns the invariant λ̇/2 of the plastic strain rate [...] or zero unless the yield function
is positive at the stress `τII`, the multiplier `λdot`": the rate is `λ̇/2` as long as the
regularization stress `η_vp λ̇` is less than the amount by which the stress exceeds the
Drucker-Prager yield stress, and zero from there on. -/
theorem plasticInvariant_eq (P Pf lam τII : ℝ) :
    let f := friction l s EII
    plasticInvariant l s EII pert P Pf lam τII =
      if l.ηvp * lam < DruckerPrager.yieldFunction f.1 f.2 s.C τII P Pf pert then lam / 2
      else 0 := by
  simp only [plasticInvariant, Scalar.lt_real, decide_eq_true_eq, yieldFunction, dQdτII,
    DruckerPrager.yieldFunction]
  refine if_congr ?_ (by ring) rfl
  constructor <;> intro _ <;> linarith

end Real

def entries : List Registry.Entry := [
  { thm := ``yieldFunction_eq_overstress, id := "druckerpragerregularised-overstress" },
  { thm := ``yieldFunction_hasDerivAt, id := "druckerpragerregularised-yield-derivatives" },
  { thm := ``flowPotential_hasDerivAt, id := "druckerpragerregularised-potential-derivatives" },
  { thm := ``plasticInvariant_eq, id := "druckerpragerregularised-strain-rate" }]

end GeoParamsSpec.DruckerPragerRegularised

end
