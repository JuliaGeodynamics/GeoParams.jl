module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.Calculus.Deriv.Mul

/-!
# Volume and grain-boundary diffusion creep

Specification of `VolumeBoundaryDiffusionCreep` in
`src/CreepLaw/VolumeBoundaryDiffusionCreep.jl`, a linear law ε̇ = C τ with

  C = 42 V_m F_T (D_{0,v} e^{-Q_v/RT} + π δ / d D_{0,b} e^{-Q_b/RT}) / (F_E R T d²).

`π` is an argument so that the same definition evaluates in `Float`; the
theorems take `π = Real.pi`.
-/

@[expose] public section

namespace GeoParamsSpec.VolumeBoundaryDiffusion

open Scalar

structure Params (α : Type) where
  D0v : α
  Qv : α
  D0b : α
  Qb : α
  δ : α
  Vm : α
  R : α
  FT : α
  FE : α

section Generic

variable {α : Type} [Scalar α]

/-- `_volume_boundary_diffusion_coefficient` -/
def coeff (pi : α) (a : Params α) (T d : α) : α :=
  let RT := a.R * T
  let D := a.D0v * exp (-a.Qv / RT) + pi * a.δ / d * a.D0b * exp (-a.Qb / RT)
  42 * a.Vm * D * a.FT / (RT * (d * d) * a.FE)

/-- `compute_εII(::VolumeBoundaryDiffusionCreep, τ; T, d)` -/
def εII (pi : α) (a : Params α) (τ T d : α) : α := coeff pi a T d * τ

/-- `compute_τII(::VolumeBoundaryDiffusionCreep, ε; T, d)` -/
def τII (pi : α) (a : Params α) (ε T d : α) : α := ε / coeff pi a T d

/-- `dεII_dτII(::VolumeBoundaryDiffusionCreep, τ; T, d)` -/
def dεII_dτII (pi : α) (a : Params α) (T d : α) : α := coeff pi a T d

/-- `dτII_dεII(::VolumeBoundaryDiffusionCreep, ε; T, d)` -/
def dτII_dεII (pi : α) (a : Params α) (T d : α) : α := (coeff pi a T d)⁻¹

end Generic

structure Params.Valid (a : Params ℝ) : Prop where
  D0v_pos : 0 < a.D0v
  D0b_pos : 0 < a.D0b
  δ_pos : 0 < a.δ
  Vm_pos : 0 < a.Vm
  R_pos : 0 < a.R
  FT_pos : 0 < a.FT
  FE_pos : 0 < a.FE

variable {a : Params ℝ} {T d : ℝ}

theorem coeff_def : coeff Real.pi a T d =
    42 * a.Vm * (a.D0v * Real.exp (-a.Qv / (a.R * T)) +
      Real.pi * a.δ / d * a.D0b * Real.exp (-a.Qb / (a.R * T))) * a.FT /
      (a.R * T * (d * d) * a.FE) := rfl

theorem coeff_pos (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) : 0 < coeff Real.pi a T d := by
  have := ha.D0v_pos; have := ha.D0b_pos; have := ha.δ_pos; have := ha.Vm_pos
  have := ha.R_pos; have := ha.FT_pos; have := ha.FE_pos
  rw [coeff_def]; positivity

theorem τII_εII (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) (τ : ℝ) :
    τII Real.pi a (εII Real.pi a τ T d) T d = τ := by
  have := coeff_pos ha hT hd
  change coeff Real.pi a T d * τ / coeff Real.pi a T d = τ
  field_simp

theorem εII_τII (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) (ε : ℝ) :
    εII Real.pi a (τII Real.pi a ε T d) T d = ε := by
  have := coeff_pos ha hT hd
  change coeff Real.pi a T d * (ε / coeff Real.pi a T d) = ε
  field_simp

theorem εII_strictMono (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) :
    StrictMono (fun τ => εII Real.pi a τ T d) := fun _ _ h =>
  mul_lt_mul_of_pos_left h (coeff_pos ha hT hd)

theorem hasDerivAt_εII (τ : ℝ) :
    HasDerivAt (fun τ => εII Real.pi a τ T d) (dεII_dτII Real.pi a T d) τ := by
  have := (hasDerivAt_id' τ).const_mul (coeff Real.pi a T d)
  exact this.congr_deriv (by change coeff Real.pi a T d * 1 = coeff Real.pi a T d; ring)

theorem hasDerivAt_τII (ε : ℝ) :
    HasDerivAt (fun ε => τII Real.pi a ε T d) (dτII_dεII Real.pi a T d) ε := by
  have := (hasDerivAt_id' ε).div_const (coeff Real.pi a T d)
  exact this.congr_deriv (by change 1 / coeff Real.pi a T d = (coeff Real.pi a T d)⁻¹; ring)

end GeoParamsSpec.VolumeBoundaryDiffusion
