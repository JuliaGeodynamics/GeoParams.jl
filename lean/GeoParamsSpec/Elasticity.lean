module

public import GeoParamsSpec.Scalar
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Constant elasticity

Specification of `ConstantElasticity` and `SetConstantElasticity` in
`src/Elasticity/Elasticity.jl`.
-/

@[expose] public section

namespace GeoParamsSpec.Elasticity

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::ConstantElasticity, τII; τII_old, dt)` -/
def εII (G τII τII_old dt : α) : α := (τII - τII_old) / (2 * G * dt)

/-- `compute_τII(::ConstantElasticity, εII; τII_old, dt)` -/
def τII (G εII τII_old dt : α) : α := 2 * G * dt * εII + τII_old

/-- `dεII_dτII(::ConstantElasticity, τII; dt)` -/
def dεII_dτII (G dt : α) : α := (2 * G * dt)⁻¹

/-- `dτII_dεII(::ConstantElasticity, εII; dt)` -/
def dτII_dεII (G dt : α) : α := 2 * G * dt

/-- `compute_εvol(::ConstantElasticity, P; P_old, dt)` -/
def εvol (Kb P P_old dt : α) : α := -(P - P_old) / (Kb * dt)

/-- `SetConstantElasticity(; G, ν)` as `(G, ν, Kb, E)`. -/
def fromGν (G ν : α) : α × α × α × α :=
  (G, ν, 2 * G * (1 + ν) / (3 * (1 - 2 * ν)), 2 * G * (1 + ν))

/-- `SetConstantElasticity(; Kb, ν)` as `(G, ν, Kb, E)`. -/
def fromKbν (Kb ν : α) : α × α × α × α :=
  let G := 3 * Kb * (1 - 2 * ν) / (2 * (1 + ν))
  (G, ν, Kb, 9 * Kb * G / (3 * Kb + G))

/-- `SetConstantElasticity(; E, ν)` as `(G, ν, Kb, E)`. -/
def fromEν (E ν : α) : α × α × α × α :=
  (E / (2 * (1 + ν)), ν, E / (3 * (1 - 2 * ν)), E)

/-- `SetConstantElasticity(; Kb, G)` as `(G, ν, Kb, E)`. -/
def fromKbG (Kb G : α) : α × α × α × α :=
  (G, (3 * Kb - 2 * G) / (2 * (3 * Kb + G)), Kb, 9 * Kb * G / (3 * Kb + G))

end Generic

/-! ## Theorems over ℝ -/

section Real

variable {G dt : ℝ}

theorem τII_εII (h : 2 * G * dt ≠ 0) (τ τ_old : ℝ) : τII G (εII G τ τ_old dt) τ_old dt = τ := by
  have hG : G ≠ 0 := by rintro rfl; simp at h
  have hdt : dt ≠ 0 := by rintro rfl; simp at h
  change 2 * G * dt * ((τ - τ_old) / (2 * G * dt)) + τ_old = τ
  field_simp; ring

theorem εII_τII (h : 2 * G * dt ≠ 0) (ε τ_old : ℝ) : εII G (τII G ε τ_old dt) τ_old dt = ε := by
  have hG : G ≠ 0 := by rintro rfl; simp at h
  have hdt : dt ≠ 0 := by rintro rfl; simp at h
  change (2 * G * dt * ε + τ_old - τ_old) / (2 * G * dt) = ε
  field_simp; ring

theorem hasDerivAt_εII (τ_old τ : ℝ) :
    HasDerivAt (fun τ => εII G τ τ_old dt) (dεII_dτII G dt) τ := by
  have := ((hasDerivAt_id' τ).sub_const τ_old).div_const (2 * G * dt)
  exact this.congr_deriv (by change 1 / (2 * G * dt) = (2 * G * dt)⁻¹; ring)

theorem hasDerivAt_τII (τ_old ε : ℝ) :
    HasDerivAt (fun ε => τII G ε τ_old dt) (dτII_dεII G dt) ε := by
  have := ((hasDerivAt_id' ε).const_mul (2 * G * dt)).add_const τ_old
  exact this.congr_deriv (by change 2 * G * dt * 1 = 2 * G * dt; ring)

variable {G ν Kb : ℝ}

/-- Each way of setting two moduli gives the moduli set by its `(G, ν)`. -/
theorem fromKbν_eq (hν : -1 < ν) (hν' : ν < 1 / 2) (Kb : ℝ) :
    fromKbν Kb ν = fromGν (fromKbν Kb ν).1 ν := by
  have h1 : 1 + ν ≠ 0 := by linarith
  have h2 : 1 - 2 * ν ≠ 0 := by linarith
  have h3 : 3 * Kb + 3 * Kb * (1 - 2 * ν) / (2 * (1 + ν)) = 9 * Kb / (2 * (1 + ν)) := by
    field_simp; ring
  simp only [fromKbν, fromGν, Prod.mk.injEq, true_and]
  constructor
  · field_simp
  · rcases eq_or_ne Kb 0 with rfl | hK
    · simp
    rw [h3]; field_simp

theorem fromEν_eq (hν : -1 < ν) (hν' : ν < 1 / 2) (E : ℝ) :
    fromEν E ν = fromGν (fromEν E ν).1 ν := by
  have h1 : 1 + ν ≠ 0 := by linarith
  have h2 : 1 - 2 * ν ≠ 0 := by linarith
  simp only [fromEν, fromGν, Prod.mk.injEq, true_and]
  constructor
  · field_simp
  · field_simp

theorem fromKbG_eq (hKb : 0 < Kb) (hG : 0 < G) :
    fromKbG Kb G = fromGν G (fromKbG Kb G).2.1 := by
  have h : 3 * Kb + G ≠ 0 := by positivity
  have hG0 : G ≠ 0 := hG.ne'
  have h1 : 1 - 2 * ((3 * Kb - 2 * G) / (2 * (3 * Kb + G))) = 3 * G / (3 * Kb + G) := by
    field_simp; ring
  have h2 : 1 + (3 * Kb - 2 * G) / (2 * (3 * Kb + G)) = 9 * Kb / (2 * (3 * Kb + G)) := by
    field_simp; ring
  simp only [fromKbG, fromGν, Prod.mk.injEq, true_and]
  rw [h1, h2]
  constructor
  · field_simp; norm_num
  · field_simp

/-- `SetConstantElasticity(; Kb, G)` gives `-1 < ν < 1/2` for positive moduli. -/
theorem fromKbG_ν_mem (hKb : 0 < Kb) (hG : 0 < G) :
    -1 < (fromKbG Kb G).2.1 ∧ (fromKbG Kb G).2.1 < 1 / 2 := by
  have h : 0 < 2 * (3 * Kb + G) := by positivity
  simp only [fromKbG]
  constructor
  · rw [lt_div_iff₀ h]; linarith
  · rw [div_lt_iff₀ h]; linarith

end Real

end GeoParamsSpec.Elasticity

end
