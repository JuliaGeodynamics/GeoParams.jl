module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-!
# Constant elasticity

Specification of `ConstantElasticity` and `SetConstantElasticity` in
`src/Elasticity/Elasticity.jl`.

The constructor of `ConstantElasticity` throws an `ArgumentError` unless `G`, `Kb` and `E` are
positive and `-1 < ν ≤ 1/2`. At `ν = 1/2`, incompressible elasticity, `Kb` is `Inf`; real numbers
have no such value, so the theorems about `Kb` are for `ν < 1/2`. The time step `dt` is a call
argument. A theorem about a function that divides by it takes it positive: at `dt = 0` Julia returns
`Inf` or `NaN`. -/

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

/-- `compute_p(::ConstantElasticity, εvol; P_old, dt)` -/
def pressure (Kb εv P_old dt : α) : α := -Kb * dt * εv + P_old

/-- `dεvol_dp(::ConstantElasticity, P; dt)` -/
def dεvol_dp (Kb dt : α) : α := -(Kb * dt)⁻¹

/-- `dp_dεvol(::ConstantElasticity, εvol; dt)` -/
def dp_dεvol (Kb dt : α) : α := -Kb * dt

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
  let GK := G / Kb
  (G, (3 - 2 * GK) / (2 * (3 + GK)), Kb, 9 * G / (3 + GK))

end Generic

/-! ## Theorems over ℝ -/

section Real

variable {G Kb dt : ℝ}

/-- `compute_τII` inverts `compute_εII`; an invariant of the law. -/
theorem τII_εII (hG : 0 < G) (hdt : 0 < dt) (τ τ_old : ℝ) :
    τII G (εII G τ τ_old dt) τ_old dt = τ := by
  change 2 * G * dt * ((τ - τ_old) / (2 * G * dt)) + τ_old = τ
  field_simp; ring

/-- `compute_εII` inverts `compute_τII`; an invariant of the law. -/
theorem εII_τII (hG : 0 < G) (hdt : 0 < dt) (ε τ_old : ℝ) :
    εII G (τII G ε τ_old dt) τ_old dt = ε := by
  change (2 * G * dt * ε + τ_old - τ_old) / (2 * G * dt) = ε
  field_simp; ring

/-- `dεII_dτII` is the derivative of `compute_εII`; an invariant of the law. -/
theorem hasDerivAt_εII (_hG : 0 < G) (_hdt : 0 < dt) (τ_old τ : ℝ) :
    HasDerivAt (fun τ => εII G τ τ_old dt) (dεII_dτII G dt) τ := by
  have := ((hasDerivAt_id' τ).sub_const τ_old).div_const (2 * G * dt)
  exact this.congr_deriv (by change 1 / (2 * G * dt) = (2 * G * dt)⁻¹; ring)

/-- `dτII_dεII` is the derivative of `compute_τII`; an invariant of the law. Neither function
divides, so this holds at `dt = 0` too. -/
theorem hasDerivAt_τII (τ_old ε : ℝ) :
    HasDerivAt (fun ε => τII G ε τ_old dt) (dτII_dεII G dt) ε := by
  have := ((hasDerivAt_id' ε).const_mul (2 * G * dt)).add_const τ_old
  exact this.congr_deriv (by change 2 * G * dt * 1 = 2 * G * dt; ring)

/-- `compute_p` inverts `compute_εvol`, for a compressible material; an invariant of the law, and
the sign of the docstring of `compute_p`: "``P = -Kb·dt·εvol + P_old``". -/
theorem pressure_εvol (hK : 0 < Kb) (hdt : 0 < dt) (P P_old : ℝ) :
    pressure Kb (εvol Kb P P_old dt) P_old dt = P := by
  change -Kb * dt * (-(P - P_old) / (Kb * dt)) + P_old = P
  field_simp; ring

/-- `compute_εvol` inverts `compute_p`, for a compressible material; an invariant of the law. -/
theorem εvol_pressure (hK : 0 < Kb) (hdt : 0 < dt) (εv P_old : ℝ) :
    εvol Kb (pressure Kb εv P_old dt) P_old dt = εv := by
  change -(-Kb * dt * εv + P_old - P_old) / (Kb * dt) = εv
  field_simp; ring

/-- `dεvol_dp` is the derivative of `compute_εvol`, from its docstring: "the derivative of the
elastic volumetric strain with respect to pressure, ``∂εvol/∂P = -1/(Kb·dt)``". -/
theorem hasDerivAt_εvol (_hK : 0 < Kb) (_hdt : 0 < dt) (P_old P : ℝ) :
    HasDerivAt (fun P => εvol Kb P P_old dt) (dεvol_dp Kb dt) P := by
  have := ((hasDerivAt_id' P).sub_const P_old).neg.div_const (Kb * dt)
  exact this.congr_deriv (by change -1 / (Kb * dt) = -(Kb * dt)⁻¹; ring)

/-- `dp_dεvol` is the derivative of `compute_p`, from its docstring: "the derivative of pressure
with respect to the volumetric strain, ``∂P/∂εvol = -Kb·dt``". Neither function divides, so this
holds at `dt = 0` too. -/
theorem hasDerivAt_pressure (P_old εv : ℝ) :
    HasDerivAt (fun εv => pressure Kb εv P_old dt) (dp_dεvol Kb dt) εv := by
  have := ((hasDerivAt_id' εv).const_mul (-Kb * dt)).add_const P_old
  exact this.congr_deriv (by change -Kb * dt * 1 = -Kb * dt; ring)

variable {ν E : ℝ}

/-- `(Kb, ν)` gives the moduli that `(G, ν)` gives for the resulting `G`, from the docstring of
`SetConstantElasticity`: "setting elastic parameters by specifying 2 out of the 4 elastic
parameters". -/
theorem fromKbν_eq (hK : 0 < Kb) (hν : -1 < ν) (hν' : ν < 1 / 2) :
    fromKbν Kb ν = fromGν (fromKbν Kb ν).1 ν := by
  have h1 : 1 + ν ≠ 0 := by linarith
  have h2 : 1 - 2 * ν ≠ 0 := by linarith
  have h3 : 3 * Kb + 3 * Kb * (1 - 2 * ν) / (2 * (1 + ν)) = 9 * Kb / (2 * (1 + ν)) := by
    field_simp; ring
  simp only [fromKbν, fromGν, Prod.mk.injEq, true_and]
  constructor
  · field_simp
  · rw [h3]; field_simp

/-- `(E, ν)` gives the moduli that `(G, ν)` gives for the resulting `G`, from the docstring of
`SetConstantElasticity`: "setting elastic parameters by specifying 2 out of the 4 elastic
parameters". -/
theorem fromEν_eq (_hE : 0 < E) (hν : -1 < ν) (hν' : ν < 1 / 2) :
    fromEν E ν = fromGν (fromEν E ν).1 ν := by
  have h1 : 1 + ν ≠ 0 := by linarith
  have h2 : 1 - 2 * ν ≠ 0 := by linarith
  simp only [fromEν, fromGν, Prod.mk.injEq, true_and]
  constructor
  · field_simp
  · field_simp

/-- `(Kb, G)` gives the moduli that `(G, ν)` gives for the resulting `ν`, from the docstring of
`SetConstantElasticity`: "setting elastic parameters by specifying 2 out of the 4 elastic
parameters". -/
theorem fromKbG_eq (hK : 0 < Kb) (hG : 0 < G) :
    fromKbG Kb G = fromGν G (fromKbG Kb G).2.1 := by
  have h1 : 1 - 2 * ((3 - 2 * (G / Kb)) / (2 * (3 + G / Kb))) = 3 * G / (3 * Kb + G) := by
    field_simp; ring
  have h2 : 1 + (3 - 2 * (G / Kb)) / (2 * (3 + G / Kb)) = 9 * Kb / (2 * (3 * Kb + G)) := by
    field_simp; ring
  simp only [fromKbG, fromGν, Prod.mk.injEq, true_and]
  rw [h1, h2]
  constructor
  · field_simp; norm_num
  · field_simp

/-- Positive moduli `Kb` and `G` give a Poisson ratio in the range that the constructor accepts,
from the docstring of `ConstantElasticity`: "``-1 < ν ≤ 1/2``"; `1/2` is reached only by `Kb = Inf`.
-/
theorem fromKbG_ν_mem (hK : 0 < Kb) (hG : 0 < G) :
    -1 < (fromKbG Kb G).2.1 ∧ (fromKbG Kb G).2.1 < 1 / 2 := by
  have h0 : 0 < G / Kb := by positivity
  have h : 0 < 2 * (3 + G / Kb) := by positivity
  simp only [fromKbG]
  constructor
  · rw [lt_div_iff₀ h]; linarith
  · rw [div_lt_iff₀ h]; linarith

/-- With a positive modulus `x` and `-1 < ν < 1/2`, each of the pairs `(G, ν)`, `(Kb, ν)` and `(E,
ν)` gives positive moduli, which the constructor requires, from the docstring of
`SetConstantElasticity`: "The given moduli must be positive and ``-1 < ν ≤ 1/2``". -/
theorem moduli_pos {x : ℝ} (hx : 0 < x) (hν : -1 < ν) (hν' : ν < 1 / 2) :
    (0 < (fromGν x ν).1 ∧ 0 < (fromGν x ν).2.2.1 ∧ 0 < (fromGν x ν).2.2.2) ∧
    (0 < (fromKbν x ν).1 ∧ 0 < (fromKbν x ν).2.2.1 ∧ 0 < (fromKbν x ν).2.2.2) ∧
    (0 < (fromEν x ν).1 ∧ 0 < (fromEν x ν).2.2.1 ∧ 0 < (fromEν x ν).2.2.2) := by
  have h1 : 0 < 1 + ν := by linarith
  have h2 : 0 < 1 - 2 * ν := by linarith
  simp only [fromGν, fromKbν, fromEν]
  refine ⟨⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩, ?_, ?_, ?_⟩ <;> positivity

/-! ## Registered properties -/

theorem τII_εII_witness : ∃ (G dt : ℝ), 0 < G ∧ 0 < dt :=
  ⟨1, 1, one_pos, one_pos⟩
theorem εII_τII_witness : ∃ (G dt : ℝ), 0 < G ∧ 0 < dt := τII_εII_witness
theorem hasDerivAt_εII_witness : ∃ (G dt : ℝ), 0 < G ∧ 0 < dt := τII_εII_witness
theorem pressure_εvol_witness : ∃ (Kb dt : ℝ), 0 < Kb ∧ 0 < dt := τII_εII_witness
theorem εvol_pressure_witness : ∃ (Kb dt : ℝ), 0 < Kb ∧ 0 < dt := τII_εII_witness
theorem hasDerivAt_εvol_witness : ∃ (Kb dt : ℝ), 0 < Kb ∧ 0 < dt := τII_εII_witness
theorem fromKbν_eq_witness : ∃ (Kb ν : ℝ), 0 < Kb ∧ -1 < ν ∧ ν < 1 / 2 := ⟨1, 0, by norm_num⟩
theorem fromEν_eq_witness : ∃ (ν E : ℝ), 0 < E ∧ -1 < ν ∧ ν < 1 / 2 := ⟨0, 1, by norm_num⟩
theorem fromKbG_eq_witness : ∃ (G Kb : ℝ), 0 < Kb ∧ 0 < G := ⟨1, 1, one_pos, one_pos⟩
theorem fromKbG_ν_mem_witness : ∃ (G Kb : ℝ), 0 < Kb ∧ 0 < G := fromKbG_eq_witness
theorem moduli_pos_witness : ∃ (ν x : ℝ), 0 < x ∧ -1 < ν ∧ ν < 1 / 2 := fromEν_eq_witness

def entries : List Registry.Entry := [
  { thm := ``τII_εII, id := "elasticity-inverse-stress" },
  { thm := ``εII_τII, id := "elasticity-inverse-strain-rate" },
  { thm := ``hasDerivAt_εII, id := "elasticity-derivative-strain-rate" },
  { thm := ``hasDerivAt_τII, id := "elasticity-derivative-stress" },
  { thm := ``pressure_εvol, id := "elasticity-inverse-pressure" },
  { thm := ``εvol_pressure, id := "elasticity-inverse-volumetric-strain-rate" },
  { thm := ``hasDerivAt_εvol, id := "elasticity-derivative-volumetric-strain-rate" },
  { thm := ``hasDerivAt_pressure, id := "elasticity-derivative-pressure" },
  { thm := ``fromKbν_eq, id := "elasticity-moduli-from-kb-nu" },
  { thm := ``fromEν_eq, id := "elasticity-moduli-from-e-nu" },
  { thm := ``fromKbG_eq, id := "elasticity-moduli-from-kb-g" },
  { thm := ``fromKbG_ν_mem, id := "elasticity-poisson-ratio-range" },
  { thm := ``moduli_pos, id := "elasticity-moduli-positive" }]

end Real

end GeoParamsSpec.Elasticity

end
