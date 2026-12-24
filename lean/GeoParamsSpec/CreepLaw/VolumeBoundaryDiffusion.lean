module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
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

The constructor rejects the parameters outside `Params.Valid` with an `ArgumentError`. The grain
size `d` is the stored one, which the constructor requires to be positive, or a call argument; the
temperature is a call argument. The theorems take both positive. All four functions compute their
result again in `Float64` when a `Float32` evaluation leaves the normal range of the type. -/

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

/-- The parameters that the constructor accepts: either diffusion term may vanish, but not both.
`FT` and `FE` come from `CorrectionFactor`. -/
structure Params.Valid (a : Params ℝ) : Prop where
  D0v_nonneg : 0 ≤ a.D0v
  D0b_nonneg : 0 ≤ a.D0b
  δ_nonneg : 0 ≤ a.δ
  diffuses : 0 < a.D0v ∨ 0 < a.D0b ∧ 0 < a.δ
  Vm_pos : 0 < a.Vm
  R_pos : 0 < a.R
  FT_pos : 0 < a.FT
  FE_pos : 0 < a.FE

variable {a : Params ℝ} {T d : ℝ}

theorem coeff_def : coeff Real.pi a T d =
    42 * a.Vm * (a.D0v * Real.exp (-a.Qv / (a.R * T)) +
      Real.pi * a.δ / d * a.D0b * Real.exp (-a.Qb / (a.R * T))) * a.FT /
      (a.R * T * (d * d) * a.FE) := rfl

private theorem diffusivity_pos (ha : a.Valid) (hd : 0 < d) :
    0 < a.D0v * Real.exp (-a.Qv / (a.R * T)) +
      Real.pi * a.δ / d * a.D0b * Real.exp (-a.Qb / (a.R * T)) := by
  have := ha.D0v_nonneg; have := ha.D0b_nonneg; have := ha.δ_nonneg
  rcases ha.diffuses with h | ⟨h, h'⟩ <;> positivity

/-- The strain rate per unit stress is positive for every accepted law, also when one of the two
diffusion terms is switched off; an invariant of the law. -/
theorem coeff_pos (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) : 0 < coeff Real.pi a T d := by
  have := ha.Vm_pos; have := ha.R_pos; have := ha.FT_pos; have := ha.FE_pos
  have hD := diffusivity_pos (T := T) ha hd
  rw [coeff_def]; positivity

/-- `compute_τII` inverts `compute_εII`; an invariant of the law. -/
theorem τII_εII (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) (τ : ℝ) :
    τII Real.pi a (εII Real.pi a τ T d) T d = τ := by
  have := coeff_pos ha hT hd
  change coeff Real.pi a T d * τ / coeff Real.pi a T d = τ
  field_simp

/-- `compute_εII` inverts `compute_τII`; an invariant of the law. -/
theorem εII_τII (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) (ε : ℝ) :
    εII Real.pi a (τII Real.pi a ε T d) T d = ε := by
  have := coeff_pos ha hT hd
  change coeff Real.pi a T d * (ε / coeff Real.pi a T d) = ε
  field_simp

/-- The strain rate increases strictly with stress; an invariant of the law. -/
theorem εII_strictMono (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) :
    StrictMono (fun τ => εII Real.pi a τ T d) := fun _ _ h =>
  mul_lt_mul_of_pos_left h (coeff_pos ha hT hd)

/-- `dεII_dτII` is the derivative of `compute_εII`; an invariant of the law. -/
theorem hasDerivAt_εII (_ha : a.Valid) (_hT : 0 < T) (_hd : 0 < d) (τ : ℝ) :
    HasDerivAt (fun τ => εII Real.pi a τ T d) (dεII_dτII Real.pi a T d) τ := by
  have := (hasDerivAt_id' τ).const_mul (coeff Real.pi a T d)
  exact this.congr_deriv (by change coeff Real.pi a T d * 1 = coeff Real.pi a T d; ring)

/-- `dτII_dεII` is the derivative of `compute_τII`; an invariant of the law. -/
theorem hasDerivAt_τII (_ha : a.Valid) (_hT : 0 < T) (_hd : 0 < d) (ε : ℝ) :
    HasDerivAt (fun ε => τII Real.pi a ε T d) (dτII_dεII Real.pi a T d) ε := by
  have := (hasDerivAt_id' ε).div_const (coeff Real.pi a T d)
  exact this.congr_deriv (by change 1 / coeff Real.pi a T d = (coeff Real.pi a T d)⁻¹; ring)

/-- The viscosity of the docstring: "with `AxialCompression` [...] ``ε̇_II = τ_II/(2η)`` with ``η =
R T d² / (126 V_m (D_{0,v} e^{-Q_v/RT} + π δ / d D_{0,b} e^{-Q_b/RT}))``". The two hypotheses on
`FT` and `FE` are the values of `CorrectionFactor(AxialCompression)`. -/
theorem εII_axial (ha : a.Valid) (hT : 0 < T) (hd : 0 < d) (hFT : a.FT = √3) (hFE : a.FE = 2 / √3)
    (τ : ℝ) :
    εII Real.pi a τ T d = τ / (2 * (a.R * T * d ^ 2 / (126 * a.Vm *
      (a.D0v * Real.exp (-a.Qv / (a.R * T)) +
        Real.pi * a.δ / d * a.D0b * Real.exp (-a.Qb / (a.R * T)))))) := by
  have := ha.R_pos; have := ha.Vm_pos
  have hD := diffusivity_pos (T := T) ha hd
  have h3 : √(3 : ℝ) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h3' : 0 < √(3 : ℝ) := by positivity
  change coeff Real.pi a T d * τ = _
  rw [coeff_def, hFT, hFE]
  generalize a.D0v * Real.exp (-a.Qv / (a.R * T)) +
    Real.pi * a.δ / d * a.D0b * Real.exp (-a.Qb / (a.R * T)) = D at hD ⊢
  field_simp
  rw [h3]; ring

/-! ## Registered properties -/

/-- The defaults with `Apparatus = AxialCompression`. -/
private noncomputable def sample : Params ℝ :=
  ⟨9.1e-4, 59.4e3, 6.0e-4, 49.0e3, 9.04e-10, 1.97e-5, 8.3145, √3, 2 / √3⟩

private theorem sample_valid : sample.Valid where
  D0v_nonneg := by norm_num [sample]
  D0b_nonneg := by norm_num [sample]
  δ_nonneg := by norm_num [sample]
  diffuses := by norm_num [sample]
  Vm_pos := by norm_num [sample]
  R_pos := by norm_num [sample]
  FT_pos := by simp [sample]
  FE_pos := by simp [sample]

theorem coeff_pos_witness : ∃ (a : Params ℝ) (T d : ℝ), a.Valid ∧ 0 < T ∧ 0 < d :=
  ⟨sample, 250, 1e-3, sample_valid, by norm_num, by norm_num⟩

theorem τII_εII_witness : ∃ (a : Params ℝ) (T d : ℝ), a.Valid ∧ 0 < T ∧ 0 < d :=
  ⟨sample, 250, 1e-3, sample_valid, by norm_num, by norm_num⟩

theorem εII_τII_witness : ∃ (a : Params ℝ) (T d : ℝ), a.Valid ∧ 0 < T ∧ 0 < d := τII_εII_witness

theorem εII_strictMono_witness : ∃ (a : Params ℝ) (T d : ℝ), a.Valid ∧ 0 < T ∧ 0 < d :=
  coeff_pos_witness

theorem hasDerivAt_εII_witness : ∃ (a : Params ℝ) (T d : ℝ), a.Valid ∧ 0 < T ∧ 0 < d :=
  τII_εII_witness

theorem hasDerivAt_τII_witness : ∃ (a : Params ℝ) (T d : ℝ), a.Valid ∧ 0 < T ∧ 0 < d :=
  τII_εII_witness

theorem εII_axial_witness : ∃ (a : Params ℝ) (T d : ℝ),
    a.Valid ∧ 0 < T ∧ 0 < d ∧ a.FT = √3 ∧ a.FE = 2 / √3 :=
  ⟨sample, 250, 1e-3, sample_valid, by norm_num, by norm_num, rfl, rfl⟩

def entries : List Registry.Entry := [
  { thm := ``coeff_pos, id := "volumeboundarydiffusion-positive" },
  { thm := ``τII_εII, id := "volumeboundarydiffusion-inverse-stress" },
  { thm := ``εII_τII, id := "volumeboundarydiffusion-inverse-strain-rate" },
  { thm := ``εII_strictMono, id := "volumeboundarydiffusion-increasing" },
  { thm := ``hasDerivAt_εII, id := "volumeboundarydiffusion-derivative-strain-rate" },
  { thm := ``hasDerivAt_τII, id := "volumeboundarydiffusion-derivative-stress" },
  { thm := ``εII_axial, id := "volumeboundarydiffusion-axial-viscosity" }]

end GeoParamsSpec.VolumeBoundaryDiffusion
