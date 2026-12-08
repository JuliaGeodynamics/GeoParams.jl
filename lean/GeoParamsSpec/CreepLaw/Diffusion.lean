module

public import GeoParamsSpec.CreepLaw.Dislocation

/-!
# Diffusion creep

Specification of `DiffusionCreep` in `src/CreepLaw/DiffusionCreep.jl`:

  ε̇ = A (τ F_T)ⁿ fʳ dᵖ exp(-(E + P V) / (R T)) / F_E

With the grain-size factor `dᵖ` folded into `A`, this is dislocation creep, so
every theorem is transferred from `GeoParamsSpec.Dislocation`.
-/

@[expose] public section

namespace GeoParamsSpec.Diffusion

open Scalar

structure Params (α : Type) where
  n : α
  r : α
  p : α
  A : α
  E : α
  V : α
  R : α
  FT : α
  FE : α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::DiffusionCreep, τ; T, P, f, d)` -/
def εII (q : Params α) (τ T P f d : α) : α :=
  q.A * rpow (τ * q.FT) q.n * rpow f q.r * rpow d q.p *
    exp (-(q.E + P * q.V) / (q.R * T)) / q.FE

/-- `compute_τII(::DiffusionCreep, ε; T, P, f, d)` -/
def τII (q : Params α) (ε T P f d : α) : α :=
  rpow q.A (-q.n⁻¹) * rpow (ε * q.FE) q.n⁻¹ * rpow f (-(q.r * q.n⁻¹)) *
    rpow d (-(q.p * q.n⁻¹)) * exp ((q.E + P * q.V) / (q.n * q.R * T)) / q.FT

/-- `dεII_dτII(::DiffusionCreep, τ; T, P, f, d)` -/
def dεII_dτII (q : Params α) (τ T P f d : α) : α :=
  rpow (τ * q.FT) (q.n - 1) * rpow f q.r * rpow d q.p * q.A * q.FT * q.n *
    exp ((-q.E - P * q.V) / (q.R * T)) * q.FE⁻¹

/-- `dτII_dεII(::DiffusionCreep, ε; T, P, f, d)` -/
def dτII_dεII (q : Params α) (ε T P f d : α) : α :=
  q.FE * rpow q.A (-q.n⁻¹) * rpow f (-(q.r * q.n⁻¹)) * rpow d (-(q.p * q.n⁻¹)) *
    rpow (ε * q.FE) (q.n⁻¹ - 1) * exp ((q.E + P * q.V) / (q.n * q.R * T)) / (q.FT * q.n)

end Generic

/-- Dislocation creep with `A dᵖ` as its prefactor. -/
noncomputable def Params.toDislocation (q : Params ℝ) (d : ℝ) : Dislocation.Params ℝ :=
  { n := q.n, r := q.r, A := q.A * d ^ q.p, E := q.E, V := q.V, R := q.R,
    FT := q.FT, FE := q.FE }

structure Params.Valid (q : Params ℝ) : Prop where
  n_pos : 0 < q.n
  A_pos : 0 < q.A
  FT_pos : 0 < q.FT
  FE_pos : 0 < q.FE

variable {q : Params ℝ} {T P f d : ℝ}

theorem Params.Valid.toDislocation (hq : q.Valid) (hd : 0 < d) : (q.toDislocation d).Valid :=
  ⟨hq.n_pos, mul_pos hq.A_pos (Real.rpow_pos_of_pos hd _), hq.FT_pos, hq.FE_pos⟩

theorem εII_eq (τ : ℝ) : εII q τ T P f d = Dislocation.εII (q.toDislocation d) τ T P f := by
  rw [Dislocation.εII_def]
  simp only [εII, Params.toDislocation]
  change q.A * (τ * q.FT) ^ q.n * f ^ q.r * d ^ q.p * Real.exp _ / q.FE = _
  ring

theorem dεII_dτII_eq (τ : ℝ) :
    dεII_dτII q τ T P f d = Dislocation.dεII_dτII (q.toDislocation d) τ T P f := by
  rw [Dislocation.dεII_dτII_def]
  simp only [Params.toDislocation]
  change (τ * q.FT) ^ (q.n - 1) * f ^ q.r * d ^ q.p * q.A * q.FT * q.n *
    Real.exp ((-q.E - P * q.V) / (q.R * T)) * q.FE⁻¹ = _
  rw [mul_comm τ q.FT, show -q.E - P * q.V = -(q.E + P * q.V) by ring]
  ring

private theorem prefactor_rpow (hq : q.Valid) (hd : 0 < d) :
    (q.A * d ^ q.p) ^ (-q.n⁻¹) = q.A ^ (-q.n⁻¹) * d ^ (-(q.p * q.n⁻¹)) := by
  rw [Real.mul_rpow hq.A_pos.le (Real.rpow_nonneg hd.le _), ← Real.rpow_mul hd.le]
  ring_nf

theorem τII_eq (hq : q.Valid) (hd : 0 < d) (ε : ℝ) :
    τII q ε T P f d = Dislocation.τII (q.toDislocation d) ε T P f := by
  rw [Dislocation.τII_def]
  simp only [Params.toDislocation]
  rw [prefactor_rpow hq hd]
  change q.A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * f ^ (-(q.r * q.n⁻¹)) *
    d ^ (-(q.p * q.n⁻¹)) * Real.exp _ / q.FT = _
  ring

theorem dτII_dεII_eq (hq : q.Valid) (hd : 0 < d) (ε : ℝ) :
    dτII_dεII q ε T P f d = Dislocation.dτII_dεII (q.toDislocation d) ε T P f := by
  rw [Dislocation.dτII_dεII_def]
  simp only [Params.toDislocation]
  rw [prefactor_rpow hq hd, show q.R * T * q.n = q.n * q.R * T by ring]
  change q.FE * q.A ^ (-q.n⁻¹) * f ^ (-(q.r * q.n⁻¹)) * d ^ (-(q.p * q.n⁻¹)) *
    (ε * q.FE) ^ (q.n⁻¹ - 1) * Real.exp _ / (q.FT * q.n) = _
  ring

theorem εII_pos (hq : q.Valid) (hf : 0 < f) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    0 < εII q τ T P f d := by
  rw [εII_eq]; exact Dislocation.εII_pos (hq.toDislocation hd) hf hτ

/-- Strain rate increases strictly with stress. -/
theorem εII_strictMonoOn (hq : q.Valid) (hf : 0 < f) (hd : 0 < d) :
    StrictMonoOn (fun τ => εII q τ T P f d) (Set.Ioi 0) := by
  simp only [εII_eq]; exact Dislocation.εII_strictMonoOn (hq.toDislocation hd) hf

/-- `compute_τII` inverts `compute_εII`. -/
theorem εII_τII (hq : q.Valid) (hf : 0 < f) (hd : 0 < d) {ε : ℝ} (hε : 0 < ε) :
    εII q (τII q ε T P f d) T P f d = ε := by
  rw [εII_eq, τII_eq hq hd]; exact Dislocation.εII_τII (hq.toDislocation hd) hf hε

/-- `compute_εII` inverts `compute_τII`. -/
theorem τII_εII (hq : q.Valid) (hf : 0 < f) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    τII q (εII q τ T P f d) T P f d = τ := by
  rw [εII_eq, τII_eq hq hd]; exact Dislocation.τII_εII (hq.toDislocation hd) hf hτ

/-- `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (hq : q.Valid) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    HasDerivAt (fun τ => εII q τ T P f d) (dεII_dτII q τ T P f d) τ := by
  simp only [εII_eq, dεII_dτII_eq]; exact Dislocation.hasDerivAt_εII (hq.toDislocation hd) hτ

/-- `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate. -/
theorem hasDerivAt_τII (hq : q.Valid) (hd : 0 < d) {ε : ℝ} (hε : 0 < ε) :
    HasDerivAt (fun ε => τII q ε T P f d) (dτII_dεII q ε T P f d) ε := by
  simp only [τII_eq hq hd, dτII_dεII_eq hq hd]
  exact Dislocation.hasDerivAt_τII (hq.toDislocation hd) hε

end GeoParamsSpec.Diffusion

end
