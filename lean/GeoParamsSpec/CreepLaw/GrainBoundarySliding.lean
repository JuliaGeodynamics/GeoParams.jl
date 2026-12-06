module

public import GeoParamsSpec.CreepLaw.Diffusion

/-!
# Grain boundary sliding

Specification of `GrainBoundarySliding` in `src/CreepLaw/GrainBoundarySliding.jl`:

  ε̇ = A (τ F_T)ⁿ dᵖ exp(-(E + P V) / (R T)) / F_E

This is diffusion creep without a fugacity term (`r = 0`, `f = 1`), so every
theorem is transferred from `GeoParamsSpec.Diffusion`.
-/

@[expose] public section

namespace GeoParamsSpec.GBS

open Scalar

structure Params (α : Type) where
  n : α
  p : α
  A : α
  E : α
  V : α
  R : α
  FT : α
  FE : α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::GrainBoundarySliding, τ; T, P, d)` -/
def εII (q : Params α) (τ T P d : α) : α :=
  q.A * rpow (τ * q.FT) q.n * rpow d q.p * exp (-(q.E + P * q.V) / (q.R * T)) / q.FE

/-- `compute_τII(::GrainBoundarySliding, ε; T, P, d)` -/
def τII (q : Params α) (ε T P d : α) : α :=
  rpow q.A (-q.n⁻¹) * rpow (ε * q.FE) q.n⁻¹ * rpow d (-q.p * q.n⁻¹) *
    rpow (exp (-(q.E + P * q.V) / (q.R * T))) (-q.n⁻¹) / q.FT

/-- `dεII_dτII(::GrainBoundarySliding, τ; T, P, d)` -/
def dεII_dτII (q : Params α) (τ T P d : α) : α :=
  q.A * rpow d q.p * q.n * rpow (τ * q.FT) q.n * exp (-(q.E + P * q.V) / (q.R * T)) /
    (q.FE * τ)

/-- `dτII_dεII(::GrainBoundarySliding, ε; T, P, d)` -/
def dτII_dεII (q : Params α) (ε T P d : α) : α :=
  rpow q.A (-q.n⁻¹) * rpow d (-q.p * q.n⁻¹) * rpow (ε * q.FE) q.n⁻¹ *
    rpow (exp (-(q.E + P * q.V) / (q.R * T))) (-q.n⁻¹) / (ε * q.FT * q.n)

end Generic

/-- Diffusion creep with `r = 0`; evaluated at `f = 1`. -/
def Params.toDiffusion (q : Params ℝ) : Diffusion.Params ℝ :=
  { n := q.n, r := 0, p := q.p, A := q.A, E := q.E, V := q.V, R := q.R, FT := q.FT,
    FE := q.FE }

structure Params.Valid (q : Params ℝ) : Prop where
  n_pos : 0 < q.n
  A_pos : 0 < q.A
  FT_pos : 0 < q.FT
  FE_pos : 0 < q.FE

variable {q : Params ℝ} {T P d : ℝ}

theorem Params.Valid.toDiffusion (hq : q.Valid) : q.toDiffusion.Valid :=
  ⟨hq.n_pos, hq.A_pos, hq.FT_pos, hq.FE_pos⟩

private theorem exp_rpow (x y : ℝ) : Real.exp x ^ y = Real.exp (x * y) := (Real.exp_mul x y).symm

theorem εII_eq (τ : ℝ) : εII q τ T P d = Diffusion.εII q.toDiffusion τ T P 1 d := by
  change q.A * (τ * q.FT) ^ q.n * d ^ q.p * Real.exp _ / q.FE =
    q.A * (τ * q.FT) ^ q.n * (1 : ℝ) ^ (0 : ℝ) * d ^ q.p * Real.exp _ / q.FE
  simp [Params.toDiffusion]

theorem τII_eq (ε : ℝ) : τII q ε T P d = Diffusion.τII q.toDiffusion ε T P 1 d := by
  change q.A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * d ^ (-q.p * q.n⁻¹) *
      Real.exp (-(q.E + P * q.V) / (q.R * T)) ^ (-q.n⁻¹) / q.FT =
    q.A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * (1 : ℝ) ^ (-((0 : ℝ) * q.n⁻¹)) *
      d ^ (-(q.p * q.n⁻¹)) * Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / q.FT
  rw [exp_rpow, Real.one_rpow,
    show -(q.E + P * q.V) / (q.R * T) * -q.n⁻¹ = (q.E + P * q.V) / (q.n * q.R * T) by ring]
  ring_nf

theorem dεII_dτII_eq (hq : q.Valid) {τ : ℝ} (hτ : 0 < τ) :
    dεII_dτII q τ T P d = Diffusion.dεII_dτII q.toDiffusion τ T P 1 d := by
  have := hq.FT_pos
  change q.A * d ^ q.p * q.n * (τ * q.FT) ^ q.n * Real.exp _ / (q.FE * τ) =
    (τ * q.FT) ^ (q.n - 1) * (1 : ℝ) ^ (0 : ℝ) * d ^ q.p * q.A * q.FT * q.n *
      Real.exp ((-q.E - P * q.V) / (q.R * T)) * q.FE⁻¹
  rw [Real.rpow_sub_one (by positivity), Real.one_rpow,
    show -q.E - P * q.V = -(q.E + P * q.V) by ring]
  field_simp

theorem dτII_dεII_eq (hq : q.Valid) {ε : ℝ} (hε : 0 < ε) :
    dτII_dεII q ε T P d = Diffusion.dτII_dεII q.toDiffusion ε T P 1 d := by
  have := hq.FE_pos; have := hq.n_pos
  change q.A ^ (-q.n⁻¹) * d ^ (-q.p * q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ *
      Real.exp (-(q.E + P * q.V) / (q.R * T)) ^ (-q.n⁻¹) / (ε * q.FT * q.n) =
    q.FE * q.A ^ (-q.n⁻¹) * (1 : ℝ) ^ (-((0 : ℝ) * q.n⁻¹)) * d ^ (-(q.p * q.n⁻¹)) *
      (ε * q.FE) ^ (q.n⁻¹ - 1) * Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / (q.FT * q.n)
  rw [exp_rpow, Real.one_rpow, Real.rpow_sub_one (by positivity), neg_mul,
    show -(q.E + P * q.V) / (q.R * T) * -q.n⁻¹ = (q.E + P * q.V) / (q.n * q.R * T) by
      ring]
  field_simp

/-- Strain rate increases strictly with stress. -/
theorem εII_strictMonoOn (hq : q.Valid) (hd : 0 < d) :
    StrictMonoOn (fun τ => εII q τ T P d) (Set.Ioi 0) := by
  simp only [εII_eq]; exact Diffusion.εII_strictMonoOn hq.toDiffusion one_pos hd

/-- `compute_τII` inverts `compute_εII`. -/
theorem εII_τII (hq : q.Valid) (hd : 0 < d) {ε : ℝ} (hε : 0 < ε) :
    εII q (τII q ε T P d) T P d = ε := by
  rw [εII_eq, τII_eq]; exact Diffusion.εII_τII hq.toDiffusion one_pos hd hε

/-- `compute_εII` inverts `compute_τII`. -/
theorem τII_εII (hq : q.Valid) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    τII q (εII q τ T P d) T P d = τ := by
  rw [εII_eq, τII_eq]; exact Diffusion.τII_εII hq.toDiffusion one_pos hd hτ

/-- `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (hq : q.Valid) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    HasDerivAt (fun τ => εII q τ T P d) (dεII_dτII q τ T P d) τ := by
  simp only [εII_eq, dεII_dτII_eq hq hτ]; exact Diffusion.hasDerivAt_εII hq.toDiffusion hd hτ

/-- `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate. -/
theorem hasDerivAt_τII (hq : q.Valid) (hd : 0 < d) {ε : ℝ} (hε : 0 < ε) :
    HasDerivAt (fun ε => τII q ε T P d) (dτII_dεII q ε T P d) ε := by
  simp only [τII_eq, dτII_dεII_eq hq hε]; exact Diffusion.hasDerivAt_τII hq.toDiffusion hd hε

end GeoParamsSpec.GBS
