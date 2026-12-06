module

public import GeoParamsSpec.CreepLaw.Diffusion

/-!
# Nondimensionalization of creep laws

Specification of `nondimensionalize(::DislocationCreep, ::GeoUnits)` and
`nondimensionalize(::DiffusionCreep, ::GeoUnits)` in `src/Units.jl`. A
parameter of dimension `Pa^a m^b s^c K^d mol^e` is divided by
`σ^a L^b t^c Θ^d N^e`, for characteristic stress `σ`, length `L`, time `t`,
temperature `Θ` and amount `N`. Fugacity `f` is a stress, so `A` carries
`Pa^-(n+r)`; diffusion creep's `A` also carries `m^-p`.

`dislocation_scaling` and `diffusion_scaling`: the scaled law evaluated at
scaled inputs gives the strain rate in units of `1/t`.
-/

@[expose] public section

namespace GeoParamsSpec.Scaling

/-- Characteristic values of stress, length, time, temperature and amount. -/
structure Units (α : Type) where
  σ : α
  L : α
  t : α
  Θ : α
  N : α

section Generic

variable {α : Type} [Scalar α]

open Scalar

/-- Divisors of energy per amount (`J/mol`), volume per amount (`m³/mol`) and
the gas constant (`J/(mol K)`). -/
def energy (u : Units α) : α := u.σ * u.L * u.L * u.L / u.N
def volume (u : Units α) : α := u.L * u.L * u.L / u.N
def gas (u : Units α) : α := energy u / u.Θ

def dislocation (u : Units α) (p : Dislocation.Params α) : Dislocation.Params α :=
  { p with A := p.A * rpow u.σ (p.n + p.r) * u.t, E := p.E / energy u, V := p.V / volume u,
           R := p.R / gas u }

def diffusion (u : Units α) (q : Diffusion.Params α) : Diffusion.Params α :=
  { q with A := q.A * rpow u.σ (q.n + q.r) * rpow u.L q.p * u.t, E := q.E / energy u,
           V := q.V / volume u, R := q.R / gas u }

end Generic

structure Units.Valid (u : Units ℝ) : Prop where
  σ_pos : 0 < u.σ
  L_pos : 0 < u.L
  t_pos : 0 < u.t
  Θ_pos : 0 < u.Θ
  N_pos : 0 < u.N

variable {u : Units ℝ}

/-- The Arrhenius exponent is dimensionless: it is unchanged by scaling. -/
theorem arrhenius_scaling (hu : u.Valid) (E V R T P : ℝ) :
    -(E / energy u + P / u.σ * (V / volume u)) / (R / gas u * (T / u.Θ)) =
      -(E + P * V) / (R * T) := by
  have := hu.σ_pos; have := hu.L_pos; have := hu.Θ_pos; have := hu.N_pos
  simp only [energy, volume, gas]
  by_cases hR : R = 0
  · simp [hR]
  by_cases hT : T = 0
  · simp [hT]
  field_simp

theorem dislocation_scaling (hu : u.Valid) {p : Dislocation.Params ℝ} (hFT : 0 ≤ p.FT)
    {τ f : ℝ} (hτ : 0 ≤ τ) (hf : 0 ≤ f) (T P : ℝ) :
    Dislocation.εII (dislocation u p) (τ / u.σ) (T / u.Θ) (P / u.σ) (f / u.σ) =
      Dislocation.εII p τ T P f * u.t := by
  have hσ := hu.σ_pos
  simp only [Dislocation.εII_def, dislocation, Scalar.rpow_real]
  rw [arrhenius_scaling hu, div_mul_eq_mul_div τ, Real.div_rpow (mul_nonneg hτ hFT) hσ.le,
    Real.div_rpow hf hσ.le, Real.rpow_add hσ]
  have : 0 < u.σ ^ p.n := Real.rpow_pos_of_pos hσ _
  have : 0 < u.σ ^ p.r := Real.rpow_pos_of_pos hσ _
  field_simp

theorem diffusion_scaling (hu : u.Valid) {q : Diffusion.Params ℝ} (hFT : 0 ≤ q.FT)
    {τ f d : ℝ} (hτ : 0 ≤ τ) (hf : 0 ≤ f) (hd : 0 ≤ d) (T P : ℝ) :
    Diffusion.εII (diffusion u q) (τ / u.σ) (T / u.Θ) (P / u.σ) (f / u.σ) (d / u.L) =
      Diffusion.εII q τ T P f d * u.t := by
  have hL := hu.L_pos
  have h : (diffusion u q).toDislocation (d / u.L) = dislocation u (q.toDislocation d) := by
    simp only [diffusion, dislocation, Diffusion.Params.toDislocation, Scalar.rpow_real,
      Dislocation.Params.mk.injEq, and_true, true_and]
    rw [Real.div_rpow hd hL.le]
    have : 0 < u.L ^ q.p := Real.rpow_pos_of_pos hL _
    field_simp
  rw [Diffusion.εII_eq, Diffusion.εII_eq, h]
  exact dislocation_scaling hu hFT hτ hf T P

end GeoParamsSpec.Scaling
