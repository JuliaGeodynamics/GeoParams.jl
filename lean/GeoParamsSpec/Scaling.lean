module

public import GeoParamsSpec.CreepLaw.Diffusion

/-!
# Nondimensionalization of creep laws

Specification of `nondimensionalize(::GeoUnit, ::GeoUnits)` and
`dimensionalize(::GeoUnit, ::GeoUnits)` in `src/Units.jl`, and of
`nondimensionalize` for `DislocationCreep` and `DiffusionCreep`.

A parameter is divided by its characteristic value (`compute_units`): the product
of the characteristic mass, length, time, temperature and amount, each raised to
the power it has in the unit of the parameter (`Dim`). The mass is derived from
the characteristic stress, `kg = Pa m s²`, so a parameter in `Pa^a m^b s^c K^d mol^e`
is divided by `σ^a L^b t^c Θ^d N^e`; `dislocation` and `diffusion` are written in
that form, and `dislocation_eq` and `diffusion_eq` derive it from `compute_units`.

The unit of `A` is the one the docstrings of both laws require for a consistent
scaling: `Pa^-(n+r)/s`, fugacity `f` being a stress, times `m^-p` for diffusion creep.

Julia evaluates the product of powers through logarithms when a factor leaves the
range of `Float64`, which is the same real number, and throws when the result does
not fit the numeric type of the parameter. Neither has a counterpart here.
-/

@[expose] public section

namespace GeoParamsSpec.Scaling

/-- Characteristic values of stress, length, time, temperature and amount: the
fields `Pa`, `m`, `s`, `K` and `Amount` of `GeoUnits`. -/
structure Units (α : Type) where
  σ : α
  L : α
  t : α
  Θ : α
  N : α

/-- Powers of mass, length, time, temperature and amount in a unit, as in
`Unitful.dimension`. -/
structure Dim (α : Type) where
  mass : α
  length : α
  time : α
  temperature : α
  amount : α

section Generic

variable {α : Type} [Scalar α]

open Scalar

/-- Field `kg` of `GeoUnits`: `Pa * m * s^2`. -/
def mass (u : Units α) : α := u.σ * u.L * (u.t * u.t)

/-- `compute_units(param, g)`, for a `param` of dimension `d` -/
def characteristic (u : Units α) (d : Dim α) : α :=
  rpow (mass u) d.mass * rpow u.L d.length * rpow u.t d.time * rpow u.Θ d.temperature *
    rpow u.N d.amount

/-- `nondimensionalize(param, g)`, for a dimensional `param` of value `x` -/
def nondimensionalize (u : Units α) (d : Dim α) (x : α) : α := x / characteristic u d

/-- `dimensionalize(param, g)`, for a nondimensional `param` of value `x` -/
def dimensionalize (u : Units α) (d : Dim α) (x : α) : α := x * characteristic u d

/-- Dimension of `Pa`. -/
def stressDim : Dim α := ⟨1, -1, -(1 + 1), 0, 0⟩
/-- Dimension of `J/mol`, the unit of `E`. -/
def energyDim : Dim α := ⟨1, 1 + 1, -(1 + 1), 0, -1⟩
/-- Dimension of `m³/mol`, the unit of `V`. -/
def volumeDim : Dim α := ⟨0, 1 + 1 + 1, 0, 0, -1⟩
/-- Dimension of `J/(mol K)`, the unit of `R`. -/
def gasDim : Dim α := ⟨1, 1 + 1, -(1 + 1), -1, -1⟩
/-- Dimension of `Pa^(-n - r) / s * m^(-p)`, the unit of `A`; `p = 0` for dislocation creep. -/
def prefactorDim (n r p : α) : Dim α := ⟨-(n + r), n + r - p, (1 + 1) * (n + r) - 1, 0, 0⟩

/-- Divisors of energy per amount (`J/mol`), volume per amount (`m³/mol`) and
the gas constant (`J/(mol K)`). -/
def energy (u : Units α) : α := u.σ * u.L * u.L * u.L / u.N
def volume (u : Units α) : α := u.L * u.L * u.L / u.N
def gas (u : Units α) : α := energy u / u.Θ

/-- `nondimensionalize(::DislocationCreep, g)` -/
def dislocation (u : Units α) (p : Dislocation.Params α) : Dislocation.Params α :=
  { p with A := p.A * rpow u.σ (p.n + p.r) * u.t, E := p.E / energy u, V := p.V / volume u,
           R := p.R / gas u }

/-- `nondimensionalize(::DiffusionCreep, g)` -/
def diffusion (u : Units α) (q : Diffusion.Params α) : Diffusion.Params α :=
  { q with A := q.A * rpow u.σ (q.n + q.r) * rpow u.L q.p * u.t, E := q.E / energy u,
           V := q.V / volume u, R := q.R / gas u }

end Generic

/-- `GEO_units` and `SI_units` throw an `ArgumentError` unless the length, temperature (in Kelvin),
stress and viscosity are positive; the time and the amount are products and quotients of these. -/
structure Units.Valid (u : Units ℝ) : Prop where
  σ_pos : 0 < u.σ
  L_pos : 0 < u.L
  t_pos : 0 < u.t
  Θ_pos : 0 < u.Θ
  N_pos : 0 < u.N

variable {u : Units ℝ}

/-- Units used by the witnesses. -/
def exampleUnits : Units ℝ := ⟨1e7, 1e6, 1e13, 1273, 1e21⟩

theorem exampleUnits_valid : exampleUnits.Valid := by
  constructor <;> norm_num [exampleUnits]

theorem characteristic_def (d : Dim ℝ) : characteristic u d =
    (u.σ * u.L * (u.t * u.t)) ^ d.mass * u.L ^ d.length * u.t ^ d.time * u.Θ ^ d.temperature *
      u.N ^ d.amount := rfl

theorem characteristic_pos (hu : u.Valid) (d : Dim ℝ) : 0 < characteristic u d := by
  have := hu.σ_pos; have := hu.L_pos; have := hu.t_pos; have := hu.Θ_pos; have := hu.N_pos
  rw [characteristic_def]; positivity

/-- Powers of the characteristic mass split into stress, length and time. -/
private theorem characteristic_split (hu : u.Valid) (d : Dim ℝ) : characteristic u d =
    u.σ ^ d.mass * u.L ^ (d.mass + d.length) * u.t ^ (2 * d.mass + d.time) *
      u.Θ ^ d.temperature * u.N ^ d.amount := by
  have hσ := hu.σ_pos; have hL := hu.L_pos; have ht := hu.t_pos
  rw [characteristic_def, Real.mul_rpow (by positivity) (by positivity),
    Real.mul_rpow hσ.le hL.le, Real.mul_rpow ht.le ht.le, Real.rpow_add hL, Real.rpow_add ht,
    two_mul, Real.rpow_add ht]
  ring

/-- Invariant: the mass `kg = Pa m s²` that `GeoUnits` derives makes the characteristic value
of a stress the characteristic stress itself: stress, pressure and fugacity are divided by `σ`. -/
theorem characteristic_stress (hu : u.Valid) : characteristic u stressDim = u.σ := by
  rw [characteristic_split hu]
  simp only [stressDim]
  norm_num

theorem characteristic_stress_witness : ∃ u : Units ℝ, u.Valid :=
  ⟨exampleUnits, exampleUnits_valid⟩

/-- `dimensionalize` recovers the value that `nondimensionalize` scaled, whatever its unit:
"we can thus redimensionalize it at a later stage" (docstring of `GeoUnit`). -/
theorem dimensionalize_nondimensionalize (hu : u.Valid) (d : Dim ℝ) (x : ℝ) :
    dimensionalize u d (nondimensionalize u d x) = x :=
  div_mul_cancel₀ x (characteristic_pos hu d).ne'

theorem dimensionalize_nondimensionalize_witness : ∃ u : Units ℝ, u.Valid :=
  ⟨exampleUnits, exampleUnits_valid⟩

private theorem energy_eq (hu : u.Valid) : energy u = characteristic u energyDim := by
  have hL := hu.L_pos
  rw [characteristic_split hu]
  simp only [energyDim, energy]
  norm_num [Real.rpow_neg_one]
  field_simp

private theorem volume_eq (hu : u.Valid) : volume u = characteristic u volumeDim := by
  rw [characteristic_split hu]
  simp only [volumeDim, volume]
  norm_num [Real.rpow_neg_one]
  field_simp

private theorem gas_eq (hu : u.Valid) : gas u = characteristic u gasDim := by
  rw [characteristic_split hu]
  simp only [gasDim, gas, energy]
  norm_num [Real.rpow_neg_one]
  field_simp

private theorem prefactor_eq (hu : u.Valid) (A n r p : ℝ) :
    A * u.σ ^ (n + r) * u.L ^ p * u.t = nondimensionalize u (prefactorDim n r p) A := by
  have hσ := hu.σ_pos; have hL := hu.L_pos; have ht := hu.t_pos
  rw [nondimensionalize, characteristic_split hu]
  simp only [prefactorDim]
  rw [show -(n + r) + (n + r - p) = -p by ring,
    show 2 * -(n + r) + ((1 + 1) * (n + r) - 1) = -1 by ring, Real.rpow_neg hσ.le,
    Real.rpow_neg hL.le, Real.rpow_neg_one, Real.rpow_zero, Real.rpow_zero]
  field_simp

/-- Invariant: `dislocation` divides each parameter by the characteristic value of its unit, as
`nondimensionalize` does field by field: `Pa^(-n - r) / s` for `A`, `J/mol` for `E`, `m³/mol` for
`V` and `J/(mol K)` for `R`. The dimensionless `n`, `r`, `FT` and `FE` are kept. -/
theorem dislocation_eq (hu : u.Valid) (p : Dislocation.Params ℝ) :
    dislocation u p =
      { p with A := nondimensionalize u (prefactorDim p.n p.r 0) p.A
               E := nondimensionalize u energyDim p.E
               V := nondimensionalize u volumeDim p.V
               R := nondimensionalize u gasDim p.R } := by
  rw [← prefactor_eq hu]
  simp [dislocation, nondimensionalize, energy_eq hu, volume_eq hu, gas_eq hu]

theorem dislocation_eq_witness : ∃ u : Units ℝ, u.Valid :=
  ⟨exampleUnits, exampleUnits_valid⟩

/-- Invariant: `diffusion` divides each parameter by the characteristic value of its unit, as
`nondimensionalize` does field by field. The unit of `A` is `Pa^(-n - r) / s * m^(-p)`. -/
theorem diffusion_eq (hu : u.Valid) (q : Diffusion.Params ℝ) :
    diffusion u q =
      { q with A := nondimensionalize u (prefactorDim q.n q.r q.p) q.A
               E := nondimensionalize u energyDim q.E
               V := nondimensionalize u volumeDim q.V
               R := nondimensionalize u gasDim q.R } := by
  rw [← prefactor_eq hu]
  simp [diffusion, nondimensionalize, energy_eq hu, volume_eq hu, gas_eq hu]

/-- Parameters used by the witnesses: `n = 1`, `r = 0.7`, `p = -3`, `Apparatus = Invariant`. -/
def diffusionExample : Diffusion.Params ℝ := ⟨1, 0.7, -3, 1, 4e5, 6e-6, 8.3, 1, 1⟩

theorem diffusionExample_valid : diffusionExample.Valid := by
  constructor <;> norm_num [diffusionExample]

theorem diffusion_eq_witness : ∃ u : Units ℝ, u.Valid :=
  ⟨exampleUnits, exampleUnits_valid⟩

/-- Invariant: the Arrhenius exponent is dimensionless, so scaling leaves it unchanged.
`R > 0` is checked by the constructors of both laws; `T > 0` is in Kelvin. -/
theorem arrhenius_scaling (hu : u.Valid) (E V : ℝ) {R T : ℝ} (hR : 0 < R) (hT : 0 < T) (P : ℝ) :
    -(E / energy u + P / u.σ * (V / volume u)) / (R / gas u * (T / u.Θ)) =
      -(E + P * V) / (R * T) := by
  have := hu.σ_pos; have := hu.L_pos; have := hu.Θ_pos; have := hu.N_pos
  simp only [energy, volume, gas]
  field_simp

theorem arrhenius_scaling_witness :
    ∃ u : Units ℝ, u.Valid ∧ ∃ _E _V R T : ℝ, 0 < R ∧ 0 < T :=
  ⟨exampleUnits, exampleUnits_valid, 5e5, 1e-5, 8.3, 1500, by norm_num, by norm_num⟩

/-- Invariant: the scaled dislocation creep law at scaled inputs gives the strain rate in units
of `1/t`. The docstring of `DislocationCreep` requires `T > 0` in Kelvin and `f > 0`. -/
theorem dislocation_scaling (hu : u.Valid) {p : Dislocation.Params ℝ} (hp : p.Valid)
    {τ T f : ℝ} (hτ : 0 ≤ τ) (hT : 0 < T) (hf : 0 < f) (P : ℝ) :
    Dislocation.εII (dislocation u p) (τ / u.σ) (T / u.Θ) (P / u.σ) (f / u.σ) =
      Dislocation.εII p τ T P f * u.t := by
  have hσ := hu.σ_pos
  simp only [Dislocation.εII_def, dislocation, Scalar.rpow_real]
  rw [arrhenius_scaling hu _ _ hp.R_pos hT, div_mul_eq_mul_div τ,
    Real.div_rpow (mul_nonneg hτ hp.FT_pos.le) hσ.le, Real.div_rpow hf.le hσ.le, Real.rpow_add hσ]
  have : 0 < u.σ ^ p.n := Real.rpow_pos_of_pos hσ _
  have : 0 < u.σ ^ p.r := Real.rpow_pos_of_pos hσ _
  field_simp

theorem dislocation_scaling_witness :
    ∃ u : Units ℝ, u.Valid ∧ ∃ p : Dislocation.Params ℝ, p.Valid ∧
      ∃ τ T f : ℝ, 0 ≤ τ ∧ 0 < T ∧ 0 < f :=
  ⟨exampleUnits, exampleUnits_valid, Dislocation.wetExample, Dislocation.wetExample_valid,
    1e6, 1500, 1e8, by norm_num, by norm_num, by norm_num⟩

/-- Invariant: the scaled diffusion creep law at scaled inputs, the grain size `d` included, gives
the strain rate in units of `1/t`. The docstring of `DiffusionCreep` requires `T > 0` in Kelvin,
`f > 0` and `d > 0`. -/
theorem diffusion_scaling (hu : u.Valid) {q : Diffusion.Params ℝ} (hq : q.Valid)
    {τ T f d : ℝ} (hτ : 0 ≤ τ) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) (P : ℝ) :
    Diffusion.εII (diffusion u q) (τ / u.σ) (T / u.Θ) (P / u.σ) (f / u.σ) (d / u.L) =
      Diffusion.εII q τ T P f d * u.t := by
  have hL := hu.L_pos
  have h : (diffusion u q).toDislocation (d / u.L) = dislocation u (q.toDislocation d) := by
    simp only [diffusion, dislocation, Diffusion.Params.toDislocation, Scalar.rpow_real,
      Dislocation.Params.mk.injEq, and_true, true_and]
    rw [Real.div_rpow hd.le hL.le]
    have : 0 < u.L ^ q.p := Real.rpow_pos_of_pos hL _
    field_simp
  rw [Diffusion.εII_eq, Diffusion.εII_eq, h]
  exact dislocation_scaling hu (hq.toDislocation hd) hτ hT hf P

theorem diffusion_scaling_witness :
    ∃ u : Units ℝ, u.Valid ∧ ∃ q : Diffusion.Params ℝ, q.Valid ∧
      ∃ τ T f d : ℝ, 0 ≤ τ ∧ 0 < T ∧ 0 < f ∧ 0 < d :=
  ⟨exampleUnits, exampleUnits_valid, diffusionExample, diffusionExample_valid,
    1e6, 1500, 1e8, 1e-3, by norm_num, by norm_num, by norm_num, by norm_num⟩

def entries : List Registry.Entry := [
  { thm := ``characteristic_stress, id := "scaling-stress-from-mass" },
  { thm := ``dimensionalize_nondimensionalize, id := "scaling-round-trip" },
  { thm := ``dislocation_eq, id := "scaling-dislocation-divisors" },
  { thm := ``diffusion_eq, id := "scaling-diffusion-divisors" },
  { thm := ``arrhenius_scaling, id := "scaling-arrhenius-invariant" },
  { thm := ``dislocation_scaling, id := "scaling-dislocation-covariant" },
  { thm := ``diffusion_scaling, id := "scaling-diffusion-covariant" }]

end GeoParamsSpec.Scaling
