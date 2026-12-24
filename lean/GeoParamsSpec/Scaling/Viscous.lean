module

public import GeoParamsSpec.Scaling
public import GeoParamsSpec.CreepLaw.SimpleViscous
public import GeoParamsSpec.CreepLaw.HerschelBulkley
public import GeoParamsSpec.CreepLaw.GrainBoundarySliding
public import GeoParamsSpec.CreepLaw.Peierls
public import GeoParamsSpec.CreepLaw.VolumeBoundaryDiffusion
public import GeoParamsSpec.CreepLaw.MeltViscosity
public import GeoParamsSpec.Density.Mixtures

/-!
# Nondimensionalization of viscous laws and of the bubbly-flow density

`nondimensionalize` in `src/Units.jl` for `PowerlawViscous`, `ArrheniusType`, `HerschelBulkley`,
`GrainBoundarySliding`, `PeierlsCreep`, `NonLinearPeierlsCreep`, `VolumeBoundaryDiffusionCreep`,
`LinearMeltViscosity`, `GiordanoMeltViscosity` and `BubbleFlow_Density`: the scaled law at scaled
inputs gives the scaled output. `GeoParamsSpec.Scaling` has the same for dislocation and diffusion
creep.

Each definition scales one law field by field: a field with a unit is divided by the characteristic
value of that unit (`nondimensionalize`), and a field that is a plain number or has no unit is kept.
The units are those of the defaults of the constructors, which the pin files of the laws hold:
`CreepLaw.SimpleViscous`, `CreepLaw.HerschelBulkley`, `CreepLaw.GrainBoundarySliding`,
`CreepLaw.Peierls`, `CreepLaw.VolumeBoundaryDiffusion`, `CreepLaw.MeltViscosity` and
`Density.Mixtures`. `ArrheniusType` has dimensionless defaults, and its units are those of the
dimensional example in its docstring. A field whose unit has another dimension is scaled by that
dimension, and the theorems do not apply to it.

Parameters and states are values in SI units (Pa, m, s, K, mol), to which `nondimensionalize`
converts before it divides. A stress and a pressure are scaled by the characteristic stress `σ`, a
temperature by `Θ`, a grain size by `L` and a strain rate by `1 / t`.

An exponential, a logarithm or a power with an arbitrary exponent does not commute with a change of
units. The laws are covariant because their arguments are ratios of quantities of the same
dimension, and because the unit of a prefactor contains the exponent of the stress. The docstrings
name these ratios.

The conformance tests compare the scaled laws at scaled inputs with the golden vectors:
`test_LeanSimpleViscous.jl` for `PowerlawViscous` and `ArrheniusType`,
`test_LeanHerschelBulkley.jl`, `test_LeanMeltViscosity.jl`, `test_LeanMixtures.jl` for
`BubbleFlow_Density`, and `test_LeanScalingViscous.jl` for `GrainBoundarySliding`, `PeierlsCreep`,
`NonLinearPeierlsCreep` and `VolumeBoundaryDiffusionCreep`.
-/

@[expose] public section

namespace GeoParamsSpec.Scaling.Viscous

section Generic

variable {α : Type} [Scalar α]

/-- Dimension of `Pa s`, the unit of a viscosity. -/
def viscosityDim : Dim α := ⟨1, -1, -1, 0, 0⟩
/-- Dimension of `1/s`, the unit of a strain rate. -/
def rateDim : Dim α := ⟨0, 0, -1, 0, 0⟩
/-- Dimension of `K`. -/
def temperatureDim : Dim α := ⟨0, 0, 0, 1, 0⟩
/-- Dimension of `m`. -/
def lengthDim : Dim α := ⟨0, 1, 0, 0, 0⟩
/-- Dimension of `m²/s`, the unit of a diffusivity. -/
def diffusivityDim : Dim α := ⟨0, 1 + 1, -1, 0, 0⟩
/-- Dimension of `kg/m³`. -/
def densityDim : Dim α := ⟨1, -(1 + 1 + 1), 0, 0, 0⟩
/-- Dimension of `Pa^(-1/2)`, the unit of the solubility constant `a`. -/
def solubilityDim : Dim α := ⟨-(1 / (1 + 1)), 1 / (1 + 1), 1, 0, 0⟩

/-- `nondimensionalize(::PowerlawViscous, g)` -/
def powerlaw (u : Units α) (p : SimpleViscous.Powerlaw.Params α) :
    SimpleViscous.Powerlaw.Params α :=
  { p with η0 := nondimensionalize u viscosityDim p.η0, ε0 := nondimensionalize u rateDim p.ε0 }

/-- `nondimensionalize(::ArrheniusType, g)` for a law with units -/
def arrhenius (u : Units α) (p : SimpleViscous.Arrhenius.Params α) :
    SimpleViscous.Arrhenius.Params α :=
  { η0 := nondimensionalize u viscosityDim p.η0
    E := nondimensionalize u temperatureDim p.E
    TO := nondimensionalize u temperatureDim p.TO
    Tη := nondimensionalize u temperatureDim p.Tη }

/-- `nondimensionalize(::HerschelBulkley, g)` -/
def herschelBulkley (u : Units α) (p : HerschelBulkley.Params α) : HerschelBulkley.Params α :=
  { p with
    η0 := nondimensionalize u viscosityDim p.η0
    τ0 := nondimensionalize u stressDim p.τ0
    ηr := nondimensionalize u viscosityDim p.ηr
    Q := nondimensionalize u temperatureDim p.Q
    Tr := nondimensionalize u temperatureDim p.Tr }

/-- `nondimensionalize(::GrainBoundarySliding, g)` -/
def gbs (u : Units α) (q : GBS.Params α) : GBS.Params α :=
  { q with
    A := nondimensionalize u (prefactorDim q.n 0 q.p) q.A
    E := nondimensionalize u energyDim q.E
    V := nondimensionalize u volumeDim q.V
    R := nondimensionalize u gasDim q.R }

/-- `nondimensionalize(::PeierlsCreep, g)` -/
def peierls (u : Units α) (p : Peierls.Params α) : Peierls.Params α :=
  { p with
    TauP := nondimensionalize u stressDim p.TauP
    A := nondimensionalize u rateDim p.A
    E := nondimensionalize u energyDim p.E
    R := nondimensionalize u gasDim p.R }

/-- `nondimensionalize(::NonLinearPeierlsCreep, g)` -/
def nonlinearPeierls (u : Units α) (p : Peierls.Params α) : Peierls.Params α :=
  { p with
    TauP := nondimensionalize u stressDim p.TauP
    A := nondimensionalize u (prefactorDim p.n 0 0) p.A
    E := nondimensionalize u energyDim p.E
    R := nondimensionalize u gasDim p.R }

/-- `nondimensionalize(::VolumeBoundaryDiffusionCreep, g)` -/
def volumeBoundaryDiffusion (u : Units α) (a : VolumeBoundaryDiffusion.Params α) :
    VolumeBoundaryDiffusion.Params α :=
  { a with
    D0v := nondimensionalize u diffusivityDim a.D0v
    Qv := nondimensionalize u energyDim a.Qv
    D0b := nondimensionalize u diffusivityDim a.D0b
    Qb := nondimensionalize u energyDim a.Qb
    δ := nondimensionalize u lengthDim a.δ
    Vm := nondimensionalize u volumeDim a.Vm
    R := nondimensionalize u gasDim a.R }

/-- `nondimensionalize(::LinearMeltViscosity, g)` -/
def linearMelt (u : Units α) (p : MeltViscosity.Linear α) : MeltViscosity.Linear α :=
  { p with
    B := nondimensionalize u temperatureDim p.B
    T0 := nondimensionalize u temperatureDim p.T0
    η0 := nondimensionalize u viscosityDim p.η0 }

/-- `nondimensionalize(::GiordanoMeltViscosity, g)`. The constructor derives `BT` and `CT` from the
scaled coefficients. -/
def giordanoMelt (u : Units α) (p : MeltViscosity.Giordano α) : MeltViscosity.Giordano α :=
  { p with
    bb := fun i => nondimensionalize u temperatureDim (p.bb i)
    cc := fun i => nondimensionalize u temperatureDim (p.cc i)
    η0 := nondimensionalize u viscosityDim p.η0 }

end Generic

variable {u : Units ℝ}

/-! ### Divisors -/

private theorem split (hu : u.Valid) (a b c d e : ℝ) : characteristic u ⟨a, b, c, d, e⟩ =
    u.σ ^ a * u.L ^ (a + b) * u.t ^ (2 * a + c) * u.Θ ^ d * u.N ^ e := by
  have hσ := hu.σ_pos; have hL := hu.L_pos; have ht := hu.t_pos
  rw [characteristic_def, Real.mul_rpow (by positivity) (by positivity),
    Real.mul_rpow hσ.le hL.le, Real.mul_rpow ht.le ht.le, Real.rpow_add hL, Real.rpow_add ht,
    two_mul, Real.rpow_add ht]
  ring

private theorem stress_div (hu : u.Valid) (x : ℝ) : nondimensionalize u stressDim x = x / u.σ := by
  rw [nondimensionalize, characteristic_stress hu]

private theorem viscosity_div (hu : u.Valid) (x : ℝ) :
    nondimensionalize u viscosityDim x = x / (u.σ * u.t) := by
  rw [nondimensionalize, viscosityDim, split hu]; norm_num

private theorem rate_div (hu : u.Valid) (x : ℝ) : nondimensionalize u rateDim x = x * u.t := by
  rw [nondimensionalize, rateDim, split hu]; norm_num [Real.rpow_neg_one]

private theorem temperature_div (hu : u.Valid) (x : ℝ) :
    nondimensionalize u temperatureDim x = x / u.Θ := by
  rw [nondimensionalize, temperatureDim, split hu]; norm_num

private theorem length_div (hu : u.Valid) (x : ℝ) : nondimensionalize u lengthDim x = x / u.L := by
  rw [nondimensionalize, lengthDim, split hu]; norm_num

private theorem diffusivity_div (hu : u.Valid) (x : ℝ) :
    nondimensionalize u diffusivityDim x = x / (u.L * u.L) * u.t := by
  have := hu.t_pos
  rw [nondimensionalize, diffusivityDim, split hu]
  norm_num [Real.rpow_neg_one]
  field_simp

private theorem solubility_div (hu : u.Valid) (x : ℝ) :
    nondimensionalize u solubilityDim x = x * √u.σ := by
  have := hu.σ_pos
  rw [nondimensionalize, solubilityDim, split hu]
  norm_num
  rw [Real.rpow_neg this.le, Real.sqrt_eq_rpow]
  field_simp

private theorem prefactor_div (hu : u.Valid) (A n p : ℝ) :
    nondimensionalize u (prefactorDim n 0 p) A = A * u.σ ^ n * u.L ^ p * u.t := by
  have h := congrArg Diffusion.Params.A (diffusion_eq hu ⟨n, 0, p, A, 0, 0, 0, 0, 0⟩)
  simpa [diffusion] using h.symm

private theorem energy_div (hu : u.Valid) (x : ℝ) :
    nondimensionalize u energyDim x = x / energy u :=
  (congrArg Dislocation.Params.E (dislocation_eq hu ⟨0, 0, 0, x, 0, 0, 0, 0⟩)).symm

private theorem volume_div (hu : u.Valid) (x : ℝ) :
    nondimensionalize u volumeDim x = x / volume u :=
  (congrArg Dislocation.Params.V (dislocation_eq hu ⟨0, 0, 0, 0, x, 0, 0, 0⟩)).symm

private theorem gas_div (hu : u.Valid) (x : ℝ) : nondimensionalize u gasDim x = x / gas u :=
  (congrArg Dislocation.Params.R (dislocation_eq hu ⟨0, 0, 0, 0, 0, x, 0, 0⟩)).symm

/-- `E / (R T)` is dimensionless. -/
private theorem barrier_scaling (hu : u.Valid) (E : ℝ) {R T : ℝ} (hR : 0 < R) (hT : 0 < T) :
    E / energy u / (R / gas u * (T / u.Θ)) = E / (R * T) := by
  have h := arrhenius_scaling hu E 0 hR hT 0
  simp only [zero_mul, zero_div, add_zero, neg_div, neg_inj] at h
  exact h

/-! ### Laws -/

/-- Invariant: the scaled `PowerlawViscous` at a scaled stress or strain rate gives the scaled
strain rate or stress. Units of the constructor: `Pa s` for `η0`, `1/s` for `ε0`, none for `n`. The
bases `τ / (η₀ ε̇₀)` and `ε̇ / ε̇₀` of the powers are dimensionless. Both invariants are not
negative, as the docstring requires. -/
theorem powerlaw_scaling (hu : u.Valid) {p : SimpleViscous.Powerlaw.Params ℝ} (hp : p.Valid)
    {τ ε : ℝ} (_hτ : 0 ≤ τ) (_hε : 0 ≤ ε) :
    SimpleViscous.Powerlaw.εII (powerlaw u p) (τ / u.σ) =
        SimpleViscous.Powerlaw.εII p τ * u.t ∧
      SimpleViscous.Powerlaw.τII (powerlaw u p) (ε * u.t) =
        SimpleViscous.Powerlaw.τII p ε / u.σ := by
  have := hu.σ_pos; have := hu.t_pos; have := hp.η0_pos; have := hp.ε0_pos
  simp only [SimpleViscous.Powerlaw.εII_def, SimpleViscous.Powerlaw.τII_def, powerlaw,
    viscosity_div hu, rate_div hu]
  have h1 : τ / u.σ / (p.η0 / (u.σ * u.t) * (p.ε0 * u.t)) = τ / (p.η0 * p.ε0) := by field_simp
  have h2 : ε * u.t / (p.ε0 * u.t) = ε / p.ε0 := by field_simp
  rw [h1, h2]
  constructor
  · ring
  · field_simp

theorem powerlaw_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ p : SimpleViscous.Powerlaw.Params ℝ, p.Valid ∧ ∃ τ ε : ℝ, 0 ≤ τ ∧ 0 ≤ ε :=
  ⟨exampleUnits, exampleUnits_valid, SimpleViscous.Powerlaw.default1,
    SimpleViscous.Powerlaw.default1_valid, 1e6, 1e-15, by norm_num, by norm_num⟩

/-- Invariant: the scaled `ArrheniusType` at scaled inputs gives the scaled strain rate or stress.
Units of the example in the docstring: `Pa s` for `η0`, `K` for `E_η`, `T_O` and `T_η`. The exponent
is a difference of the dimensionless ratios `E_η / (T + T_O)` and `E_η / (T_η + T_O)`. The docstring
requires `T + T_O > 0`. -/
theorem arrhenius_law_scaling (hu : u.Valid) {p : SimpleViscous.Arrhenius.Params ℝ} (hp : p.Valid)
    {T : ℝ} (hT : 0 < T + p.TO) (τ ε : ℝ) :
    SimpleViscous.Arrhenius.εII (arrhenius u p) (τ / u.σ) (T / u.Θ) =
        SimpleViscous.Arrhenius.εII p τ T * u.t ∧
      SimpleViscous.Arrhenius.τII (arrhenius u p) (ε * u.t) (T / u.Θ) =
        SimpleViscous.Arrhenius.τII p ε T / u.σ := by
  have := hu.σ_pos; have := hu.t_pos; have hΘ := hu.Θ_pos; have := hp.ref_pos
  have hη : SimpleViscous.Arrhenius.viscosity (arrhenius u p) (T / u.Θ) =
      SimpleViscous.Arrhenius.viscosity p T / (u.σ * u.t) := by
    have h : ∀ x, 0 < x + p.TO → p.E / u.Θ / (x / u.Θ + p.TO / u.Θ) = p.E / (x + p.TO) :=
      fun x hx => by rw [← add_div]; field_simp
    simp only [SimpleViscous.Arrhenius.viscosity_def, arrhenius, viscosity_div hu,
      temperature_div hu]
    rw [h T hT, h p.Tη hp.ref_pos]; ring
  have := SimpleViscous.Arrhenius.viscosity_pos hp T
  rw [SimpleViscous.Arrhenius.εII_def, SimpleViscous.Arrhenius.τII_def, hη,
    SimpleViscous.Arrhenius.εII_def, SimpleViscous.Arrhenius.τII_def]
  constructor <;> field_simp

theorem arrhenius_law_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ p : SimpleViscous.Arrhenius.Params ℝ, p.Valid ∧ ∃ T : ℝ, 0 < T + p.TO :=
  ⟨exampleUnits, exampleUnits_valid, SimpleViscous.Arrhenius.example1,
    SimpleViscous.Arrhenius.example1_valid, 1500, by norm_num [SimpleViscous.Arrhenius.example1]⟩

/-- Invariant: the scaled `HerschelBulkley` at scaled inputs gives the scaled stress. `compute_εII`
returns `x ε̇ᵣ` for the root `x` of `residual`: the scaled residual is the same function of `x`, and
`ε̇ᵣ` scales as a strain rate, so the strain rate scales too. Units of the constructor: `Pa s` for
`η0` and `ηr`, `Pa` for `τ0`, `K` for `Q` and `Tr`; `n` is a plain number. The argument `x = ε̇ /
ε̇ᵣ` of the exponential and of the power `x^(1/n)`, the ratio `ηᵣ / η₀` under the logarithm and `Q
(1 / T - 1 / Tᵣ)` are dimensionless. The docstring requires invariants that are not negative; `T >
0` is in Kelvin. -/
theorem herschelBulkley_scaling (hu : u.Valid) {p : HerschelBulkley.Params ℝ} (hp : p.Valid)
    {T ε τ : ℝ} (hT : 0 < T) (_hε : 0 ≤ ε) (_hτ : 0 ≤ τ) :
    HerschelBulkley.τII (herschelBulkley u p) (ε * u.t) (T / u.Θ) =
        HerschelBulkley.τII p ε T / u.σ ∧
      HerschelBulkley.εr (herschelBulkley u p) = HerschelBulkley.εr p * u.t ∧
      ∀ x, 0 < x → HerschelBulkley.residual (herschelBulkley u p) x (τ / u.σ) (T / u.Θ) =
        HerschelBulkley.residual p x τ T := by
  have := hu.σ_pos; have ht := hu.t_pos; have := hu.Θ_pos
  have := hp.η0_pos; have := hp.τ0_pos; have := hp.ηr_pos; have := hp.Tr_pos
  have hr : HerschelBulkley.εr (herschelBulkley u p) = HerschelBulkley.εr p * u.t := by
    simp only [HerschelBulkley.εr, herschelBulkley, viscosity_div hu, stress_div hu]
    field_simp
  have hl : HerschelBulkley.lnη (herschelBulkley u p) (T / u.Θ) = HerschelBulkley.lnη p T := by
    simp only [HerschelBulkley.lnη, herschelBulkley, viscosity_div hu, temperature_div hu]
    have h1 : p.ηr / (u.σ * u.t) / (p.η0 / (u.σ * u.t)) = p.ηr / p.η0 := by field_simp
    have h2 : p.Q / u.Θ * (1 / (T / u.Θ) - 1 / (p.Tr / u.Θ)) = p.Q * (1 / T - 1 / p.Tr) := by
      field_simp
    rw [h1, h2]
  have hx : ε * u.t / (HerschelBulkley.εr p * u.t) = ε / HerschelBulkley.εr p :=
    mul_div_mul_right _ _ ht.ne'
  have hτ0 : (herschelBulkley u p).τ0 = p.τ0 / u.σ := stress_div hu _
  refine ⟨?_, hr, fun x _ => ?_⟩
  · simp only [HerschelBulkley.τII, hr, hl, hx, hτ0]
    split_ifs
    · ring
    · change p.τ0 / u.σ * HerschelBulkley.stressRatio _ _ p.n = _
      ring
  · have hq : τ / u.σ / (p.τ0 / u.σ) = τ / p.τ0 := by field_simp
    simp only [HerschelBulkley.residual, hl, hτ0, hq]
    rfl

theorem herschelBulkley_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ p : HerschelBulkley.Params ℝ, p.Valid ∧ ∃ T ε τ : ℝ, 0 < T ∧ 0 ≤ ε ∧ 0 ≤ τ :=
  ⟨exampleUnits, exampleUnits_valid, HerschelBulkley.example₁, HerschelBulkley.example₁_valid,
    1500, 1e-15, 1e7, by norm_num, by norm_num, by norm_num⟩

private theorem gbs_toDiffusion (hu : u.Valid) (q : GBS.Params ℝ) :
    (gbs u q).toDiffusion = diffusion u q.toDiffusion := by
  rw [diffusion_eq hu]; rfl

/-- Invariant: the scaled `GrainBoundarySliding` at scaled inputs, the grain size `d` included,
gives the scaled strain rate. Units of the constructor: `Pa^(-n) m^(-p) / s` for `A`, `J/mol` for
`E`, `m³/mol` for `V`, `J/(mol K)` for `R`, `m` for the stored `d`. The powers `τⁿ` and `dᵖ` are not
dimensionless: the unit of `A` compensates them, and the docstring requires it. The exponent
`(E + P V) / (R T)` is dimensionless. The docstring requires `T > 0` in Kelvin and `d > 0`. -/
theorem gbs_scaling (hu : u.Valid) {q : GBS.Params ℝ} (hq : q.Valid) {τ T d : ℝ} (hτ : 0 ≤ τ)
    (hT : 0 < T) (hd : 0 < d) (P : ℝ) :
    GBS.εII (gbs u q) (τ / u.σ) (T / u.Θ) (P / u.σ) (d / u.L) = GBS.εII q τ T P d * u.t := by
  have h := diffusion_scaling hu hq.toDiffusion hτ hT hu.σ_pos hd P
  have hf : ∀ (r : GBS.Params ℝ) (τ T P d f : ℝ), Diffusion.εII r.toDiffusion τ T P f d =
      Diffusion.εII r.toDiffusion τ T P 1 d := fun r τ T P d f => by
    change r.A * (τ * r.FT) ^ r.n * f ^ (0 : ℝ) * d ^ r.p * Real.exp _ / r.FE =
      r.A * (τ * r.FT) ^ r.n * (1 : ℝ) ^ (0 : ℝ) * d ^ r.p * Real.exp _ / r.FE
    rw [Real.rpow_zero, Real.rpow_zero]
  rw [← gbs_toDiffusion hu, hf, hf q] at h
  rw [GBS.εII_eq, GBS.εII_eq, h]

theorem gbs_scaling_witness : ∃ u : Units ℝ, u.Valid ∧ ∃ q : GBS.Params ℝ, q.Valid ∧
    ∃ τ T d : ℝ, 0 ≤ τ ∧ 0 < T ∧ 0 < d :=
  ⟨exampleUnits, exampleUnits_valid, GBS.gbsExample, GBS.gbsExample_valid, 1e6, 1500, 1e-3,
    by norm_num, by norm_num, by norm_num⟩

private theorem gbs_valid (hu : u.Valid) {q : GBS.Params ℝ} (hq : q.Valid) : (gbs u q).Valid where
  n_pos := hq.n_pos
  A_nonneg := div_nonneg hq.A_nonneg (characteristic_pos hu _).le
  R_pos := div_pos hq.R_pos (characteristic_pos hu _)
  FT_pos := hq.FT_pos
  FE_pos := hq.FE_pos

/-- Invariant: the scaled `GrainBoundarySliding` at a scaled strain rate gives the scaled stress,
with the units of `gbs_scaling`. The prefactor is positive: without the mechanism there is no
finite stress. -/
theorem gbs_stress_scaling (hu : u.Valid) {q : GBS.Params ℝ} (hq : q.Valid) (hA : 0 < q.A)
    {ε T d : ℝ} (hε : 0 < ε) (hT : 0 < T) (hd : 0 < d) (P : ℝ) :
    GBS.τII (gbs u q) (ε * u.t) (T / u.Θ) (P / u.σ) (d / u.L) = GBS.τII q ε T P d / u.σ := by
  have hτ : 0 < GBS.τII q ε T P d := by
    have := hq.FT_pos; have := hq.FE_pos
    change 0 < q.A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * d ^ (-q.p * q.n⁻¹) * Real.exp _ / q.FT
    positivity
  have h := gbs_scaling hu hq hτ.le hT hd P
  rw [GBS.εII_τII hq hA hT hd hε] at h
  rw [← h]
  exact GBS.τII_εII (gbs_valid hu hq) (div_pos hA (characteristic_pos hu _))
    (div_pos hT hu.Θ_pos) (div_pos hd hu.L_pos) (div_pos hτ hu.σ_pos)

theorem gbs_stress_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ q : GBS.Params ℝ, q.Valid ∧ 0 < q.A ∧ ∃ ε T d : ℝ, 0 < ε ∧ 0 < T ∧ 0 < d :=
  ⟨exampleUnits, exampleUnits_valid, GBS.gbsExample, GBS.gbsExample_valid, one_pos, 1e-15, 1500,
    1e-3, by norm_num, by norm_num, by norm_num⟩

/-- Invariant: the scaled `PeierlsCreep` at scaled inputs gives the scaled strain rate or stress, on
every branch: below and above the Peierls stress, and for strain rates outside the range of the law.
Units of the constructor: `Pa` for `TauP`, `1/s` for `A`, `J/mol` for `E`, `J/(mol K)` for `R`, none
for `n`, `q` and `o`. The powers `o` and `q` apply to dimensionless quantities, the ratio
`F_T τ / τ_P` and `1 - (F_T τ / τ_P)^o`; so do the exponential, to `E / (R T)`, and the logarithm of
the inverse, to `F_E ε̇ / A`. The invariants are not negative and `T > 0` is in Kelvin. -/
theorem peierls_scaling (hu : u.Valid) {p : Peierls.Params ℝ} (hp : p.Valid) {τ ε T : ℝ}
    (_hτ : 0 ≤ τ) (_hε : 0 ≤ ε) (hT : 0 < T) :
    Peierls.εII (peierls u p) (τ / u.σ) (T / u.Θ) = Peierls.εII p τ T * u.t ∧
      Peierls.τII (peierls u p) (ε * u.t) (T / u.Θ) = Peierls.τII p ε T / u.σ := by
  have hσ := hu.σ_pos; have ht := hu.t_pos
  have := hp.TauP_pos; have := hp.A_pos; have hE := hp.E_pos; have hR := hp.R_pos
  constructor
  · have hx : p.FT * (τ / u.σ) / (p.TauP / u.σ) = p.FT * τ / p.TauP := by field_simp
    simp only [Peierls.εII_def, peierls, stress_div hu, rate_div hu, energy_div hu, gas_div hu]
    rw [barrier_scaling hu p.E hR hT, hx]; ring
  · have hr : p.FE * (ε * u.t) / (p.A * u.t) = p.FE * ε / p.A := by field_simp
    have hy (l : ℝ) :
        -(p.R / gas u * (T / u.Θ) * l / (p.E / energy u)) = -(p.R * T * l / p.E) := by
      rw [mul_div_right_comm, mul_div_right_comm (p.R * T), ← inv_div (p.E / energy u),
        barrier_scaling hu p.E hR hT, inv_div]
    simp only [Peierls.τII, peierls, stress_div hu, rate_div hu, energy_div hu, gas_div hu, hr, hy]
    split_ifs
    · simp
    · ring

theorem peierls_scaling_witness : ∃ u : Units ℝ, u.Valid ∧ ∃ p : Peierls.Params ℝ, p.Valid ∧
    ∃ τ ε T : ℝ, 0 ≤ τ ∧ 0 ≤ ε ∧ 0 < T :=
  ⟨exampleUnits, exampleUnits_valid, ⟨1, 2, 1, 8.5e9, 5.7e11, 476e3, 8.3145, 1, 1⟩,
    by constructor <;> norm_num, 1e9, 1e-15, 900, by norm_num, by norm_num, by norm_num⟩

/-- Invariant: the scaled `NonLinearPeierlsCreep` at scaled inputs gives the scaled strain rate,
below and above the Peierls stress, at zero stress and with the mechanism switched off (`A = 0`).
Units of the constructor: `Pa^(-n) / s` for `A`, `Pa` for `TauP`, `J/mol` for `E`, `J/(mol K)` for
`R`, none for `n`, `q` and `o`. The power `(F_T τ)ⁿ` is not dimensionless: the unit of `A`
compensates it. The powers `o` and `q` apply to dimensionless quantities, as in `peierls_scaling`,
and the exponential to `E / (R T)`. The stress is an invariant, not negative; `T > 0` is in
Kelvin. -/
theorem nonlinearPeierls_scaling (hu : u.Valid) {p : Peierls.Params ℝ} (hp : p.ValidNonlinear)
    {τ T : ℝ} (hτ : 0 ≤ τ) (hT : 0 < T) :
    Peierls.nonlinearεII (nonlinearPeierls u p) (τ / u.σ) (T / u.Θ) =
      Peierls.nonlinearεII p τ T * u.t := by
  have hσ := hu.σ_pos; have := hp.TauP_pos
  have hx : τ / u.σ * p.FT / (p.TauP / u.σ) = τ * p.FT / p.TauP := by field_simp
  rw [Peierls.nonlinearεII_def hp.o_pos, Peierls.nonlinearεII_def (p := nonlinearPeierls u p)
    hp.o_pos]
  simp only [nonlinearPeierls, prefactor_div hu, stress_div hu, energy_div hu, gas_div hu]
  rw [barrier_scaling hu p.E hp.R_pos hT, hx, Real.rpow_zero, div_mul_eq_mul_div τ,
    Real.div_rpow (mul_nonneg hτ hp.FT_pos.le) hσ.le]
  have : 0 < u.σ ^ p.n := Real.rpow_pos_of_pos hσ _
  field_simp

theorem nonlinearPeierls_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ p : Peierls.Params ℝ, p.ValidNonlinear ∧ ∃ τ T : ℝ, 0 ≤ τ ∧ 0 < T :=
  ⟨exampleUnits, exampleUnits_valid, ⟨2, 1, 0.5, 8.5e9, 0.57, 476e3, 8.3145, 1, 1⟩,
    by constructor <;> norm_num, 1e9, 900, by norm_num, by norm_num⟩

/-- Invariant: the scaled `VolumeBoundaryDiffusionCreep` at scaled inputs, the grain size `d`
included, gives the scaled strain rate or stress. Units of the constructor: `m²/s` for `D0v` and
`D0b`, `J/mol` for `Qv` and `Qb`, `m` for `δ` and the stored `d`, `m³/mol` for `Vm`, `J/(mol K)` for
`R`. The exponents `Q / (R T)` and the ratio `δ / d` are dimensionless, so the two diffusivities add
in the same unit. `d > 0` as the constructor requires of the stored grain size, and `T > 0` in
Kelvin. -/
theorem volumeBoundaryDiffusion_scaling (hu : u.Valid) {a : VolumeBoundaryDiffusion.Params ℝ}
    (ha : a.Valid) {T d : ℝ} (hT : 0 < T) (hd : 0 < d) (τ ε : ℝ) :
    VolumeBoundaryDiffusion.εII Real.pi (volumeBoundaryDiffusion u a) (τ / u.σ) (T / u.Θ)
        (d / u.L) = VolumeBoundaryDiffusion.εII Real.pi a τ T d * u.t ∧
      VolumeBoundaryDiffusion.τII Real.pi (volumeBoundaryDiffusion u a) (ε * u.t) (T / u.Θ)
        (d / u.L) = VolumeBoundaryDiffusion.τII Real.pi a ε T d / u.σ := by
  have := hu.σ_pos; have := hu.t_pos; have := hu.L_pos; have := hu.Θ_pos; have := hu.N_pos
  have := ha.R_pos; have := ha.FE_pos
  have hC : VolumeBoundaryDiffusion.coeff Real.pi (volumeBoundaryDiffusion u a) (T / u.Θ)
      (d / u.L) = VolumeBoundaryDiffusion.coeff Real.pi a T d * (u.σ * u.t) := by
    simp only [VolumeBoundaryDiffusion.coeff_def, volumeBoundaryDiffusion, diffusivity_div hu,
      length_div hu, volume_div hu, energy_div hu, gas_div hu]
    rw [neg_div, neg_div, neg_div, neg_div, barrier_scaling hu a.Qv ha.R_pos hT,
      barrier_scaling hu a.Qb ha.R_pos hT]
    simp only [volume, gas, energy]
    field_simp
  have := VolumeBoundaryDiffusion.coeff_pos ha hT hd
  simp only [VolumeBoundaryDiffusion.εII, VolumeBoundaryDiffusion.τII, hC]
  constructor <;> field_simp

theorem volumeBoundaryDiffusion_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ a : VolumeBoundaryDiffusion.Params ℝ, a.Valid ∧ ∃ T d : ℝ, 0 < T ∧ 0 < d :=
  ⟨exampleUnits, exampleUnits_valid,
    ⟨9.1e-4, 59.4e3, 6.0e-4, 49.0e3, 9.04e-10, 1.97e-5, 8.3145, 1, 1⟩,
    by constructor <;> norm_num, 250, 1e-3, by norm_num, by norm_num⟩

/-- Both melt laws are linear with a viscosity in `Pa s`. -/
private theorem melt_scaling (hu : u.Valid) {l l' : MeltViscosity.Law ℝ} (hη : 0 < l.η)
    (h : l'.η = l.η / (u.σ * u.t)) (τ ε : ℝ) :
    l'.εII (τ / u.σ) = l.εII τ * u.t ∧ l'.τII (ε * u.t) = l.τII ε / u.σ := by
  have := hu.σ_pos; have := hu.t_pos
  simp only [MeltViscosity.Law.εII, MeltViscosity.Law.τII, h]
  constructor <;> field_simp

/-- Invariant: the scaled `LinearMeltViscosity` at scaled inputs gives the scaled strain rate or
stress, above the pole `T₀`, "at `T > T₀`"; at and below it both laws return `NaN`. Units of the
constructor: `Pa s` for `η0`, `K` for `B` and `T0`, none for `A`. The exponent of 10 contains the
dimensionless ratio `B / (T - T₀)`. -/
theorem linearMelt_scaling (hu : u.Valid) {p : MeltViscosity.Linear ℝ} (hp : p.Valid) {T : ℝ}
    (hT : p.T0 < T) (τ ε : ℝ) :
    (MeltViscosity.Law.linear (linearMelt u p) (T / u.Θ)).εII (τ / u.σ) =
        (MeltViscosity.Law.linear p T).εII τ * u.t ∧
      (MeltViscosity.Law.linear (linearMelt u p) (T / u.Θ)).τII (ε * u.t) =
        (MeltViscosity.Law.linear p T).τII ε / u.σ := by
  have hΘ := hu.Θ_pos; have := hp.η0
  have hd := sub_pos.2 hT
  have hη : p.η T = p.η0 * 10 ^ (p.A + p.B / (T - p.T0)) := by
    simp [MeltViscosity.Linear.η, MeltViscosity.abovePole, hT]
  refine melt_scaling hu ?_ ?_ τ ε
  · change 0 < p.η T
    rw [hη]; positivity
  · change (linearMelt u p).η (T / u.Θ) = p.η T / _
    have hs : 0 < T / u.Θ - p.T0 / u.Θ := by rw [← sub_div]; positivity
    have hB : p.B / u.Θ / (T / u.Θ - p.T0 / u.Θ) = p.B / (T - p.T0) := by
      rw [← sub_div]; field_simp
    simp only [MeltViscosity.Linear.η, linearMelt, temperature_div hu, viscosity_div hu,
      MeltViscosity.abovePole, Scalar.lt_real, hs, hd, decide_true, ite_true, hB]
    ring

theorem linearMelt_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ p : MeltViscosity.Linear ℝ, p.Valid ∧ ∃ T : ℝ, p.T0 < T :=
  ⟨exampleUnits, exampleUnits_valid, ⟨-9.6012, 1.3374e4, 307.8043, 1⟩, ⟨by norm_num⟩, 1500,
    by norm_num⟩

private theorem giordano_BT (hu : u.Valid) (p : MeltViscosity.Giordano ℝ) (w : Fin 9 → ℝ) :
    (giordanoMelt u p).BT w = p.BT w / u.Θ := by
  simp only [MeltViscosity.Giordano.BT, MeltViscosity.btOfMole, giordanoMelt, temperature_div hu]
  ring

private theorem giordano_CT (hu : u.Valid) (p : MeltViscosity.Giordano ℝ) (w : Fin 9 → ℝ) :
    (giordanoMelt u p).CT w = p.CT w / u.Θ := by
  simp only [MeltViscosity.Giordano.CT, MeltViscosity.ctOfMole, giordanoMelt, temperature_div hu]
  ring

/-- Invariant: the scaled `GiordanoMeltViscosity` at scaled inputs gives the scaled strain rate or
stress, above the pole `CT`, "at `T > CT`"; at and below it both laws return `NaN`. Units of the
constructor: `Pa s` for `η0`, `K` for the coefficients `bb` and `cc`, none for `AT`; the oxide
concentrations in wt% and the molar weights are plain numbers. `BT` and `CT` are linear in `bb` and
`cc`, so they scale as temperatures, for the stored water content and for one given at the call. The
exponent of 10 contains the dimensionless ratio `BT / (T - CT)`, and its floor `-6` is a number. The
water content is a "mass fraction between 0 and 1", which is not scaled. -/
theorem giordanoMelt_scaling (hu : u.Valid) {p : MeltViscosity.Giordano ℝ} (hp : p.Valid)
    {T mH2O : ℝ} (hm : mH2O ∈ Set.Icc 0 1) (hT : p.CT (p.composition mH2O) < T) (τ ε : ℝ) :
    (MeltViscosity.Law.giordano (giordanoMelt u p) (T / u.Θ) mH2O).εII (τ / u.σ) =
        (MeltViscosity.Law.giordano p T mH2O).εII τ * u.t ∧
      (MeltViscosity.Law.giordano (giordanoMelt u p) (T / u.Θ) mH2O).τII (ε * u.t) =
        (MeltViscosity.Law.giordano p T mH2O).τII ε / u.σ := by
  have hΘ := hu.Θ_pos; have := hp.η0
  set w := p.composition mH2O with hw
  have hw' : (giordanoMelt u p).composition mH2O = w := rfl
  have hd := sub_pos.2 hT
  have h0 := not_lt.2 hm.1; have h1 := not_lt.2 hm.2
  refine melt_scaling hu ?_ ?_ τ ε
  · change 0 < p.η T mH2O
    simp only [MeltViscosity.Giordano.η, MeltViscosity.vft, MeltViscosity.abovePole, ← hw,
      Scalar.lt_real, h0, h1, hd, decide_true, decide_false, Bool.or_self, Bool.false_eq_true,
      ite_true, ite_false, Scalar.rpow_real]
    positivity
  · change (giordanoMelt u p).η (T / u.Θ) mH2O = p.η T mH2O / _
    have hs : 0 < T / u.Θ - p.CT w / u.Θ := by rw [← sub_div]; positivity
    have hB : p.BT w / u.Θ / (T / u.Θ - p.CT w / u.Θ) = p.BT w / (T - p.CT w) := by
      rw [← sub_div]; field_simp
    simp only [MeltViscosity.Giordano.η, hw', ← hw, giordano_BT hu, giordano_CT hu,
      MeltViscosity.vft, MeltViscosity.abovePole, Scalar.lt_real, h0, h1, hs, hd, decide_true,
      decide_false, Bool.or_self, Bool.false_eq_true, ite_true, ite_false, hB]
    simp only [giordanoMelt, viscosity_div hu]
    ring

theorem giordanoMelt_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ p : MeltViscosity.Giordano ℝ, p.Valid ∧ ∃ T mH2O : ℝ,
      mH2O ∈ Set.Icc 0 1 ∧ p.CT (p.composition mH2O) < T := by
  obtain ⟨p, T, mH2O, hp, hm, hT, -⟩ := MeltViscosity.giordano_floor_witness
  exact ⟨exampleUnits, exampleUnits_valid, p, hp, T, mH2O, hm, hT⟩

/-- Invariant: the scaled `BubbleFlow_Density` at a scaled pressure and temperature gives the scaled
density. Units of the constructor: `Pa^(-1/2)` for the solubility constant `a`, none for the
volatile content `c0`, and `kg/m³` for the densities; the law does not use its field `ρ`. The
dissolved content `a √P` is dimensionless because the exponent of the unit of `a` is that of the
square root, and the cutoff `c0² / a²` is a pressure. `a` is the value in `Pa^(-1/2)` and `P` that
in `Pa`: a call with plain numbers uses the stored value of `a` as given, while `nondimensionalize`
converts it.

The mixture is covariant if its sub-laws are, which are any laws of `P` and `T` whose scaled forms
`ρmelt'` and `ρgas'` give the scaled densities at this state. The constructor accepts `a = 0`, which
has its own branch. "The law is stated for `P ≥ 0`" and "both densities must be positive". -/
theorem bubbleFlow_scaling (hu : u.Valid) {ρmelt ρgas ρmelt' ρgas' : Mixtures.Law ℝ}
    {c0 a P T : ℝ} (_hc : c0 ∈ Set.Icc 0 1) (_ha : 0 ≤ a) (hP : 0 ≤ P) (_hm : 0 < ρmelt P T)
    (_hg : 0 < ρgas P T)
    (hm' : ρmelt' (P / u.σ) (T / u.Θ) = nondimensionalize u densityDim (ρmelt P T))
    (hg' : ρgas' (P / u.σ) (T / u.Θ) = nondimensionalize u densityDim (ρgas P T)) :
    Mixtures.bubbleFlow ρmelt' ρgas' c0 (nondimensionalize u solubilityDim a) (P / u.σ) (T / u.Θ) =
      nondimensionalize u densityDim (Mixtures.bubbleFlow ρmelt ρgas c0 a P T) := by
  have hσ := hu.σ_pos
  have hs : 0 < √u.σ := Real.sqrt_pos.2 hσ
  have hss : √u.σ * √u.σ = u.σ := Real.mul_self_sqrt hσ.le
  have hD := characteristic_pos hu densityDim
  have hc : Mixtures.dissolved c0 (a * √u.σ) (P / u.σ) = Mixtures.dissolved c0 a P := by
    have h0 : a * √u.σ = 0 ↔ a = 0 := by simp [hs.ne']
    have hcut : P / u.σ < c0 * c0 / (a * √u.σ * (a * √u.σ)) ↔ P < c0 * c0 / (a * a) := by
      rw [show a * √u.σ * (a * √u.σ) = a * a * (√u.σ * √u.σ) by ring, hss, ← div_div]
      exact div_lt_div_iff_of_pos_right hσ
    have hroot : a * √u.σ * √(P / u.σ) = a * √P := by
      rw [Real.sqrt_div hP]; field_simp
    simp only [Mixtures.dissolved, Mixtures.cutoff, Mixtures.abs', Scalar.isZero_real,
      Scalar.lt_real, Scalar.sqrt_real, decide_eq_true_eq, h0, hcut, not_lt.2 hP,
      not_lt.2 (div_nonneg hP hσ.le), ite_false, hroot]
  simp only [Mixtures.bubbleFlow, solubility_div hu, hc, hm', hg', Scalar.isZero_real,
    decide_eq_true_eq, add_zero]
  split_ifs
  · rfl
  · simp only [nondimensionalize]
    rw [div_div_eq_mul_div, div_div_eq_mul_div, mul_div_right_comm, mul_div_right_comm (1 - _),
      ← add_mul, mul_inv, ← div_eq_mul_inv]

theorem bubbleFlow_scaling_witness : ∃ u : Units ℝ, u.Valid ∧
    ∃ (ρmelt ρgas ρmelt' ρgas' : Mixtures.Law ℝ) (c0 a P T : ℝ),
      c0 ∈ Set.Icc 0 1 ∧ 0 ≤ a ∧ 0 ≤ P ∧ 0 < ρmelt P T ∧ 0 < ρgas P T ∧
      ρmelt' (P / u.σ) (T / u.Θ) = nondimensionalize u densityDim (ρmelt P T) ∧
      ρgas' (P / u.σ) (T / u.Θ) = nondimensionalize u densityDim (ρgas P T) :=
  ⟨exampleUnits, exampleUnits_valid, fun _ _ => 2200, fun _ _ => 1,
    fun _ _ => nondimensionalize exampleUnits densityDim 2200,
    fun _ _ => nondimensionalize exampleUnits densityDim 1, 0.05, 4.1e-6, 1e7, 1200,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, rfl, rfl⟩

def entries : List Registry.Entry := [
  { thm := ``powerlaw_scaling, id := "scaling-viscous-powerlaw-covariant" },
  { thm := ``arrhenius_law_scaling, id := "scaling-viscous-arrhenius-covariant" },
  { thm := ``herschelBulkley_scaling, id := "scaling-viscous-herschelbulkley-covariant" },
  { thm := ``gbs_scaling, id := "scaling-viscous-gbs-rate-covariant" },
  { thm := ``gbs_stress_scaling, id := "scaling-viscous-gbs-stress-covariant" },
  { thm := ``peierls_scaling, id := "scaling-viscous-peierls-covariant" },
  { thm := ``nonlinearPeierls_scaling, id := "scaling-viscous-nonlinearpeierls-covariant" },
  { thm := ``volumeBoundaryDiffusion_scaling,
    id := "scaling-viscous-volumeboundarydiffusion-covariant" },
  { thm := ``linearMelt_scaling, id := "scaling-viscous-linearmelt-covariant" },
  { thm := ``giordanoMelt_scaling, id := "scaling-viscous-giordanomelt-covariant" },
  { thm := ``bubbleFlow_scaling, id := "scaling-viscous-bubbleflow-covariant" }]

end GeoParamsSpec.Scaling.Viscous
