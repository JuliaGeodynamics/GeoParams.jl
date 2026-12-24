module

public import GeoParamsSpec.CreepLaw.Diffusion

/-!
# Grain boundary sliding

Specification of `GrainBoundarySliding` in `src/CreepLaw/GrainBoundarySliding.jl`:

  ε̇ = A (τ F_T)ⁿ dᵖ exp(-(E + P V) / (R T)) / F_E

This is diffusion creep without a fugacity term (`r = 0`, `f = 1`), so every
theorem is transferred from `GeoParamsSpec.Diffusion`.

The theorems assume the parameters that the constructor accepts (`Params.Valid`), a temperature
`T > 0` in Kelvin and a grain size `d > 0`; the docstring of `GrainBoundarySliding` states both.
`d` stands for the stored grain size, which the constructor requires to be positive, and for one
passed at runtime. The unit of `A` is not modeled.

Theorems that need an active mechanism assume a positive prefactor, `0 < A`, on top of
`Params.Valid`, which admits `A = 0`.
-/

@[expose] public section

namespace GeoParamsSpec.GBS

open Scalar Filter Topology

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
    exp ((q.E + P * q.V) / (q.n * q.R * T)) / q.FT

/-- `dεII_dτII(::GrainBoundarySliding, τ; T, P, d)` -/
def dεII_dτII (q : Params α) (τ T P d : α) : α :=
  rpow (τ * q.FT) (q.n - 1) * rpow d q.p * q.A * q.FT * q.n *
    exp (-(q.E + P * q.V) / (q.R * T)) * q.FE⁻¹

/-- `dτII_dεII(::GrainBoundarySliding, ε; T, P, d)` -/
def dτII_dεII (q : Params α) (ε T P d : α) : α :=
  q.FE * rpow q.A (-q.n⁻¹) * rpow d (-q.p * q.n⁻¹) * rpow (ε * q.FE) (q.n⁻¹ - 1) *
    exp ((q.E + P * q.V) / (q.n * q.R * T)) / (q.FT * q.n)

end Generic

/-- Diffusion creep with `r = 0`; evaluated at `f = 1`. -/
def Params.toDiffusion (q : Params ℝ) : Diffusion.Params ℝ :=
  { n := q.n, r := 0, p := q.p, A := q.A, E := q.E, V := q.V, R := q.R, FT := q.FT,
    FE := q.FE }

/-- Parameters of a `GrainBoundarySliding`. The constructor throws an `ArgumentError` unless `n`
and `R` are positive and `A` is not negative. `CorrectionFactor` returns
`(FT, FE) = (√3, 2/√3)`, `(2, 2)` or `(1, 1)`. -/
structure Params.Valid (q : Params ℝ) : Prop where
  n_pos : 0 < q.n
  A_nonneg : 0 ≤ q.A
  R_pos : 0 < q.R
  FT_pos : 0 < q.FT
  FE_pos : 0 < q.FE

variable {q : Params ℝ} {T P d : ℝ}

theorem Params.Valid.toDiffusion (hq : q.Valid) : q.toDiffusion.Valid :=
  ⟨hq.n_pos, hq.A_nonneg, hq.R_pos, hq.FT_pos, hq.FE_pos⟩

theorem εII_eq (τ : ℝ) : εII q τ T P d = Diffusion.εII q.toDiffusion τ T P 1 d := by
  change q.A * (τ * q.FT) ^ q.n * d ^ q.p * Real.exp _ / q.FE =
    q.A * (τ * q.FT) ^ q.n * (1 : ℝ) ^ (0 : ℝ) * d ^ q.p * Real.exp _ / q.FE
  simp [Params.toDiffusion]

theorem τII_eq (ε : ℝ) : τII q ε T P d = Diffusion.τII q.toDiffusion ε T P 1 d := by
  change q.A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * d ^ (-q.p * q.n⁻¹) *
      Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / q.FT =
    q.A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * (1 : ℝ) ^ (-((0 : ℝ) * q.n⁻¹)) *
      d ^ (-(q.p * q.n⁻¹)) * Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / q.FT
  rw [Real.one_rpow, neg_mul, mul_one]

theorem dεII_dτII_eq (τ : ℝ) :
    dεII_dτII q τ T P d = Diffusion.dεII_dτII q.toDiffusion τ T P 1 d := by
  change (τ * q.FT) ^ (q.n - 1) * d ^ q.p * q.A * q.FT * q.n * Real.exp _ * q.FE⁻¹ =
    (τ * q.FT) ^ (q.n - 1) * (1 : ℝ) ^ (0 : ℝ) * d ^ q.p * q.A * q.FT * q.n *
      Real.exp ((-q.E - P * q.V) / (q.R * T)) * q.FE⁻¹
  rw [Real.one_rpow, mul_one, show -q.E - P * q.V = -(q.E + P * q.V) by ring]

theorem dτII_dεII_eq (ε : ℝ) :
    dτII_dεII q ε T P d = Diffusion.dτII_dεII q.toDiffusion ε T P 1 d := by
  change q.FE * q.A ^ (-q.n⁻¹) * d ^ (-q.p * q.n⁻¹) * (ε * q.FE) ^ (q.n⁻¹ - 1) *
      Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / (q.FT * q.n) =
    q.FE * q.A ^ (-q.n⁻¹) * (1 : ℝ) ^ (-((0 : ℝ) * q.n⁻¹)) * d ^ (-(q.p * q.n⁻¹)) *
      (ε * q.FE) ^ (q.n⁻¹ - 1) * Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / (q.FT * q.n)
  rw [Real.one_rpow, neg_mul, mul_one]

/-- Parameters used by the witnesses: `n = 3.5`, `p = -2`. -/
def gbsExample : Params ℝ := ⟨3.5, -2, 1, 4e5, 1.8e-5, 8.3, 1, 1⟩

theorem gbsExample_valid : gbsExample.Valid := by
  constructor <;> norm_num [gbsExample]

/-- Invariant: the strain rate is positive for a positive stress.
The prefactor is positive: the mechanism is active. -/
theorem εII_pos (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    0 < εII q τ T P d := by
  rw [εII_eq]; exact Diffusion.εII_pos hq.toDiffusion hA hT one_pos hd hτ

theorem εII_pos_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- Invariant: the strain rate increases strictly with stress, starting at zero stress.
The prefactor is positive: the mechanism is active. -/
theorem εII_strictMonoOn (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hd : 0 < d) :
    StrictMonoOn (fun τ => εII q τ T P d) (Set.Ici 0) := by
  simp only [εII_eq]; exact Diffusion.εII_strictMonoOn hq.toDiffusion hA hT one_pos hd

theorem εII_strictMonoOn_witness :
    ∃ (q : Params ℝ) (T _P d : ℝ), q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < d :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, one_pos, by norm_num, by norm_num⟩

/-- Invariant: for an activation enthalpy `E + P V > 0`, the material weakens with temperature.
The prefactor is positive: the mechanism is active. -/
theorem εII_strictMonoOn_T (hq : q.Valid) (hA : 0 < q.A) (hQ : 0 < q.E + P * q.V) (hd : 0 < d)
    {τ : ℝ} (hτ : 0 < τ) : StrictMonoOn (fun T => εII q τ T P d) (Set.Ioi 0) := by
  simp only [εII_eq]; exact Diffusion.εII_strictMonoOn_T hq.toDiffusion hA hQ one_pos hd hτ

theorem εII_strictMonoOn_T_witness : ∃ (q : Params ℝ) (P d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < q.E + P * q.V ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨gbsExample, 1e9, 1e-3, gbsExample_valid, one_pos, by norm_num [gbsExample], by norm_num, 1,
    one_pos⟩

/-- "`p` is the exponent of grain size, negative if a smaller grain size weakens the material".
The prefactor is positive: the mechanism is active. -/
theorem εII_strictAntiOn_d (hq : q.Valid) (hA : 0 < q.A) (hp : q.p < 0) (hT : 0 < T) {τ : ℝ}
    (hτ : 0 < τ) :
    StrictAntiOn (fun d => εII q τ T P d) (Set.Ioi 0) := by
  simp only [εII_eq]; exact Diffusion.εII_strictAntiOn_d hq.toDiffusion hA hp hT one_pos hτ

theorem εII_strictAntiOn_d_witness : ∃ (q : Params ℝ) (T _P : ℝ),
    q.Valid ∧ 0 < q.A ∧ q.p < 0 ∧ 0 < T ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨gbsExample, 1500, 1e9, gbsExample_valid, one_pos, by norm_num [gbsExample], by norm_num, 1,
    one_pos⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other": the strain rate at the stress
that `compute_τII` returns is the given one.
The prefactor is positive: the mechanism is active. -/
theorem εII_τII (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hd : 0 < d) {ε : ℝ} (hε : 0 < ε) :
    εII q (τII q ε T P d) T P d = ε := by
  rw [εII_eq, τII_eq]; exact Diffusion.εII_τII hq.toDiffusion hA hT one_pos hd hε

theorem εII_τII_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other": the stress at the strain rate
that `compute_εII` returns is the given one.
The prefactor is positive: the mechanism is active. -/
theorem τII_εII (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    τII q (εII q τ T P d) T P d = τ := by
  rw [εII_eq, τII_eq]; exact Diffusion.τII_εII hq.toDiffusion hA hT one_pos hd hτ

theorem τII_εII_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- Invariant: `dεII_dτII` is the derivative of `compute_εII` with respect to stress. -/
theorem hasDerivAt_εII (hq : q.Valid) (hT : 0 < T) (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) :
    HasDerivAt (fun τ => εII q τ T P d) (dεII_dτII q τ T P d) τ := by
  simp only [εII_eq, dεII_dτII_eq]
  exact Diffusion.hasDerivAt_εII hq.toDiffusion hT one_pos hd hτ

theorem hasDerivAt_εII_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < T ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, by norm_num, by norm_num, 1, one_pos⟩

/-- Invariant: at zero stress `dεII_dτII` is the one-sided derivative of `compute_εII` if `n ≥ 1`.
For `n < 1` that derivative is infinite. -/
theorem hasDerivWithinAt_εII_zero (hq : q.Valid) (hn : 1 ≤ q.n) (hT : 0 < T) (hd : 0 < d) :
    HasDerivWithinAt (fun τ => εII q τ T P d) (dεII_dτII q 0 T P d) (Set.Ici 0) 0 := by
  simp only [εII_eq, dεII_dτII_eq]
  exact Diffusion.hasDerivWithinAt_εII_zero hq.toDiffusion hn hT one_pos hd

theorem hasDerivWithinAt_εII_zero_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 1 ≤ q.n ∧ 0 < T ∧ 0 < d :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, by norm_num [gbsExample], by norm_num,
    by norm_num⟩

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate.
The prefactor is positive: the mechanism is active. -/
theorem hasDerivAt_τII (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hd : 0 < d) {ε : ℝ}
    (hε : 0 < ε) :
    HasDerivAt (fun ε => τII q ε T P d) (dτII_dεII q ε T P d) ε := by
  simp only [τII_eq, dτII_dεII_eq]
  exact Diffusion.hasDerivAt_τII hq.toDiffusion hA hT one_pos hd hε

theorem hasDerivAt_τII_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, one_pos, by norm_num, by norm_num, 1, one_pos⟩

/-- "`A = 0` switches the mechanism off: the strain rate and `dεII_dτII` are zero at any finite
stress". At zero stress and for `n < 1`, `dεII_dτII` multiplies the zero by an infinite power. -/
theorem εII_zero_prefactor (hq : q.Valid) (hA : q.A = 0) (hT : 0 < T) (hd : 0 < d) {τ : ℝ}
    (hτ : 0 ≤ τ) (hn : 0 < τ ∨ 1 ≤ q.n) :
    εII q τ T P d = 0 ∧ dεII_dτII q τ T P d = 0 := by
  rw [εII_eq, dεII_dτII_eq]
  exact Diffusion.εII_zero_prefactor hq.toDiffusion hA hT one_pos hd hτ hn

theorem εII_zero_prefactor_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ q.A = 0 ∧ 0 < T ∧ 0 < d ∧ ∃ τ : ℝ, 0 ≤ τ ∧ (0 < τ ∨ 1 ≤ q.n) :=
  ⟨{ gbsExample with A := 0 }, 1500, 1e9, 1e-3, by constructor <;> norm_num [gbsExample], rfl,
    by norm_num, by norm_num, 1, zero_le_one, Or.inl one_pos⟩

/-- "`A = 0` switches the mechanism off: [...] `compute_τII` returns `Inf` for a positive strain
rate": the stress at a given strain rate grows without bound as `A` decreases to zero. -/
theorem τII_tendsto_prefactor (hq : q.Valid) (hT : 0 < T) (hd : 0 < d) {ε : ℝ} (hε : 0 < ε) :
    Tendsto (fun A => τII { q with A := A } ε T P d) (𝓝[>] 0) atTop := by
  simp only [τII_eq]
  exact Diffusion.τII_tendsto_prefactor hq.toDiffusion hT one_pos hd hε

theorem τII_tendsto_prefactor_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < T ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨gbsExample, 1500, 1e9, 1e-3, gbsExample_valid, by norm_num, by norm_num, 1, one_pos⟩

def entries : List Registry.Entry := [
  { thm := ``εII_pos, id := "gbs-rate-positive" },
  { thm := ``εII_strictMonoOn, id := "gbs-rate-increases-with-stress" },
  { thm := ``εII_strictMonoOn_T, id := "gbs-rate-increases-with-temperature" },
  { thm := ``εII_strictAntiOn_d, id := "gbs-rate-decreases-with-grain-size" },
  { thm := ``εII_τII, id := "gbs-rate-inverts-stress" },
  { thm := ``τII_εII, id := "gbs-stress-inverts-rate" },
  { thm := ``hasDerivAt_εII, id := "gbs-rate-derivative" },
  { thm := ``hasDerivWithinAt_εII_zero, id := "gbs-rate-derivative-at-zero" },
  { thm := ``hasDerivAt_τII, id := "gbs-stress-derivative" },
  { thm := ``εII_zero_prefactor, id := "gbs-rate-zero-without-prefactor" },
  { thm := ``τII_tendsto_prefactor, id := "gbs-stress-unbounded-without-prefactor" }]

end GeoParamsSpec.GBS

end
