module

public import GeoParamsSpec.CreepLaw.Dislocation

/-!
# Diffusion creep

Specification of `DiffusionCreep` in `src/CreepLaw/DiffusionCreep.jl`:

  ε̇ = A (τ F_T)ⁿ fʳ dᵖ exp(-(E + P V) / (R T)) / F_E

With the grain-size factor `dᵖ` folded into `A`, this is dislocation creep, so
every theorem is transferred from `GeoParamsSpec.Dislocation`.

The theorems assume the parameters that the constructor accepts (`Params.Valid`), a temperature
`T > 0` in Kelvin, `f > 0` and a grain size `d > 0`; the docstring of `DiffusionCreep` states all
three. `d` stands for the stored grain size, which the constructor requires to be positive, and
for one passed at runtime. The unit of `A` is not modeled.

Theorems that need an active mechanism assume a positive prefactor, `0 < A`, on top of
`Params.Valid`, which admits `A = 0`.
-/

@[expose] public section

namespace GeoParamsSpec.Diffusion

open Scalar Filter Topology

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

/-- Parameters of a `DiffusionCreep`. The constructor throws an `ArgumentError` unless `n` and `R`
are positive and `A` is not negative. `CorrectionFactor` returns
`(FT, FE) = (√3, 2/√3)`, `(2, 2)` or `(1, 1)`. -/
structure Params.Valid (q : Params ℝ) : Prop where
  n_pos : 0 < q.n
  A_nonneg : 0 ≤ q.A
  R_pos : 0 < q.R
  FT_pos : 0 < q.FT
  FE_pos : 0 < q.FE

variable {q : Params ℝ} {T P f d : ℝ}

theorem Params.Valid.toDislocation (hq : q.Valid) (hd : 0 < d) : (q.toDislocation d).Valid :=
  ⟨hq.n_pos, mul_nonneg hq.A_nonneg (Real.rpow_nonneg hd.le _), hq.R_pos, hq.FT_pos, hq.FE_pos⟩

theorem Params.toDislocation_A_pos (hA : 0 < q.A) (hd : 0 < d) : 0 < (q.toDislocation d).A :=
  mul_pos hA (Real.rpow_pos_of_pos hd _)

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
  rw [Real.mul_rpow hq.A_nonneg (Real.rpow_nonneg hd.le _), ← Real.rpow_mul hd.le]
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

/-- Parameters used by the witnesses: `n = 1`, `r = 1`, `p = -3`. -/
def wetExample : Params ℝ := ⟨1, 1, -3, 1, 3e5, 1e-5, 8.3, 1, 1⟩

theorem wetExample_valid : wetExample.Valid := by
  constructor <;> norm_num [wetExample]

/-- Invariant: the strain rate is positive for a positive stress.
The prefactor is positive: the mechanism is active. -/
theorem εII_pos (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) {τ : ℝ}
    (hτ : 0 < τ) :
    0 < εII q τ T P f d := by
  rw [εII_eq]; exact Dislocation.εII_pos (hq.toDislocation hd) (Params.toDislocation_A_pos hA hd) hT
    hf hτ

theorem εII_pos_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, one_pos, by norm_num, by norm_num,
    by norm_num, 1, one_pos⟩

/-- Invariant: the strain rate increases strictly with stress, starting at zero stress.
The prefactor is positive: the mechanism is active. -/
theorem εII_strictMonoOn (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) :
    StrictMonoOn (fun τ => εII q τ T P f d) (Set.Ici 0) := by
  simp only [εII_eq]; exact Dislocation.εII_strictMonoOn (hq.toDislocation hd)
    (Params.toDislocation_A_pos hA hd) hT hf

theorem εII_strictMonoOn_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < f ∧ 0 < d :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, one_pos, by norm_num, by norm_num,
    by norm_num⟩

/-- Invariant: for an activation enthalpy `E + P V > 0`, the material weakens with temperature.
The prefactor is positive: the mechanism is active. -/
theorem εII_strictMonoOn_T (hq : q.Valid) (hA : 0 < q.A) (hQ : 0 < q.E + P * q.V) (hf : 0 < f)
    (hd : 0 < d) {τ : ℝ} (hτ : 0 < τ) : StrictMonoOn (fun T => εII q τ T P f d) (Set.Ioi 0) := by
  simp only [εII_eq]
  exact Dislocation.εII_strictMonoOn_T (hq.toDislocation hd) (Params.toDislocation_A_pos hA hd) hQ
    hf hτ

theorem εII_strictMonoOn_T_witness : ∃ (q : Params ℝ) (P f d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < q.E + P * q.V ∧ 0 < f ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1e9, 1e8, 1e-3, wetExample_valid, one_pos, by norm_num [wetExample], by norm_num,
    by norm_num, 1, one_pos⟩

/-- "`p` is the exponent of grain size, negative if a smaller grain size weakens the material".
The prefactor is positive: the mechanism is active. -/
theorem εII_strictAntiOn_d (hq : q.Valid) (hA : 0 < q.A) (hp : q.p < 0) (_hT : 0 < T) (hf : 0 < f)
    {τ : ℝ} (hτ : 0 < τ) : StrictAntiOn (fun d => εII q τ T P f d) (Set.Ioi 0) := by
  intro a ha b hb hab
  have := hq.FT_pos; have := hq.FE_pos
  have hpow : b ^ q.p < a ^ q.p := Real.rpow_lt_rpow_of_neg ha hab hp
  change q.A * (τ * q.FT) ^ q.n * f ^ q.r * b ^ q.p * Real.exp _ / q.FE <
    q.A * (τ * q.FT) ^ q.n * f ^ q.r * a ^ q.p * Real.exp _ / q.FE
  gcongr

theorem εII_strictAntiOn_d_witness : ∃ (q : Params ℝ) (T _P f : ℝ),
    q.Valid ∧ 0 < q.A ∧ q.p < 0 ∧ 0 < T ∧ 0 < f ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, wetExample_valid, one_pos, by norm_num [wetExample], by norm_num,
    by norm_num, 1, one_pos⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other": the strain rate at the stress
that `compute_τII` returns is the given one.
The prefactor is positive: the mechanism is active. -/
theorem εII_τII (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) {ε : ℝ}
    (hε : 0 < ε) :
    εII q (τII q ε T P f d) T P f d = ε := by
  rw [εII_eq, τII_eq hq hd]; exact Dislocation.εII_τII (hq.toDislocation hd)
    (Params.toDislocation_A_pos hA hd) hT hf hε

theorem εII_τII_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, one_pos, by norm_num, by norm_num,
    by norm_num, 1, one_pos⟩

/-- "`compute_εII` and `compute_τII` are inverses of each other": the stress at the strain rate
that `compute_εII` returns is the given one.
The prefactor is positive: the mechanism is active. -/
theorem τII_εII (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) {τ : ℝ}
    (hτ : 0 < τ) :
    τII q (εII q τ T P f d) T P f d = τ := by
  rw [εII_eq, τII_eq hq hd]; exact Dislocation.τII_εII (hq.toDislocation hd)
    (Params.toDislocation_A_pos hA hd) hT hf hτ

theorem τII_εII_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, one_pos, by norm_num, by norm_num,
    by norm_num, 1, one_pos⟩

/-- "returns the derivative of strainrate versus stress" (`dεII_dτII`). -/
theorem hasDerivAt_εII (hq : q.Valid) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) {τ : ℝ}
    (hτ : 0 < τ) : HasDerivAt (fun τ => εII q τ T P f d) (dεII_dτII q τ T P f d) τ := by
  simp only [εII_eq, dεII_dτII_eq]
  exact Dislocation.hasDerivAt_εII (hq.toDislocation hd) hT hf hτ

theorem hasDerivAt_εII_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, by norm_num, by norm_num, by norm_num, 1,
    one_pos⟩

/-- "returns the derivative of strainrate versus stress" (`dεII_dτII`), at zero stress from the
right and for `n ≥ 1`. For `n < 1` that derivative is infinite. -/
theorem hasDerivWithinAt_εII_zero (hq : q.Valid) (hn : 1 ≤ q.n) (hT : 0 < T) (hf : 0 < f)
    (hd : 0 < d) :
    HasDerivWithinAt (fun τ => εII q τ T P f d) (dεII_dτII q 0 T P f d) (Set.Ici 0) 0 := by
  simp only [εII_eq, dεII_dτII_eq]
  exact Dislocation.hasDerivWithinAt_εII_zero (hq.toDislocation hd) hn hT hf

theorem hasDerivWithinAt_εII_zero_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 1 ≤ q.n ∧ 0 < T ∧ 0 < f ∧ 0 < d :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, le_refl _, by norm_num, by norm_num,
    by norm_num⟩

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate.
The prefactor is positive: the mechanism is active. -/
theorem hasDerivAt_τII (hq : q.Valid) (hA : 0 < q.A) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d) {ε : ℝ}
    (hε : 0 < ε) : HasDerivAt (fun ε => τII q ε T P f d) (dτII_dεII q ε T P f d) ε := by
  simp only [τII_eq hq hd, dτII_dεII_eq hq hd]
  exact Dislocation.hasDerivAt_τII (hq.toDislocation hd) (Params.toDislocation_A_pos hA hd) hT hf hε

theorem hasDerivAt_τII_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, one_pos, by norm_num, by norm_num,
    by norm_num, 1, one_pos⟩

/-- "With `f = 0` and `r > 0` the strain rate is zero at any stress". -/
theorem εII_zero_fugacity (hq : q.Valid) (hr : 0 < q.r) (hT : 0 < T) (hd : 0 < d) {τ : ℝ}
    (hτ : 0 ≤ τ) : εII q τ T P 0 d = 0 := by
  rw [εII_eq]; exact Dislocation.εII_zero_fugacity (hq.toDislocation hd) hr hT hτ

theorem εII_zero_fugacity_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < q.r ∧ 0 < T ∧ 0 < d ∧ ∃ τ : ℝ, 0 ≤ τ :=
  ⟨wetExample, 1500, 1e9, 1e-3, wetExample_valid, one_pos, by norm_num, by norm_num, 1,
    zero_le_one⟩

/-- "With `f = 0` and `r > 0` [...] `compute_τII` returns `Inf`": the stress at a given strain rate
grows without bound as `f` decreases to zero.
The prefactor is positive: the mechanism is active. -/
theorem τII_tendsto_fugacity (hq : q.Valid) (hA : 0 < q.A) (hr : 0 < q.r) (hT : 0 < T) (hd : 0 < d)
    {ε : ℝ} (hε : 0 < ε) : Tendsto (fun f => τII q ε T P f d) (𝓝[>] 0) atTop := by
  simp only [τII_eq hq hd]
  exact Dislocation.τII_tendsto_fugacity (hq.toDislocation hd) (Params.toDislocation_A_pos hA hd) hr
    hT hε

theorem τII_tendsto_fugacity_witness : ∃ (q : Params ℝ) (T _P d : ℝ),
    q.Valid ∧ 0 < q.A ∧ 0 < q.r ∧ 0 < T ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e-3, wetExample_valid, one_pos, one_pos, by norm_num, by norm_num, 1,
    one_pos⟩

/-- "`A = 0` switches the mechanism off: the strain rate and `dεII_dτII` are zero at any finite
stress". At zero stress and for `n < 1`, `dεII_dτII` multiplies the zero by an infinite power. -/
theorem εII_zero_prefactor (hq : q.Valid) (hA : q.A = 0) (hT : 0 < T) (hf : 0 < f) (hd : 0 < d)
    {τ : ℝ} (hτ : 0 ≤ τ) (hn : 0 < τ ∨ 1 ≤ q.n) :
    εII q τ T P f d = 0 ∧ dεII_dτII q τ T P f d = 0 := by
  rw [εII_eq, dεII_dτII_eq]
  exact Dislocation.εII_zero_prefactor (hq.toDislocation hd)
    (by simp [Params.toDislocation, hA]) hT hf hτ hn

theorem εII_zero_prefactor_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ q.A = 0 ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ τ : ℝ, 0 ≤ τ ∧ (0 < τ ∨ 1 ≤ q.n) :=
  ⟨{ wetExample with A := 0 }, 1500, 1e9, 1e8, 1e-3, by constructor <;> norm_num [wetExample],
    rfl, by norm_num, by norm_num, by norm_num, 1, zero_le_one, Or.inl one_pos⟩

/-- "`A = 0` switches the mechanism off: [...] `compute_τII` returns `Inf` for a positive strain
rate": the stress at a given strain rate grows without bound as `A` decreases to zero. -/
theorem τII_tendsto_prefactor (hq : q.Valid) (_hT : 0 < T) (hf : 0 < f) (hd : 0 < d) {ε : ℝ}
    (hε : 0 < ε) : Tendsto (fun A => τII { q with A := A } ε T P f d) (𝓝[>] 0) atTop := by
  have := hq.FE_pos
  have hexp : -q.n⁻¹ < 0 := neg_lt_zero.2 (inv_pos.2 hq.n_pos)
  change Tendsto (fun A : ℝ => A ^ (-q.n⁻¹) * (ε * q.FE) ^ q.n⁻¹ * f ^ (-(q.r * q.n⁻¹)) *
    d ^ (-(q.p * q.n⁻¹)) * Real.exp ((q.E + P * q.V) / (q.n * q.R * T)) / q.FT) _ _
  exact ((((tendsto_rpow_neg_nhdsGT_zero hexp).atTop_mul_const (by positivity)).atTop_mul_const
    (by positivity)).atTop_mul_const (by positivity)).atTop_mul_const (Real.exp_pos _)
    |>.atTop_div_const hq.FT_pos

theorem τII_tendsto_prefactor_witness : ∃ (q : Params ℝ) (T _P f d : ℝ),
    q.Valid ∧ 0 < T ∧ 0 < f ∧ 0 < d ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨wetExample, 1500, 1e9, 1e8, 1e-3, wetExample_valid, by norm_num, by norm_num, by norm_num, 1,
    one_pos⟩

def entries : List Registry.Entry := [
  { thm := ``εII_pos, id := "diffusion-rate-positive" },
  { thm := ``εII_strictMonoOn, id := "diffusion-rate-increases-with-stress" },
  { thm := ``εII_strictMonoOn_T, id := "diffusion-rate-increases-with-temperature" },
  { thm := ``εII_strictAntiOn_d, id := "diffusion-rate-decreases-with-grain-size" },
  { thm := ``εII_τII, id := "diffusion-rate-inverts-stress" },
  { thm := ``τII_εII, id := "diffusion-stress-inverts-rate" },
  { thm := ``hasDerivAt_εII, id := "diffusion-rate-derivative" },
  { thm := ``hasDerivWithinAt_εII_zero, id := "diffusion-rate-derivative-at-zero" },
  { thm := ``hasDerivAt_τII, id := "diffusion-stress-derivative" },
  { thm := ``εII_zero_fugacity, id := "diffusion-rate-zero-without-fugacity" },
  { thm := ``τII_tendsto_fugacity, id := "diffusion-stress-unbounded-without-fugacity" },
  { thm := ``εII_zero_prefactor, id := "diffusion-rate-zero-without-prefactor" },
  { thm := ``τII_tendsto_prefactor, id := "diffusion-stress-unbounded-without-prefactor" }]

end GeoParamsSpec.Diffusion

end
