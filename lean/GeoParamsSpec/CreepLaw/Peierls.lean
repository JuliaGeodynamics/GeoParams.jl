module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Peierls creep

Specification of `PeierlsCreep` in `src/CreepLaw/PeierlsCreep.jl`:

  ε̇ = A exp(-(E / (R T)) max(1 - (F_T τ / τ_P)^o, 0)^q) / F_E,

with its inverse, constant outside the strain rates of `0 ≤ F_T τ ≤ τ_P`, and of
`NonLinearPeierlsCreep` in `src/CreepLaw/NonLinearPeierlsCreep.jl`:

  ε̇ = A (τ F_T)ⁿ exp(-(E / (R T)) max(1 - (τ F_T / τ_P)^o, 0)^q) / F_E.

The constructors reject the parameters outside `Params.Valid` and `Params.ValidNonlinear` with an
`ArgumentError`. `PeierlsCreep` stores `n` without using it, so its theorems do not constrain it.
The temperature is a call argument; every theorem takes it positive, as an absolute temperature is.

The strain rates and the stress are computed again in `Float64` when a `Float32` evaluation leaves
the normal range of the type. The derivatives `dεII_dτII` and `dτII_dεII` of `PeierlsCreep` and
`dεII_dτII` of `NonLinearPeierlsCreep` are computed by automatic differentiation and are not
modeled.
-/

@[expose] public section

namespace GeoParamsSpec.Peierls

open Scalar

structure Params (α : Type) where
  n : α
  q : α
  o : α
  TauP : α
  A : α
  E : α
  R : α
  FT : α
  FE : α

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::PeierlsCreep, τ; T)` -/
def εII (p : Params α) (τ T : α) : α :=
  let b := 1 - rpow (p.FT * τ / p.TauP) p.o
  let barrier := if lt b 0 then 0 else b
  p.A * exp (-(p.E / (p.R * T)) * rpow barrier p.q) / p.FE

/-- `peierls_stress_fraction(y, q_inv, o_inv)` -/
def stressFraction (y q_inv o_inv : α) : α :=
  let x := if le 1 y then 0 else if le y 0 then 1 else 1 - rpow y q_inv
  rpow x o_inv

/-- `compute_τII(::PeierlsCreep, ε; T)`. For `r ≤ 0` Julia evaluates `log 0 = -Inf`, so that
`y = Inf` and the stress is zero. The logarithm of `ℝ` has no such value; here that case is a
branch. -/
def τII (p : Params α) (ε T : α) : α :=
  let r := p.FE * ε / p.A
  let y := -(p.R * T * log r / p.E)
  if le r 0 then 0 else p.TauP * stressFraction y p.q⁻¹ p.o⁻¹ / p.FT

/-- `compute_εII(::NonLinearPeierlsCreep, τ; T)` -/
def nonlinearεII (p : Params α) (τ T : α) : α :=
  let b := 1 - rpow (τ * p.FT / p.TauP) p.o
  let barrier := if isZero τ && !(isZero p.n && !isZero p.E) then 1 else if lt b 0 then 0 else b
  let ε := p.A * rpow (τ * p.FT) p.n * exp (-(p.E / (p.R * T)) * rpow barrier p.q) / p.FE
  if isZero p.A then 0 else ε

end Generic

/-- The parameters that the constructor of `PeierlsCreep` accepts; `FT` and `FE` come from
`CorrectionFactor`. -/
structure Params.Valid (p : Params ℝ) : Prop where
  q_pos : 0 < p.q
  o_pos : 0 < p.o
  TauP_pos : 0 < p.TauP
  A_pos : 0 < p.A
  E_pos : 0 < p.E
  R_pos : 0 < p.R
  FT_pos : 0 < p.FT
  FE_pos : 0 < p.FE

/-- The parameters that the constructor of `NonLinearPeierlsCreep` accepts; `FT` and `FE` come from
`CorrectionFactor`. -/
structure Params.ValidNonlinear (p : Params ℝ) : Prop where
  n_nonneg : 0 ≤ p.n
  q_pos : 0 < p.q
  o_pos : 0 < p.o
  TauP_pos : 0 < p.TauP
  A_nonneg : 0 ≤ p.A
  E_nonneg : 0 ≤ p.E
  R_pos : 0 < p.R
  FT_pos : 0 < p.FT
  FE_pos : 0 < p.FE

variable {p : Params ℝ} {T : ℝ}

theorem εII_def (τ T : ℝ) : εII p τ T =
    p.A * Real.exp (-(p.E / (p.R * T)) * max (1 - (p.FT * τ / p.TauP) ^ p.o) 0 ^ p.q) / p.FE := by
  have hb : (if Scalar.lt (1 - (p.FT * τ / p.TauP) ^ p.o) 0 then (0 : ℝ)
      else 1 - (p.FT * τ / p.TauP) ^ p.o) = max (1 - (p.FT * τ / p.TauP) ^ p.o) 0 := by
    simp only [Scalar.lt_real, decide_eq_true_eq]
    split_ifs with h
    · rw [max_eq_right h.le]
    · rw [max_eq_left (not_lt.1 h)]
  simp only [εII, Scalar.rpow_real, Scalar.exp_real]
  rw [hb]

/-- The barrier term `y` of `compute_τII`. -/
private noncomputable def barrier (p : Params ℝ) (ε T : ℝ) : ℝ :=
  -(p.R * T * Real.log (p.FE * ε / p.A) / p.E)

/-- `compute_τII` for a barrier term in `[0, 1]`: at the ends the clamped values are those of the
formula. -/
private theorem τII_of_mem (hq : 0 < p.q) {ε : ℝ} (hr : 0 < p.FE * ε / p.A)
    (h0 : 0 ≤ barrier p ε T) (h1 : barrier p ε T ≤ 1) :
    τII p ε T = p.TauP * (1 - barrier p ε T ^ p.q⁻¹) ^ p.o⁻¹ / p.FT := by
  have hx : (if Scalar.le 1 (barrier p ε T) then (0 : ℝ) else if Scalar.le (barrier p ε T) 0 then 1
      else 1 - barrier p ε T ^ p.q⁻¹) = 1 - barrier p ε T ^ p.q⁻¹ := by
    simp only [Scalar.le_real, decide_eq_true_eq]
    split_ifs with h h'
    · rw [le_antisymm h1 h, Real.one_rpow, sub_self]
    · rw [le_antisymm h' h0, Real.zero_rpow (inv_ne_zero hq.ne'), sub_zero]
    · rfl
  change (if Scalar.le (p.FE * ε / p.A) 0 then (0 : ℝ) else p.TauP * (if Scalar.le 1 (barrier p ε T)
    then (0 : ℝ) else if Scalar.le (barrier p ε T) 0 then 1 else 1 - barrier p ε T ^ p.q⁻¹) ^ p.o⁻¹
    / p.FT) = _
  rw [hx]
  simp [not_le.2 hr]

theorem nonlinearεII_def (ho : 0 < p.o) (τ T : ℝ) : nonlinearεII p τ T =
    p.A * (τ * p.FT) ^ p.n *
      Real.exp (-(p.E / (p.R * T)) * max (1 - (τ * p.FT / p.TauP) ^ p.o) 0 ^ p.q) / p.FE := by
  have hb : (if (Scalar.isZero τ && !(Scalar.isZero p.n && !Scalar.isZero p.E)) = true then (1 : ℝ)
      else if Scalar.lt (1 - (τ * p.FT / p.TauP) ^ p.o) 0 then 0
      else 1 - (τ * p.FT / p.TauP) ^ p.o) = max (1 - (τ * p.FT / p.TauP) ^ p.o) 0 := by
    by_cases h0 : τ = 0
    · simp [h0, Real.zero_rpow ho.ne']
    · simp only [h0, Scalar.isZero_real, Scalar.lt_real, decide_false, Bool.false_and,
        Bool.false_eq_true, ite_false, decide_eq_true_eq]
      split_ifs with h
      · rw [max_eq_right h.le]
      · rw [max_eq_left (not_lt.1 h)]
  simp only [nonlinearεII, Scalar.rpow_real, Scalar.exp_real]
  rw [hb]
  simp only [Scalar.isZero_real, decide_eq_true_eq]
  split_ifs with hA
  · simp [hA]
  · rfl

/-- The strain rate of `NonLinearPeierlsCreep` for a stress `τ ≥ 0`, from its docstring:
"``γ̇ = A σ_d^n exp(-E/RT (1 - (σ_d/σ_p)^o)^q)``" and "Above the Peierls stress the term
``1 - (σ_d/σ_p)^o`` is replaced by zero". The branches of the code at `τ = 0` and `A = 0` do not
change the value. The laboratory strain rate of the docstring is `F_E` times the invariant, and
`σ_d = F_T τ`. -/
theorem nonlinearεII_formula (hp : p.ValidNonlinear) (_hT : 0 < T) {τ : ℝ} (_hτ : 0 ≤ τ) :
    p.FE * nonlinearεII p τ T = p.A * (p.FT * τ) ^ p.n *
      Real.exp (-p.E / (p.R * T) * max (1 - (p.FT * τ / p.TauP) ^ p.o) 0 ^ p.q) := by
  have := hp.FE_pos
  rw [nonlinearεII_def hp.o_pos, mul_comm τ, neg_div]
  field_simp

/-- The stresses `0 ≤ F_T τ ≤ τ_P` that the formula of `PeierlsCreep` describes. -/
noncomputable def domain (p : Params ℝ) : Set ℝ := Set.Icc 0 (p.TauP / p.FT)

private theorem scaled_mem (hp : p.Valid) {τ : ℝ} (hτ : τ ∈ domain p) :
    0 ≤ p.FT * τ / p.TauP ∧ p.FT * τ / p.TauP ≤ 1 := by
  have := hp.FT_pos; have := hp.TauP_pos
  obtain ⟨h0, h1⟩ := hτ
  refine ⟨by positivity, (div_le_one hp.TauP_pos).2 ?_⟩
  rwa [le_div_iff₀ hp.FT_pos, mul_comm] at h1

/-- Up to the Peierls stress the clamp of `compute_εII` is inactive. -/
private theorem εII_of_mem (hp : p.Valid) {τ : ℝ} (hτ : τ ∈ domain p) : εII p τ T =
    p.A * Real.exp (-(p.E / (p.R * T)) * (1 - (p.FT * τ / p.TauP) ^ p.o) ^ p.q) / p.FE := by
  obtain ⟨h0, h1⟩ := scaled_mem hp hτ
  rw [εII_def, max_eq_left (sub_nonneg.2 (Real.rpow_le_one h0 h1 hp.o_pos.le))]

/-- `compute_τII` inverts `compute_εII`, from the docstring of `PeierlsCreep`: "For stresses
``0 ≤ σ_d ≤ σ_p`` [...] `compute_τII` inverts `compute_εII`". -/
theorem τII_εII (hp : p.Valid) (hT : 0 < T) {τ : ℝ} (hτ : τ ∈ domain p) :
    τII p (εII p τ T) T = τ := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  obtain ⟨hx0, hx1⟩ := scaled_mem hp hτ
  set x := p.FT * τ / p.TauP
  have hy : 0 ≤ 1 - x ^ p.o := sub_nonneg.2 (Real.rpow_le_one hx0 hx1 hp.o_pos.le)
  have hz0 : 0 ≤ (1 - x ^ p.o) ^ p.q := Real.rpow_nonneg hy _
  have hz1 : (1 - x ^ p.o) ^ p.q ≤ 1 :=
    Real.rpow_le_one hy (by linarith [Real.rpow_nonneg hx0 p.o]) hp.q_pos.le
  have hr : p.FE * εII p τ T / p.A = Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) := by
    rw [εII_of_mem hp hτ]; simp only [x]; field_simp
  have hb : barrier p (εII p τ T) T = (1 - x ^ p.o) ^ p.q := by
    rw [barrier, hr, Real.log_exp]; field_simp
  rw [τII_of_mem hp.q_pos (by rw [hr]; positivity) (by rwa [hb]) (by rwa [hb]), hb,
    Real.rpow_rpow_inv hy hp.q_pos.ne', sub_sub_cancel, Real.rpow_rpow_inv hx0 hp.o_pos.ne']
  simp only [x]; field_simp

/-- The strain rate increases strictly with stress up to the Peierls stress, from the docstring of
`PeierlsCreep`: "For stresses ``0 ≤ σ_d ≤ σ_p`` the strain rate increases with stress". -/
theorem εII_strictMonoOn (hp : p.Valid) (hT : 0 < T) :
    StrictMonoOn (fun τ => εII p τ T) (domain p) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  obtain ⟨ha0, _⟩ := scaled_mem hp ha
  obtain ⟨_, hb1⟩ := scaled_mem hp hb
  simp only [εII_of_mem hp ha, εII_of_mem hp hb]
  have hx : p.FT * a / p.TauP < p.FT * b / p.TauP := by gcongr
  have ho : (p.FT * a / p.TauP) ^ p.o < (p.FT * b / p.TauP) ^ p.o :=
    Real.rpow_lt_rpow ha0 hx hp.o_pos
  have hb' : 0 ≤ 1 - (p.FT * b / p.TauP) ^ p.o :=
    sub_nonneg.2 (Real.rpow_le_one (by linarith) hb1 hp.o_pos.le)
  have hq : (1 - (p.FT * b / p.TauP) ^ p.o) ^ p.q < (1 - (p.FT * a / p.TauP) ^ p.o) ^ p.q :=
    Real.rpow_lt_rpow hb' (by linarith) hp.q_pos
  have hc : 0 < p.E / (p.R * T) := by positivity
  gcongr p.A * Real.exp ?_ / p.FE
  nlinarith

private theorem scaled_peierls (hp : p.Valid) : p.FT * (p.TauP / p.FT) / p.TauP = 1 := by
  have := hp.FT_pos; have := hp.TauP_pos; field_simp

/-- The ends of the range of strain rates, from the docstring of `PeierlsCreep`: "from
``A e^{-E/RT}`` to ``A``", at zero stress and at the Peierls stress `F_T τ = τ_P`. The laboratory
strain rate of the docstring is `F_E` times the invariant. -/
theorem εII_range (hp : p.Valid) (_hT : 0 < T) :
    p.FE * εII p 0 T = p.A * Real.exp (-p.E / (p.R * T)) ∧
      p.FE * εII p (p.TauP / p.FT) T = p.A := by
  have := hp.FE_pos; have := hp.R_pos
  constructor
  · rw [εII_def, mul_zero, zero_div, Real.zero_rpow hp.o_pos.ne', sub_zero, max_eq_left zero_le_one,
      Real.one_rpow, mul_one, neg_div]
    field_simp
  · rw [εII_def, scaled_peierls hp, Real.one_rpow, sub_self, max_self, Real.zero_rpow hp.q_pos.ne',
      mul_zero, Real.exp_zero]
    field_simp

/-- At and above the Peierls stress the strain rate is the constant ``A``, from the docstring of
`PeierlsCreep`: "Above the Peierls stress the term ``1 - (σ_d/σ_p)^o`` is replaced by zero, so that
the strain rate is ``A``". The laboratory strain rate of the docstring is `F_E` times the invariant.
-/
theorem εII_above (hp : p.Valid) (_hT : 0 < T) {τ : ℝ} (hτ : p.TauP / p.FT ≤ τ) :
    p.FE * εII p τ T = p.A := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.FE_pos
  have h1 : 1 ≤ p.FT * τ / p.TauP := by
    rw [le_div_iff₀ hp.TauP_pos, one_mul, mul_comm]; exact (div_le_iff₀ hp.FT_pos).1 hτ
  have := Real.one_le_rpow h1 hp.o_pos.le
  rw [εII_def, max_eq_right (by linarith), Real.zero_rpow hp.q_pos.ne', mul_zero, Real.exp_zero]
  field_simp

/-- The strain rate never decreases with stress, for all `τ ≥ 0`, below and above the Peierls
stress; from the docstring of `PeierlsCreep`: "the strain rate increases with stress from
``A e^{-E/RT}`` to ``A``" up to the Peierls stress, and is ``A`` above it. -/
theorem εII_monotoneOn (hp : p.Valid) (hT : 0 < T) :
    MonotoneOn (fun τ => εII p τ T) (Set.Ici 0) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  have ha0 : (0 : ℝ) ≤ a := ha
  simp only [εII_def]
  have ho : (p.FT * a / p.TauP) ^ p.o ≤ (p.FT * b / p.TauP) ^ p.o :=
    Real.rpow_le_rpow (by positivity) (by gcongr) hp.o_pos.le
  have hq : max (1 - (p.FT * b / p.TauP) ^ p.o) 0 ^ p.q ≤
      max (1 - (p.FT * a / p.TauP) ^ p.o) 0 ^ p.q :=
    Real.rpow_le_rpow (le_max_right _ _) (max_le_max (by linarith) le_rfl) hp.q_pos.le
  have hc : 0 < p.E / (p.R * T) := by positivity
  gcongr p.A * Real.exp ?_ / p.FE
  nlinarith

private theorem εII_zero (hp : p.Valid) :
    εII p 0 T = p.A * Real.exp (-(p.E / (p.R * T))) / p.FE := by
  rw [εII_def, mul_zero, zero_div, Real.zero_rpow hp.o_pos.ne', sub_zero, max_eq_left zero_le_one,
    Real.one_rpow, mul_one]

/-- The barrier term is at least one exactly up to the strain rate at zero stress. -/
private theorem one_le_barrier (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (h0 : 0 < ε) :
    1 ≤ barrier p ε T ↔ ε ≤ εII p 0 T := by
  have := hp.A_pos; have := hp.FE_pos; have := hp.E_pos; have := hp.R_pos
  have hRT : 0 < p.R * T := by positivity
  rw [εII_zero hp, barrier, ← neg_div, le_div_iff₀ hp.E_pos, one_mul, le_div_iff₀ hp.FE_pos,
    show ε * p.FE ≤ p.A * Real.exp (-(p.E / (p.R * T))) ↔
      p.FE * ε / p.A ≤ Real.exp (-(p.E / (p.R * T))) by
        rw [div_le_iff₀ hp.A_pos, mul_comm ε, mul_comm p.A],
    ← Real.log_le_iff_le_exp (by positivity), le_neg, ← neg_div, le_div_iff₀ hRT,
    mul_comm (p.R * T)]

/-- The barrier term is at most zero exactly from the strain rate at the Peierls stress. -/
private theorem barrier_nonpos (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (h0 : 0 < ε) :
    barrier p ε T ≤ 0 ↔ p.A / p.FE ≤ ε := by
  have := hp.A_pos; have := hp.FE_pos; have := hp.E_pos; have := hp.R_pos
  have hRT : 0 < p.R * T := by positivity
  rw [barrier, neg_nonpos, le_div_iff₀ hp.E_pos, zero_mul, mul_nonneg_iff_of_pos_left hRT,
    Real.log_nonneg_iff (by positivity), one_le_div₀ hp.A_pos, div_le_iff₀ hp.FE_pos, mul_comm ε]

/-- Strain rates up to the one at zero stress give zero stress, from the docstring of
`PeierlsCreep`: "`compute_τII` returns zero stress for strain rates ``γ̇ ≤ A e^{-E/RT}``,
the rate at zero stress".
-/
theorem τII_low (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (hε : ε ≤ εII p 0 T) : τII p ε T = 0 := by
  have := hp.A_pos; have := hp.FE_pos
  rcases le_or_gt ε 0 with h | h
  · have hr : p.FE * ε / p.A ≤ 0 :=
      div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hp.FE_pos.le h) hp.A_pos.le
    simp [τII, hr]
  · have hy := (one_le_barrier hp hT h).2 hε
    rw [barrier] at hy
    simp [τII, stressFraction, hy, Real.zero_rpow (inv_ne_zero hp.o_pos.ne')]

/-- Strain rates from ``A / F_E`` on give the Peierls stress, the smallest stress at which the law
reaches ``A / F_E``, from the docstring of `PeierlsCreep`: "and the Peierls stress ``σ_d = σ_p`` for
``γ̇ ≥ A``". -/
theorem τII_high (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (hε : p.A / p.FE ≤ ε) :
    τII p ε T = p.TauP / p.FT ∧ IsLeast {τ | 0 ≤ τ ∧ p.A / p.FE ≤ εII p τ T} (τII p ε T) := by
  have := hp.A_pos; have := hp.FE_pos; have := hp.FT_pos; have := hp.TauP_pos
  have h0 : 0 < ε := lt_of_lt_of_le (by positivity) hε
  have hy := (barrier_nonpos hp hT h0).2 hε
  have hr : ¬ p.FE * ε / p.A ≤ 0 := not_le.2 (by positivity)
  have hy1 : ¬ 1 ≤ barrier p ε T := by linarith
  have hτ : τII p ε T = p.TauP / p.FT := by
    rw [barrier] at hy hy1
    simp only [τII, stressFraction, Scalar.log_real, Scalar.rpow_real, Scalar.le_real,
      decide_eq_true_eq, hr, hy, hy1, ite_true, ite_false, Real.one_rpow, mul_one]
  have hP : εII p (p.TauP / p.FT) T = p.A / p.FE := by
    rw [eq_div_iff hp.FE_pos.ne', mul_comm]; exact εII_above hp hT le_rfl
  refine ⟨hτ, ?_⟩
  rw [hτ]
  refine ⟨⟨by positivity, hP.ge⟩, fun τ ⟨h, hA⟩ => not_lt.1 fun hlt => ?_⟩
  have hmem : p.TauP / p.FT ∈ domain p := ⟨by positivity, le_rfl⟩
  have := εII_strictMonoOn hp hT ⟨h, hlt.le⟩ hmem hlt
  simp only [hP] at this
  linarith

/-- `compute_εII` inverts `compute_τII` for the strain rates that the law reaches, from
`A e^{-E/RT} / F_E` to `A / F_E`, and the stress it gives lies in `0 ≤ F_T τ ≤ τ_P`; the converse of
`τII_εII`. -/
theorem εII_τII (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (h0 : εII p 0 T ≤ ε) (h1 : ε ≤ p.A / p.FE) :
    εII p (τII p ε T) T = ε ∧ τII p ε T ∈ domain p := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  have hε : 0 < ε := lt_of_lt_of_le (by rw [εII_zero hp]; positivity) h0
  have hr : 0 < p.FE * ε / p.A := by positivity
  have hy0 : 0 ≤ barrier p ε T := by
    rcases h1.eq_or_lt with h | h
    · rw [barrier, h, mul_div_cancel₀ _ hp.FE_pos.ne', div_self hp.A_pos.ne', Real.log_one]; simp
    · exact (not_le.1 fun h' => absurd ((barrier_nonpos hp hT hε).1 h') (not_le.2 h)).le
  have hy1 : barrier p ε T ≤ 1 := by
    rcases h0.eq_or_lt with h | h
    · rw [barrier, ← h, εII_zero hp, mul_div_cancel₀ _ hp.FE_pos.ne', mul_div_cancel_left₀ _
        hp.A_pos.ne', Real.log_exp]
      apply le_of_eq; field_simp
    · exact (not_le.1 fun h' => absurd ((one_le_barrier hp hT hε).1 h') (not_le.2 h)).le
  have hτ := τII_of_mem hp.q_pos hr hy0 hy1
  have hE : -(p.E / (p.R * T)) * barrier p ε T = Real.log (p.FE * ε / p.A) := by
    rw [barrier]; field_simp
  set y := barrier p ε T
  have hz0 : 0 ≤ y ^ p.q⁻¹ := Real.rpow_nonneg hy0 _
  have hz1 : y ^ p.q⁻¹ ≤ 1 := Real.rpow_le_one hy0 hy1 (inv_nonneg.2 hp.q_pos.le)
  have hw0 : 0 ≤ 1 - y ^ p.q⁻¹ := by linarith
  have hx0 : 0 ≤ (1 - y ^ p.q⁻¹) ^ p.o⁻¹ := Real.rpow_nonneg hw0 _
  have hx1 : (1 - y ^ p.q⁻¹) ^ p.o⁻¹ ≤ 1 :=
    Real.rpow_le_one hw0 (by linarith) (inv_nonneg.2 hp.o_pos.le)
  have hm : τII p ε T ∈ domain p := by
    rw [hτ]
    refine ⟨by positivity, ?_⟩
    gcongr
    nlinarith
  refine ⟨?_, hm⟩
  rw [εII_of_mem hp hm, hτ, show p.FT * (p.TauP * (1 - y ^ p.q⁻¹) ^ p.o⁻¹ / p.FT) / p.TauP =
    (1 - y ^ p.q⁻¹) ^ p.o⁻¹ by field_simp, Real.rpow_inv_rpow hw0 hp.o_pos.ne', sub_sub_cancel,
    Real.rpow_inv_rpow hy0 hp.q_pos.ne', hE, Real.exp_log hr]
  field_simp

/-- The strain rate of `NonLinearPeierlsCreep` increases strictly with stress for all `τ ≥ 0`, below
and above the Peierls stress; an invariant of the law. The constructor also accepts `n = 0`, for
which the strain rate is constant above the Peierls stress, and `A = 0`, for which it is zero. -/
theorem nonlinearεII_strictMonoOn (hp : p.ValidNonlinear) (hA : 0 < p.A) (hn : 0 < p.n)
    (hT : 0 < T) :
    StrictMonoOn (fun τ => nonlinearεII p τ T) (Set.Ici 0) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.FE_pos
  have := hp.E_nonneg; have := hp.R_pos
  have ha0 : (0 : ℝ) ≤ a := ha
  simp only [nonlinearεII_def hp.o_pos]
  have hn : (a * p.FT) ^ p.n < (b * p.FT) ^ p.n :=
    Real.rpow_lt_rpow (by positivity) (by gcongr) hn
  have ho : (a * p.FT / p.TauP) ^ p.o ≤ (b * p.FT / p.TauP) ^ p.o :=
    Real.rpow_le_rpow (by positivity) (by gcongr) hp.o_pos.le
  have hq : max (1 - (b * p.FT / p.TauP) ^ p.o) 0 ^ p.q ≤
      max (1 - (a * p.FT / p.TauP) ^ p.o) 0 ^ p.q :=
    Real.rpow_le_rpow (le_max_right _ _) (max_le_max (by linarith) le_rfl) hp.q_pos.le
  have hc : 0 ≤ p.E / (p.R * T) := by positivity
  have he : Real.exp (-(p.E / (p.R * T)) * max (1 - (a * p.FT / p.TauP) ^ p.o) 0 ^ p.q) ≤
      Real.exp (-(p.E / (p.R * T)) * max (1 - (b * p.FT / p.TauP) ^ p.o) 0 ^ p.q) :=
    Real.exp_le_exp.2 (by nlinarith)
  have hb0 : (0 : ℝ) < b := ha0.trans_lt hab
  have : 0 < (b * p.FT) ^ p.n := by positivity
  calc p.A * (a * p.FT) ^ p.n * Real.exp _ / p.FE
      < p.A * (b * p.FT) ^ p.n * Real.exp
          (-(p.E / (p.R * T)) * max (1 - (a * p.FT / p.TauP) ^ p.o) 0 ^ p.q) / p.FE := by
        gcongr
    _ ≤ _ := by gcongr

/-- No barrier at and above the Peierls stress, from the docstring of `NonLinearPeierlsCreep`:
"Above the Peierls stress [...] the strain rate is ``A σ_d^n``". The laboratory strain rate of the
docstring is `F_E` times the invariant, and `σ_d = F_T τ`. -/
theorem nonlinearεII_above (hp : p.ValidNonlinear) (_hT : 0 < T) {τ : ℝ} (hτ : p.TauP / p.FT ≤ τ) :
    p.FE * nonlinearεII p τ T = p.A * (p.FT * τ) ^ p.n := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.FE_pos
  have h1 : 1 ≤ τ * p.FT / p.TauP := by
    rw [le_div_iff₀ hp.TauP_pos, one_mul]; exact (div_le_iff₀ hp.FT_pos).1 hτ
  have := Real.one_le_rpow h1 hp.o_pos.le
  rw [nonlinearεII_def hp.o_pos, max_eq_right (by linarith), Real.zero_rpow hp.q_pos.ne', mul_zero,
    Real.exp_zero, mul_one, mul_comm τ]
  field_simp

/-! ## Registered properties -/

/-- The defaults of `PeierlsCreep` with `Apparatus = Invariant`. -/
private noncomputable def sample : Params ℝ := ⟨1, 2, 1, 8.5e9, 5.7e11, 476e3, 8.3145, 1, 1⟩

private theorem sample_valid : sample.Valid := by constructor <;> norm_num [sample]

private theorem sample_nonlinear : sample.ValidNonlinear := by constructor <;> norm_num [sample]

private theorem sample_domain : (1 : ℝ) ∈ domain sample := by
  constructor <;> norm_num [sample]

theorem τII_εII_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.Valid ∧ 0 < T ∧ ∃ τ : ℝ, τ ∈ domain p :=
  ⟨sample, 1000, sample_valid, by norm_num, 1, sample_domain⟩

theorem εII_τII_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.Valid ∧ 0 < T ∧ ∃ ε : ℝ, εII p 0 T ≤ ε ∧ ε ≤ p.A / p.FE := by
  refine ⟨sample, 1000, sample_valid, by norm_num, sample.A / sample.FE, ?_, le_rfl⟩
  have := sample_valid.A_pos; have := sample_valid.FE_pos
  have := sample_valid.E_pos; have := sample_valid.R_pos
  rw [εII_zero sample_valid]
  gcongr
  refine mul_le_of_le_one_right sample_valid.A_pos.le (Real.exp_le_one_iff.2 ?_)
  have : 0 < sample.E / (sample.R * 1000) := by positivity
  linarith

theorem εII_strictMonoOn_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T :=
  ⟨sample, 1000, sample_valid, by norm_num⟩

theorem εII_range_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T := εII_strictMonoOn_witness

theorem εII_monotoneOn_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T :=
  εII_strictMonoOn_witness

theorem εII_above_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.Valid ∧ 0 < T ∧ ∃ τ : ℝ, p.TauP / p.FT ≤ τ :=
  ⟨sample, 1000, sample_valid, by norm_num, sample.TauP / sample.FT, le_rfl⟩

theorem τII_low_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ ∃ ε : ℝ, ε ≤ εII p 0 T :=
  ⟨sample, 1000, sample_valid, by norm_num, εII sample 0 1000, le_rfl⟩

theorem τII_high_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ ∃ ε : ℝ, p.A / p.FE ≤ ε :=
  ⟨sample, 1000, sample_valid, by norm_num, sample.A / sample.FE, le_rfl⟩

theorem nonlinearεII_strictMonoOn_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.ValidNonlinear ∧ 0 < p.A ∧ 0 < p.n ∧ 0 < T :=
  ⟨sample, 1000, sample_nonlinear, by norm_num [sample], by norm_num [sample], by norm_num⟩

theorem nonlinearεII_formula_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.ValidNonlinear ∧ 0 < T ∧ ∃ τ : ℝ, 0 ≤ τ :=
  ⟨sample, 1000, sample_nonlinear, by norm_num, 0, le_rfl⟩

theorem nonlinearεII_above_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.ValidNonlinear ∧ 0 < T ∧ ∃ τ : ℝ, p.TauP / p.FT ≤ τ :=
  ⟨sample, 1000, sample_nonlinear, by norm_num, sample.TauP / sample.FT, le_rfl⟩

def entries : List Registry.Entry := [
  { thm := ``τII_εII, id := "peierls-inverse-stress" },
  { thm := ``εII_τII, id := "peierls-inverse-strain-rate" },
  { thm := ``εII_strictMonoOn, id := "peierls-increasing" },
  { thm := ``εII_range, id := "peierls-strain-rate-range" },
  { thm := ``εII_monotoneOn, id := "peierls-nondecreasing" },
  { thm := ``εII_above, id := "peierls-no-barrier-above" },
  { thm := ``τII_low, id := "peierls-zero-stress-at-low-rate" },
  { thm := ``τII_high, id := "peierls-peierls-stress-at-high-rate" },
  { thm := ``nonlinearεII_formula, id := "peierls-nonlinear-formula" },
  { thm := ``nonlinearεII_strictMonoOn, id := "peierls-nonlinear-increasing" },
  { thm := ``nonlinearεII_above, id := "peierls-nonlinear-no-barrier-above" }]

end GeoParamsSpec.Peierls
