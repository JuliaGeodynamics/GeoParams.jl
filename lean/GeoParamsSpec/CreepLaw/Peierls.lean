module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Peierls creep

Specification of `PeierlsCreep` in `src/CreepLaw/PeierlsCreep.jl`:

  ε̇ = A exp(-(E / (R T)) (1 - (F_T τ / τ_P)^o)^q) / F_E,

which describes `0 ≤ F_T τ ≤ τ_P`, and of `NonLinearPeierlsCreep` in
`src/CreepLaw/NonLinearPeierlsCreep.jl`:

  ε̇ = A (τ F_T)ⁿ exp(-(E / (R T)) max(1 - (τ F_T / τ_P)^o, 0)^q) / F_E.

The constructors reject the parameters outside `Params.Valid` and `Params.ValidNonlinear` with an
`ArgumentError`. `PeierlsCreep` stores `n` without using it, so its theorems do not constrain it.
The temperature is a call argument; every theorem takes it positive, as an absolute temperature is.

Both strain rates are computed again in `Float64` when a `Float32` evaluation leaves the normal
range of the type. The derivatives `dεII_dτII` and `dτII_dεII` of `PeierlsCreep` and `dεII_dτII` of
`NonLinearPeierlsCreep` are computed by automatic differentiation and are not modeled.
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
  p.A * exp (-(p.E / (p.R * T)) * rpow (1 - rpow (p.FT * τ / p.TauP) p.o) p.q) / p.FE

/-- `compute_τII(::PeierlsCreep, ε; T)` -/
def τII (p : Params α) (ε T : α) : α :=
  p.TauP * rpow (1 - rpow (-(p.R * T * log (p.FE * ε / p.A)) / p.E) p.q⁻¹) p.o⁻¹ / p.FT

/-- `compute_εII(::NonLinearPeierlsCreep, τ; T)` -/
def nonlinearεII (p : Params α) (τ T : α) : α :=
  let b := 1 - rpow (τ * p.FT / p.TauP) p.o
  let barrier := if isZero τ then 1 else if lt b 0 then 0 else b
  p.A * rpow (τ * p.FT) p.n * exp (-(p.E / (p.R * T)) * rpow barrier p.q) / p.FE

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
  A_pos : 0 < p.A
  E_nonneg : 0 ≤ p.E
  R_pos : 0 < p.R
  FT_pos : 0 < p.FT
  FE_pos : 0 < p.FE

variable {p : Params ℝ} {T : ℝ}

theorem εII_def (τ T : ℝ) : εII p τ T =
    p.A * Real.exp (-(p.E / (p.R * T)) * (1 - (p.FT * τ / p.TauP) ^ p.o) ^ p.q) / p.FE := rfl

theorem τII_def (ε T : ℝ) : τII p ε T =
    p.TauP * (1 - (-(p.R * T * Real.log (p.FE * ε / p.A)) / p.E) ^ p.q⁻¹) ^ p.o⁻¹ / p.FT := rfl

theorem nonlinearεII_def (ho : 0 < p.o) (τ T : ℝ) : nonlinearεII p τ T =
    p.A * (τ * p.FT) ^ p.n *
      Real.exp (-(p.E / (p.R * T)) * max (1 - (τ * p.FT / p.TauP) ^ p.o) 0 ^ p.q) / p.FE := by
  have hb : (if Scalar.isZero τ then (1 : ℝ)
      else if Scalar.lt (1 - (τ * p.FT / p.TauP) ^ p.o) 0 then 0
      else 1 - (τ * p.FT / p.TauP) ^ p.o) = max (1 - (τ * p.FT / p.TauP) ^ p.o) 0 := by
    change (if decide (τ = 0) then (1 : ℝ) else if decide (_ < (0 : ℝ)) then 0 else _) = _
    by_cases h0 : τ = 0
    · simp [h0, Real.zero_rpow ho.ne']
    · simp only [h0, decide_false, Bool.false_eq_true, ite_false, decide_eq_true_eq]
      split_ifs with h
      · rw [max_eq_right h.le]
      · rw [max_eq_left (not_lt.1 h)]
  simp only [nonlinearεII, Scalar.rpow_real, Scalar.exp_real]
  rw [hb]

/-- The stresses `0 ≤ F_T τ ≤ τ_P` that the formula of `PeierlsCreep` describes. -/
noncomputable def domain (p : Params ℝ) : Set ℝ := Set.Icc 0 (p.TauP / p.FT)

private theorem scaled_mem (hp : p.Valid) {τ : ℝ} (hτ : τ ∈ domain p) :
    0 ≤ p.FT * τ / p.TauP ∧ p.FT * τ / p.TauP ≤ 1 := by
  have := hp.FT_pos; have := hp.TauP_pos
  obtain ⟨h0, h1⟩ := hτ
  refine ⟨by positivity, (div_le_one hp.TauP_pos).2 ?_⟩
  rwa [le_div_iff₀ hp.FT_pos, mul_comm] at h1

/-- `compute_τII` inverts `compute_εII`, from the docstring of `PeierlsCreep`: "The formula
describes stresses ``0 ≤ σ_d ≤ σ_p``, where [...] `compute_τII` inverts `compute_εII`". -/
theorem τII_εII (hp : p.Valid) (hT : 0 < T) {τ : ℝ} (hτ : τ ∈ domain p) :
    τII p (εII p τ T) T = τ := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  obtain ⟨hx0, hx1⟩ := scaled_mem hp hτ
  set x := p.FT * τ / p.TauP
  have hy : 0 ≤ 1 - x ^ p.o := sub_nonneg.2 (Real.rpow_le_one hx0 hx1 hp.o_pos.le)
  rw [τII_def, εII_def]
  have hlog : Real.log (p.FE * (p.A * Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) /
      p.FE) / p.A) = -(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q := by
    rw [show p.FE * (p.A * Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) / p.FE) / p.A =
      Real.exp (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q) by field_simp, Real.log_exp]
  rw [hlog, show -(p.R * T * (-(p.E / (p.R * T)) * (1 - x ^ p.o) ^ p.q)) / p.E =
      (1 - x ^ p.o) ^ p.q by field_simp,
    Real.rpow_rpow_inv hy hp.q_pos.ne', sub_sub_cancel, Real.rpow_rpow_inv hx0 hp.o_pos.ne']
  simp only [x]; field_simp

/-- The strain rate increases strictly with stress up to the Peierls stress, from the docstring of
`PeierlsCreep`: "stresses ``0 ≤ σ_d ≤ σ_p``, where the strain rate increases with stress". -/
theorem εII_strictMonoOn (hp : p.Valid) (hT : 0 < T) :
    StrictMonoOn (fun τ => εII p τ T) (domain p) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  obtain ⟨ha0, _⟩ := scaled_mem hp ha
  obtain ⟨_, hb1⟩ := scaled_mem hp hb
  simp only [εII_def]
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
  · rw [εII_def, mul_zero, zero_div, Real.zero_rpow hp.o_pos.ne', sub_zero, Real.one_rpow, mul_one,
      neg_div]
    field_simp
  · rw [εII_def, scaled_peierls hp, Real.one_rpow, sub_self, Real.zero_rpow hp.q_pos.ne', mul_zero,
      Real.exp_zero]
    field_simp

private theorem barrier_nonneg (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (h0 : 0 < ε)
    (h1 : ε ≤ p.A / p.FE) : 0 ≤ -(p.R * T * Real.log (p.FE * ε / p.A)) / p.E := by
  have := hp.A_pos; have := hp.FE_pos; have := hp.E_pos; have := hp.R_pos
  have hl : Real.log (p.FE * ε / p.A) ≤ 0 := by
    apply Real.log_nonpos (by positivity)
    rw [div_le_one hp.A_pos, mul_comm]
    exact (le_div_iff₀ hp.FE_pos).1 h1
  have : 0 < p.R * T := by positivity
  exact div_nonneg (by nlinarith) hp.E_pos.le

private theorem εII_zero (hp : p.Valid) :
    εII p 0 T = p.A * Real.exp (-(p.E / (p.R * T))) / p.FE := by
  rw [εII_def, mul_zero, zero_div, Real.zero_rpow hp.o_pos.ne', sub_zero, Real.one_rpow, mul_one]

/-- The barrier term of `compute_τII` exceeds one exactly below the strain rate at zero stress. -/
private theorem one_lt_barrier (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (h0 : 0 < ε) :
    1 < -(p.R * T * Real.log (p.FE * ε / p.A)) / p.E ↔ ε < εII p 0 T := by
  have := hp.A_pos; have := hp.FE_pos; have := hp.E_pos; have := hp.R_pos
  have hRT : 0 < p.R * T := by positivity
  rw [εII_zero hp, lt_div_iff₀ hp.E_pos, one_mul, lt_div_iff₀ hp.FE_pos,
    show ε * p.FE < p.A * Real.exp (-(p.E / (p.R * T))) ↔
      p.FE * ε / p.A < Real.exp (-(p.E / (p.R * T))) by
        rw [div_lt_iff₀ hp.A_pos, mul_comm ε, mul_comm p.A],
    ← Real.log_lt_iff_lt_exp (by positivity), lt_neg, ← neg_div, lt_div_iff₀ hRT,
    mul_comm (p.R * T)]

/-- `compute_εII` inverts `compute_τII` for the strain rates that the law reaches, from
`A e^{-E/RT} / F_E` to `A / F_E`, and the stress it gives lies in `0 ≤ F_T τ ≤ τ_P`; the converse of
`τII_εII`. -/
theorem εII_τII (hp : p.Valid) (hT : 0 < T) {ε : ℝ} (h0 : εII p 0 T ≤ ε) (h1 : ε ≤ p.A / p.FE) :
    εII p (τII p ε T) T = ε ∧ τII p ε T ∈ domain p := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  have hε : 0 < ε := lt_of_lt_of_le (by rw [εII_zero hp]; positivity) h0
  have hy0 := barrier_nonneg hp hT hε h1
  have hy1 : -(p.R * T * Real.log (p.FE * ε / p.A)) / p.E ≤ 1 :=
    not_lt.1 fun h => absurd ((one_lt_barrier hp hT hε).1 h) (not_lt.2 h0)
  set y := -(p.R * T * Real.log (p.FE * ε / p.A)) / p.E with hy
  have hz0 : 0 ≤ y ^ p.q⁻¹ := Real.rpow_nonneg hy0 _
  have hz1 : y ^ p.q⁻¹ ≤ 1 := Real.rpow_le_one hy0 hy1 (inv_nonneg.2 hp.q_pos.le)
  have hw0 : 0 ≤ 1 - y ^ p.q⁻¹ := by linarith
  have hx0 : 0 ≤ (1 - y ^ p.q⁻¹) ^ p.o⁻¹ := Real.rpow_nonneg hw0 _
  have hx1 : (1 - y ^ p.q⁻¹) ^ p.o⁻¹ ≤ 1 :=
    Real.rpow_le_one hw0 (by linarith) (inv_nonneg.2 hp.o_pos.le)
  have hτ : τII p ε T = p.TauP * (1 - y ^ p.q⁻¹) ^ p.o⁻¹ / p.FT := by rw [τII_def, hy]
  constructor
  · rw [hτ, εII_def, show p.FT * (p.TauP * (1 - y ^ p.q⁻¹) ^ p.o⁻¹ / p.FT) / p.TauP =
      (1 - y ^ p.q⁻¹) ^ p.o⁻¹ by field_simp, Real.rpow_inv_rpow hw0 hp.o_pos.ne', sub_sub_cancel,
      Real.rpow_inv_rpow hy0 hp.q_pos.ne',
      show -(p.E / (p.R * T)) * y = Real.log (p.FE * ε / p.A) by rw [hy]; field_simp,
      Real.exp_log (by positivity)]
    field_simp
  · rw [hτ]
    refine ⟨by positivity, ?_⟩
    gcongr
    nlinarith

/-- With `q = 2`, the default and the value of every law in the database, the strain rate decreases
strictly with stress above the Peierls stress, from the docstring of `PeierlsCreep`: "above ``σ_p``
the strain rate decreases with stress for ``q = 2``". -/
theorem εII_strictAntiOn (hp : p.Valid) (hT : 0 < T) (hq : p.q = 2) :
    StrictAntiOn (fun τ => εII p τ T) (Set.Ici (p.TauP / p.FT)) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  have ha1 : 1 ≤ p.FT * a / p.TauP := by
    rw [← scaled_peierls hp]; have : p.TauP / p.FT ≤ a := ha; gcongr
  have hx : p.FT * a / p.TauP < p.FT * b / p.TauP := by gcongr
  have ho : (p.FT * a / p.TauP) ^ p.o < (p.FT * b / p.TauP) ^ p.o :=
    Real.rpow_lt_rpow (by linarith) hx hp.o_pos
  have h1 : 1 ≤ (p.FT * a / p.TauP) ^ p.o := Real.one_le_rpow ha1 hp.o_pos.le
  have hc : 0 < p.E / (p.R * T) := by positivity
  simp only [εII_def, hq, Real.rpow_two]
  have hs : (1 - (p.FT * a / p.TauP) ^ p.o) ^ 2 < (1 - (p.FT * b / p.TauP) ^ p.o) ^ 2 := by
    nlinarith
  gcongr p.A * Real.exp ?_ / p.FE
  nlinarith

/-- With `o = 1`, the default, `compute_τII` returns a negative stress for a strain rate below the
one at zero stress, from the docstring of `PeierlsCreep`: "for strain rates below ``A e^{-E/RT}`` no
stress gives that rate, and `compute_τII` returns a negative stress for ``o = 1``". -/
theorem τII_neg (hp : p.Valid) (hT : 0 < T) (ho : p.o = 1) {ε : ℝ} (h0 : 0 < ε)
    (h1 : ε < εII p 0 T) : τII p ε T < 0 := by
  have := hp.FT_pos; have := hp.TauP_pos
  have hy := Real.one_lt_rpow ((one_lt_barrier hp hT h0).2 h1) (inv_pos.2 hp.q_pos)
  rw [τII_def, ho, inv_one, Real.rpow_one]
  exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hp.TauP_pos (by linarith)) hp.FT_pos

/-- With `o = 1/2` and `q = 2`, as in two laws of the database, `compute_τII` returns a positive
stress for a strain rate below the one at zero stress, but the strain rate at that stress is higher,
from the docstring of `PeierlsCreep`: "a positive stress of a higher strain rate for ``o = 1/2``,
``q = 2``". -/
theorem τII_not_inverse (hp : p.Valid) (hT : 0 < T) (ho : p.o = 1 / 2) (hq : p.q = 2) {ε : ℝ}
    (h0 : 0 < ε) (h1 : ε < εII p 0 T) : 0 < τII p ε T ∧ ε < εII p (τII p ε T) T := by
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
  have := hp.E_pos; have := hp.R_pos
  have hy1 := (one_lt_barrier hp hT h0).2 h1
  set y := -(p.R * T * Real.log (p.FE * ε / p.A)) / p.E with hy
  have hz := Real.one_lt_rpow hy1 (inv_pos.2 hp.q_pos)
  have hzq : (y ^ p.q⁻¹) ^ 2 = y := by
    rw [← Real.rpow_two, ← hq]; exact Real.rpow_inv_rpow (by linarith) hp.q_pos.ne'
  set z := y ^ p.q⁻¹
  have hτ : τII p ε T = p.TauP * (z - 1) ^ 2 / p.FT := by
    rw [τII_def, ← hy, ho, show ((1 : ℝ) / 2)⁻¹ = 2 by norm_num, Real.rpow_two]
    change p.TauP * (1 - z) ^ 2 / p.FT = _
    ring
  have hz1 : 0 < z - 1 := by linarith
  refine ⟨by rw [hτ]; positivity, ?_⟩
  have hx : p.FT * (p.TauP * (z - 1) ^ 2 / p.FT) / p.TauP = (z - 1) ^ 2 := by field_simp
  have hs : ((z - 1) ^ 2) ^ ((1 : ℝ) / 2) = z - 1 := by
    rw [← Real.sqrt_eq_rpow, Real.sqrt_sq hz1.le]
  have hε : ε = p.A * Real.exp (-(p.E / (p.R * T)) * y) / p.FE := by
    rw [show -(p.E / (p.R * T)) * y = Real.log (p.FE * ε / p.A) by rw [hy]; field_simp,
      Real.exp_log (by positivity)]
    field_simp
  rw [hτ, εII_def, hx, ho, hs, hq, Real.rpow_two]
  nth_rewrite 1 [hε]
  have hc : 0 < p.E / (p.R * T) := by positivity
  gcongr p.A * Real.exp ?_ / p.FE
  nlinarith

/-- The strain rate of `NonLinearPeierlsCreep` increases strictly with stress for all `τ ≥ 0`, below
and above the Peierls stress; an invariant of the law. The constructor also accepts `n = 0`, for
which the strain rate is constant above the Peierls stress. -/
theorem nonlinearεII_strictMonoOn (hp : p.ValidNonlinear) (hn : 0 < p.n) (hT : 0 < T) :
    StrictMonoOn (fun τ => nonlinearεII p τ T) (Set.Ici 0) := by
  intro a ha b hb hab
  have := hp.FT_pos; have := hp.TauP_pos; have := hp.A_pos; have := hp.FE_pos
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

private theorem εII_zero_pos (hp : p.Valid) : 0 < εII p 0 T := by
  have := hp.A_pos; have := hp.FE_pos
  rw [εII_zero hp]; positivity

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

theorem εII_strictAntiOn_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ p.q = 2 :=
  ⟨sample, 1000, sample_valid, by norm_num, rfl⟩

theorem τII_neg_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.Valid ∧ 0 < T ∧ p.o = 1 ∧ ∃ ε : ℝ, 0 < ε ∧ ε < εII p 0 T :=
  ⟨sample, 1000, sample_valid, by norm_num, rfl, εII sample 0 1000 / 2,
    half_pos (εII_zero_pos sample_valid), half_lt_self (εII_zero_pos sample_valid)⟩

theorem τII_not_inverse_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.Valid ∧ 0 < T ∧ p.o = 1 / 2 ∧ p.q = 2 ∧ ∃ ε : ℝ, 0 < ε ∧ ε < εII p 0 T := by
  have h : ({ sample with o := 1 / 2 } : Params ℝ).Valid := by constructor <;> norm_num [sample]
  exact ⟨{ sample with o := 1 / 2 }, 1000, h, by norm_num, rfl, rfl,
    εII { sample with o := 1 / 2 } 0 1000 / 2, half_pos (εII_zero_pos h),
    half_lt_self (εII_zero_pos h)⟩

theorem nonlinearεII_strictMonoOn_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.ValidNonlinear ∧ 0 < p.n ∧ 0 < T :=
  ⟨sample, 1000, sample_nonlinear, by norm_num [sample], by norm_num⟩

theorem nonlinearεII_above_witness : ∃ (p : Params ℝ) (T : ℝ),
    p.ValidNonlinear ∧ 0 < T ∧ ∃ τ : ℝ, p.TauP / p.FT ≤ τ :=
  ⟨sample, 1000, sample_nonlinear, by norm_num, sample.TauP / sample.FT, le_rfl⟩

def entries : List Registry.Entry := [
  { thm := ``τII_εII, id := "peierls-inverse-stress" },
  { thm := ``εII_τII, id := "peierls-inverse-strain-rate" },
  { thm := ``εII_strictMonoOn, id := "peierls-increasing" },
  { thm := ``εII_range, id := "peierls-strain-rate-range" },
  { thm := ``εII_strictAntiOn, id := "peierls-decreasing-above-peierls-stress" },
  { thm := ``τII_neg, id := "peierls-negative-stress-at-low-rate" },
  { thm := ``τII_not_inverse, id := "peierls-wrong-stress-at-low-rate" },
  { thm := ``nonlinearεII_strictMonoOn, id := "peierls-nonlinear-increasing" },
  { thm := ``nonlinearεII_above, id := "peierls-nonlinear-no-barrier-above" }]

end GeoParamsSpec.Peierls
