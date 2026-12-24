module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Analysis.Calculus.Deriv.Slope
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Topology.Order.IntermediateValue

/-! # Herschel–Bulkley creep

Specification of `HerschelBulkley` in `src/CreepLaw/HerschelBulkley.jl`:

  τ = τ₀ (1 - e⁻ˣ) (1 + (η_T / η₀) x^(1/n)),  x = ε̇ / ε̇ᵣ,  ε̇ᵣ = τ₀ / (2 η₀),   η_T = ηᵣ exp(Q (1
/ T - 1 / Tᵣ)).

The theorems assume the parameters that the constructor accepts (`Params.Valid`) and a temperature
`T > 0` in Kelvin. The invariants `τ` and `ε̇` are not negative, as the docstring requires.

`compute_εII` finds `x` by Newton iteration on `residual`. The iteration and its initial guess,
which it returns if `x` is below the normal range of the floating-point type, are not modeled: the
theorems show that its equation has exactly one root and that the root is the strain rate at which
`compute_τII` returns the given stress. `dεII_dτII` and `dτII_dεII` differentiate `compute_εII` and
`compute_τII` with dual numbers, so they have no formula of their own and are not modeled. -/

@[expose] public section

namespace GeoParamsSpec.HerschelBulkley

open Scalar Filter Topology Set

structure Params (α : Type) where
  n : α
  η0 : α
  τ0 : α
  ηr : α
  Q : α
  Tr : α

section Generic

variable {α : Type} [Scalar α]

/-- `εr` of `hb_parameters`: the strain rate at which the Bingham yield stress is reached. -/
def εr (p : Params α) : α := p.τ0 / (2 * p.η0)

/-- `lnη` of `hb_parameters`: the logarithm of `ηT / η0`. -/
def lnη (p : Params α) (T : α) : α := log (p.ηr / p.η0) + p.Q * (1 / T - 1 / p.Tr)

/-- `hb_stress_ratio(x, lnη, n)`: `τII / τ0` at `x = εII / εr`. -/
def stressRatio (x l n : α) : α := -expm1 (-x) * (1 + exp (l + log x / n))

/-- `compute_τII(::HerschelBulkley, ε; T)` -/
def τII (p : Params α) (ε T : α) : α :=
  let x := ε / εr p
  if isZero x then p.τ0 * x else p.τ0 * stressRatio x (lnη p T) p.n

/-- `compute_hb_viscosity_εII(::HerschelBulkley, ε; T)`, which is also `compute_viscosity_εII`. -/
def viscosity (p : Params α) (ε T : α) : α :=
  let x := ε / εr p
  if isZero x then p.η0 * 1 else p.η0 * (stressRatio x (lnη p T) p.n / x)

/-- The function whose value and derivative `residual(x)` of `compute_hb_εII(::HerschelBulkley, τ;
T)` returns. Its root `x` gives the strain rate `x * εr`. -/
def residual (p : Params α) (x τ T : α) : α := stressRatio x (lnη p T) p.n - τ / p.τ0

end Generic

/-- Parameters of a `HerschelBulkley`. The constructor throws an `ArgumentError` unless `n`, `η0`,
`τ0`, `ηr` and `Tr` are positive. -/
structure Params.Valid (p : Params ℝ) : Prop where
  n_pos : 0 < p.n
  η0_pos : 0 < p.η0
  τ0_pos : 0 < p.τ0
  ηr_pos : 0 < p.ηr
  Tr_pos : 0 < p.Tr

variable {p : Params ℝ} {T : ℝ}

/-- Olivine-like parameters used by the witnesses. -/
def example₁ : Params ℝ := ⟨3, 1e24, 1e8, 1e20, 63772, 1273⟩

theorem example₁_valid : example₁.Valid := by constructor <;> norm_num [example₁]

theorem εr_pos (hp : p.Valid) : 0 < εr p := by
  have := hp.η0_pos; have := hp.τ0_pos
  unfold εr; positivity

/-- The ratio `ηT / η0`. -/
noncomputable def ratio (p : Params ℝ) (T : ℝ) : ℝ :=
  p.ηr * Real.exp (p.Q * (1 / T - 1 / p.Tr)) / p.η0

theorem ratio_pos (hp : p.Valid) : 0 < ratio p T := by
  have := hp.η0_pos; have := hp.ηr_pos
  unfold ratio; positivity

theorem exp_lnη (hp : p.Valid) : Real.exp (lnη p T) = ratio p T := by
  have h := div_pos hp.ηr_pos hp.η0_pos
  simp only [lnη, log_real, ratio]
  rw [Real.exp_add, Real.exp_log h]; ring

/-- The documented stress ratio, which `hb_stress_ratio` equals for `x > 0`. -/
noncomputable def closed (r n x : ℝ) : ℝ := (1 - Real.exp (-x)) * (1 + r * x ^ n⁻¹)

theorem stressRatio_eq (hp : p.Valid) {x : ℝ} (hx : 0 < x) :
    stressRatio x (lnη p T) p.n = closed (ratio p T) p.n x := by
  simp only [stressRatio, expm1_real, exp_real, log_real, closed]
  rw [Real.exp_add, exp_lnη hp, Real.rpow_def_of_pos hx, div_eq_mul_inv]; ring

theorem closed_zero (r n : ℝ) : closed r n 0 = 0 := by simp [closed]

theorem τII_eq (hp : p.Valid) (ε : ℝ) (hε : 0 ≤ ε) :
    τII p ε T = p.τ0 * closed (ratio p T) p.n (ε / εr p) := by
  have hr := εr_pos hp
  simp only [τII, isZero_real, decide_eq_true_eq]
  split_ifs with h
  · rw [h, closed_zero]
  · rw [stressRatio_eq hp (lt_of_le_of_ne (div_nonneg hε hr.le) (Ne.symm h))]

theorem closed_strictMonoOn {r n : ℝ} (hr : 0 < r) (hn : 0 < n) :
    StrictMonoOn (closed r n) (Ici 0) := by
  intro a ha b _ hab
  have ha' : (0 : ℝ) ≤ a := ha
  have h1 : Real.exp (-b) < Real.exp (-a) := Real.exp_lt_exp.2 (by linarith)
  have h2 : a ^ n⁻¹ ≤ b ^ n⁻¹ := Real.rpow_le_rpow ha' hab.le (inv_pos.2 hn).le
  have h3 : 0 ≤ a ^ n⁻¹ := Real.rpow_nonneg ha' _
  have h4 : Real.exp (-a) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h5 : r * a ^ n⁻¹ ≤ r * b ^ n⁻¹ := mul_le_mul_of_nonneg_left h2 hr.le
  have h6 : 0 ≤ r * a ^ n⁻¹ := mul_nonneg hr.le h3
  simp only [closed]
  exact mul_lt_mul (by linarith) (by linarith) (by linarith) (by linarith)

theorem closed_continuous {r n : ℝ} (hn : 0 < n) : Continuous (closed r n) := by
  have := Real.continuous_rpow_const (inv_pos.2 hn).le
  unfold closed; fun_prop

theorem closed_tendsto {r n : ℝ} (hr : 0 < r) (hn : 0 < n) :
    Tendsto (closed r n) atTop atTop := by
  have h1 : Tendsto (fun x : ℝ => 1 - Real.exp (-x)) atTop (𝓝 1) := by
    simpa using (Real.tendsto_exp_neg_atTop_nhds_zero.const_sub 1)
  exact h1.pos_mul_atTop one_pos (tendsto_atTop_add_const_left _ _
    ((tendsto_rpow_atTop (inv_pos.2 hn)).const_mul_atTop hr))

/-- The law of the docstring, `τ = τ₀ (1 - e⁻ˣ) (1 + (η_T / η₀) x^(1/n))` with `x = ε̇ / ε̇ᵣ`,
`ε̇ᵣ = τ₀ / (2 η₀)` and `η_T = ηᵣ exp(Q (1 / T - 1 / Tᵣ))`. The code evaluates it through
`log(η_T / η₀)` and has a separate branch at `ε̇ = 0`. -/
theorem τII_documented (hp : p.Valid) (_hT : 0 < T) {ε : ℝ} (hε : 0 ≤ ε) :
    τII p ε T = p.τ0 * (1 - Real.exp (-(ε / (p.τ0 / (2 * p.η0))))) *
      (1 + p.ηr * Real.exp (p.Q * (1 / T - 1 / p.Tr)) / p.η0 *
        (ε / (p.τ0 / (2 * p.η0))) ^ (1 / p.n)) := by
  rw [τII_eq hp ε hε, closed, ratio, εr, one_div p.n]; ring

theorem τII_documented_witness :
    ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ ∃ ε : ℝ, 0 ≤ ε :=
  ⟨example₁, 1273, example₁_valid, by norm_num, 1, zero_le_one⟩

/-- "The stress increases strictly with strain rate", from zero strain rate on. -/
theorem τII_strictMonoOn (hp : p.Valid) (_hT : 0 < T) :
    StrictMonoOn (fun ε => τII p ε T) (Ici 0) := by
  intro a ha b hb hab
  have hr := εr_pos hp
  simp only [τII_eq hp a ha, τII_eq hp b hb]
  exact mul_lt_mul_of_pos_left (closed_strictMonoOn (ratio_pos hp) hp.n_pos
    (div_nonneg ha hr.le) (div_nonneg hb hr.le) (div_lt_div_of_pos_right hab hr)) hp.τ0_pos

theorem τII_strictMonoOn_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T :=
  ⟨example₁, 1273, example₁_valid, by norm_num⟩

/-- Invariant behind "`compute_εII` inverts it by Newton iteration": every stress `τ ≥ 0` is reached
at exactly one strain rate, also below and at the yield stress. -/
theorem εII_unique (hp : p.Valid) (_hT : 0 < T) {τ : ℝ} (hτ : 0 ≤ τ) :
    ∃! ε, 0 ≤ ε ∧ τII p ε T = τ := by
  have hr := εr_pos hp; have h0 := hp.τ0_pos
  have hc := closed_continuous (r := ratio p T) hp.n_pos
  obtain ⟨b, hb, hb0⟩ := ((closed_tendsto (ratio_pos (T := T) hp) hp.n_pos).eventually
    (eventually_ge_atTop (τ / p.τ0))).and (eventually_ge_atTop 0) |>.exists
  obtain ⟨x, hx, hxτ⟩ := intermediate_value_Icc hb0 hc.continuousOn
    ⟨(closed_zero (ratio p T) p.n).symm ▸ div_nonneg hτ h0.le, hb⟩
  have hε : 0 ≤ x * εr p := mul_nonneg hx.1 hr.le
  have hval : τII p (x * εr p) T = τ := by
    rw [τII_eq hp _ hε, mul_div_cancel_right₀ _ hr.ne', hxτ, mul_div_cancel₀ _ h0.ne']
  exact ⟨x * εr p, ⟨hε, hval⟩, fun e he =>
    (τII_strictMonoOn hp _hT).injOn he.1 hε (he.2.trans hval.symm)⟩

theorem εII_unique_witness :
    ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ ∃ τ : ℝ, 0 ≤ τ :=
  ⟨example₁, 1273, example₁_valid, by norm_num, 1, zero_le_one⟩

theorem residual_eq_zero_iff (hp : p.Valid) {x τ : ℝ} (hx : 0 < x) :
    residual p x τ T = 0 ↔ τII p (x * εr p) T = τ := by
  have hr := εr_pos hp; have h0 := hp.τ0_pos
  rw [residual, stressRatio_eq hp hx, τII_eq hp _ (mul_pos hx hr).le,
    mul_div_cancel_right₀ _ hr.ne', sub_eq_zero, eq_div_iff h0.ne', mul_comm]

/-- "`compute_εII` inverts it by Newton iteration": for a stress `τ > 0` the residual has exactly
one root `x > 0`, and `compute_τII` returns `τ` at the strain rate `x ε̇ᵣ` of that root. -/
theorem residual_root (hp : p.Valid) (hT : 0 < T) {τ : ℝ} (hτ : 0 < τ) :
    (∃! x, 0 < x ∧ residual p x τ T = 0) ∧
      ∀ x, 0 < x → residual p x τ T = 0 → τII p (x * εr p) T = τ := by
  have hr := εr_pos hp
  refine ⟨?_, fun x hx => (residual_eq_zero_iff hp hx).1⟩
  obtain ⟨ε, ⟨hε, hεt⟩, huniq⟩ := εII_unique hp hT hτ.le
  have hε0 : 0 < ε := lt_of_le_of_ne hε fun h => by
    rw [← h, τII_eq hp 0 le_rfl, zero_div, closed_zero, mul_zero] at hεt
    exact hτ.ne hεt
  have hx : 0 < ε / εr p := div_pos hε0 hr
  refine ⟨ε / εr p, ⟨hx, (residual_eq_zero_iff hp hx).2 ?_⟩, fun y hy => ?_⟩
  · rw [div_mul_cancel₀ _ hr.ne', hεt]
  · rw [eq_div_iff hr.ne']
    exact huniq _ ⟨(mul_pos hy.1 hr).le, (residual_eq_zero_iff hp hy.1).1 hy.2⟩

theorem residual_root_witness :
    ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨example₁, 1273, example₁_valid, by norm_num, 1e8, by norm_num⟩

/-- Invariant: `compute_viscosity_εII` and `compute_τII` agree, `τ = 2 η ε̇`, on both branches. -/
theorem τII_viscosity (hp : p.Valid) (_hT : 0 < T) {ε : ℝ} (_hε : 0 ≤ ε) :
    τII p ε T = 2 * viscosity p ε T * ε := by
  have h0 := hp.η0_pos.ne'; have h1 := hp.τ0_pos.ne'
  simp only [τII, viscosity, isZero_real, decide_eq_true_eq]
  split_ifs with h
  · simp only [εr]; field_simp
  · have hε : ε ≠ 0 := fun h' => h (by simp [h'])
    simp only [εr]; field_simp

theorem τII_viscosity_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T ∧ ∃ ε : ℝ, 0 ≤ ε :=
  ⟨example₁, 1273, example₁_valid, by norm_num, 1, zero_le_one⟩

theorem hasDerivAt_one_sub_exp : HasDerivAt (fun x : ℝ => 1 - Real.exp (-x)) 1 0 := by
  have := ((hasDerivAt_id' (0 : ℝ)).neg.exp).const_sub 1
  simpa using this

theorem closed_hasDerivWithinAt {r n : ℝ} (hn : 0 < n) :
    HasDerivWithinAt (closed r n) 1 (Ici 0) 0 := by
  rw [hasDerivWithinAt_iff_tendsto_slope]
  have h1 := (hasDerivWithinAt_iff_tendsto_slope.1
    (hasDerivAt_one_sub_exp.hasDerivWithinAt (s := Ici 0)))
  have h2 : Tendsto (fun x : ℝ => 1 + r * x ^ n⁻¹) (𝓝[Ici 0 \ {0}] 0) (𝓝 1) := by
    have hc : Continuous fun x : ℝ => 1 + r * x ^ n⁻¹ := by
      have := Real.continuous_rpow_const (inv_pos.2 hn).le
      fun_prop
    have := hc.tendsto 0
    rw [Real.zero_rpow (inv_pos.2 hn).ne', mul_zero, add_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  have h := h1.mul h2
  rw [mul_one] at h
  refine h.congr fun x => ?_
  simp only [slope_def_field, closed]
  simp; ring

/-- Invariant: the one-sided derivative of the stress at zero strain rate is `2 η₀`, the slope of
the branch `τ₀ x` that `compute_τII` takes there, for every `n > 0`. -/
theorem hasDerivWithinAt_τII_zero (hp : p.Valid) (_hT : 0 < T) :
    HasDerivWithinAt (fun ε => τII p ε T) (2 * p.η0) (Ici 0) 0 := by
  have hr := εr_pos hp
  have hin : HasDerivWithinAt (fun ε : ℝ => ε / εr p) (1 / εr p) (Ici 0) 0 :=
    ((hasDerivAt_id' (0 : ℝ)).div_const (εr p)).hasDerivWithinAt
  have hmaps : MapsTo (fun ε : ℝ => ε / εr p) (Ici 0) (Ici 0) := fun ε hε => div_nonneg hε hr.le
  have hcl : HasDerivWithinAt (closed (ratio p T) p.n) 1 (Ici 0) ((0 : ℝ) / εr p) := by
    rw [zero_div]; exact closed_hasDerivWithinAt hp.n_pos
  have h := (hcl.comp (0 : ℝ) hin hmaps).const_mul p.τ0
  have hval : p.τ0 * (1 * (1 / εr p)) = 2 * p.η0 := by
    have := hp.τ0_pos.ne'; have := hp.η0_pos.ne'
    rw [εr]; field_simp
  rw [hval] at h
  exact h.congr (fun ε hε => τII_eq hp ε hε) (τII_eq hp 0 le_rfl)

theorem hasDerivWithinAt_τII_zero_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T :=
  ⟨example₁, 1273, example₁_valid, by norm_num⟩

/-- "The viscosity `τ / (2 ε̇)` tends to `η0` as `ε̇ → 0`", the value `compute_hb_viscosity_εII`
returns at zero strain rate. -/
theorem viscosity_tendsto (hp : p.Valid) (hT : 0 < T) :
    Tendsto (fun ε => viscosity p ε T) (𝓝[>] 0) (𝓝 p.η0) ∧ viscosity p 0 T = p.η0 := by
  refine ⟨?_, by simp [viscosity]⟩
  have h := hasDerivWithinAt_iff_tendsto_slope.1 (hasDerivWithinAt_τII_zero hp hT)
  rw [Ici_sdiff_left] at h
  have h' := h.div_const 2
  rw [mul_div_cancel_left₀ _ (two_ne_zero' ℝ)] at h'
  refine h'.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with ε hε
  have hε' : ε ≠ 0 := ne_of_gt hε
  rw [slope_def_field, τII_viscosity hp hT (le_of_lt hε), τII_viscosity hp hT le_rfl]
  field_simp; ring

theorem viscosity_tendsto_witness : ∃ (p : Params ℝ) (T : ℝ), p.Valid ∧ 0 < T :=
  ⟨example₁, 1273, example₁_valid, by norm_num⟩

/-- "A temperature-dependent viscoplastic fluid [...] with `Q` the activation energy divided by the
gas constant": for `Q > 0` the stress at a given strain rate decreases strictly with temperature. -/
theorem τII_strictAntiOn_T (hp : p.Valid) (hQ : 0 < p.Q) {ε : ℝ} (hε : 0 < ε) :
    StrictAntiOn (fun T => τII p ε T) (Ioi 0) := by
  intro a ha b _ hab
  have ha' : (0 : ℝ) < a := ha
  have hr := εr_pos hp; have := hp.η0_pos; have := hp.ηr_pos
  have hx := div_pos hε hr
  simp only [τII_eq hp ε hε.le, closed]
  have h1 : 0 < 1 - Real.exp (-(ε / εr p)) := by
    have := Real.exp_lt_one_iff.2 (neg_lt_zero.2 hx); linarith
  have h2 : 0 < (ε / εr p) ^ p.n⁻¹ := Real.rpow_pos_of_pos hx _
  have h3 : ratio p b < ratio p a := by
    have := one_div_lt_one_div_of_lt ha' hab
    unfold ratio; gcongr
  have := hp.τ0_pos
  gcongr

theorem τII_strictAntiOn_T_witness :
    ∃ p : Params ℝ, p.Valid ∧ 0 < p.Q ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨example₁, example₁_valid, by norm_num [example₁], 1, one_pos⟩

def entries : List Registry.Entry := [
  { thm := ``τII_documented, id := "herschelbulkley-stress-documented-law" },
  { thm := ``τII_strictMonoOn, id := "herschelbulkley-stress-increases-with-rate" },
  { thm := ``εII_unique, id := "herschelbulkley-rate-unique" },
  { thm := ``residual_root, id := "herschelbulkley-residual-root-inverts-stress" },
  { thm := ``τII_viscosity, id := "herschelbulkley-viscosity-consistent" },
  { thm := ``hasDerivWithinAt_τII_zero, id := "herschelbulkley-stress-derivative-at-zero" },
  { thm := ``viscosity_tendsto, id := "herschelbulkley-viscosity-limit" },
  { thm := ``τII_strictAntiOn_T, id := "herschelbulkley-stress-decreases-with-temperature" }]

end GeoParamsSpec.HerschelBulkley

end
