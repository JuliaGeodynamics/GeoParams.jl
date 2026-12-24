module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import GeoParamsSpec.CreepLaw.SimpleViscous

/-!
# Melt weakening

Specification of `MeltWeakening` in `src/CreepLaw/MeltWeakening.jl`, which weakens a creep law by a
melt fraction `ϕ`:

  ε̇(τ, ϕ) = exp(α ϕ) ε̇_law(τ)

The wrapped law is arbitrary: `Law` holds its four functions. They take the melt fraction, because
Julia passes `ϕ` on to the wrapped law, and all other arguments (`T`, `P`, ...) are fixed. What a
theorem needs from the wrapped law, that its two functions are inverses or that its derivative is
one, is a hypothesis; `SimpleViscous` and `Dislocation` prove it for laws of GeoParams. The theorems
hold for any real `ϕ`; the constructor accepts `α ≥ 0`.
-/

@[expose] public section

namespace GeoParamsSpec.MeltWeakening

open Scalar

/-- A creep law: `compute_εII(law, τ; ϕ)`, `compute_τII(law, ε; ϕ)`, `dεII_dτII(law, τ; ϕ)` and
`dτII_dεII(law, ε; ϕ)`. -/
structure Law (α : Type) where
  εII : α → α → α
  τII : α → α → α
  dεII_dτII : α → α → α
  dτII_dεII : α → α → α

section Generic

variable {α : Type} [Scalar α]

/-- `_melt_weakening(a, Tc, ϕ)` -/
def factor (a ϕ : α) : α := exp (a * ϕ)

/-- `compute_εII(::MeltWeakening, τ; ϕ)` for `MeltWeakening(law; α = a)` -/
def εII (law : Law α) (a τ ϕ : α) : α := factor a ϕ * law.εII τ ϕ

/-- `compute_τII(::MeltWeakening, ε; ϕ)` -/
def τII (law : Law α) (a ε ϕ : α) : α := law.τII (ε / factor a ϕ) ϕ

/-- `dεII_dτII(::MeltWeakening, τ; ϕ)` -/
def dεII_dτII (law : Law α) (a τ ϕ : α) : α := factor a ϕ * law.dεII_dτII τ ϕ

/-- `dτII_dεII(::MeltWeakening, ε; ϕ)` -/
def dτII_dεII (law : Law α) (a ε ϕ : α) : α := law.dτII_dεII (ε / factor a ϕ) ϕ / factor a ϕ

/-- `MeltWeakening(law; α = a)` as a law, which can be wrapped again -/
def weakened (law : Law α) (a : α) : Law α :=
  ⟨εII law a, τII law a, dεII_dτII law a, dτII_dεII law a⟩

/-- `PowerlawViscous`, which does not read `ϕ`, as a law -/
def powerlaw (p : SimpleViscous.Powerlaw.Params α) : Law α :=
  ⟨fun τ _ => SimpleViscous.Powerlaw.εII p τ, fun ε _ => SimpleViscous.Powerlaw.τII p ε,
    fun τ _ => SimpleViscous.Powerlaw.dεII_dτII p τ,
    fun ε _ => SimpleViscous.Powerlaw.dτII_dεII p ε⟩

end Generic

/-- The exponents that the constructor accepts. -/
def ValidExponent (a : ℝ) : Prop := 0 ≤ a

theorem factor_def (a ϕ : ℝ) : factor a ϕ = Real.exp (a * ϕ) := rfl

theorem factor_pos (a ϕ : ℝ) : 0 < factor a ϕ := Real.exp_pos _

variable {law : Law ℝ} {a ϕ : ℝ}

open SimpleViscous.Powerlaw (thinning thinning_valid)

/-- "For `ϕ = 0` the result equals that of `law` at `ϕ = 0`", for the four functions. -/
theorem no_melt (_ha : ValidExponent a) (x : ℝ) :
    εII law a x 0 = law.εII x 0 ∧ τII law a x 0 = law.τII x 0 ∧
      dεII_dτII law a x 0 = law.dεII_dτII x 0 ∧ dτII_dεII law a x 0 = law.dτII_dεII x 0 := by
  have h : factor a 0 = 1 := by rw [factor_def, mul_zero, Real.exp_zero]
  simp only [εII, τII, dεII_dτII, dτII_dεII, h, one_mul, div_one, and_self]

theorem no_melt_witness : ∃ (_law : Law ℝ) (a : ℝ), ValidExponent a :=
  ⟨powerlaw thinning, 26, by norm_num [ValidExponent]⟩

/-- "The viscosity at a given stress drops by `e^{-αϕ}`": the effective viscosity `τ / (2 ε̇)` of
the weakened law is `e^{-αϕ}` times that of the wrapped law, where that law deforms at all. -/
theorem viscosity_drop (_ha : ValidExponent a) {τ : ℝ} (_hε : 0 < law.εII τ ϕ) :
    τ / (2 * εII law a τ ϕ) = Real.exp (-(a * ϕ)) * (τ / (2 * law.εII τ ϕ)) := by
  rw [Real.exp_neg, εII, factor_def, mul_left_comm, ← div_div, ← div_div, ← div_div]
  ring

theorem viscosity_drop_witness :
    ∃ (law : Law ℝ) (a ϕ : ℝ), ValidExponent a ∧ ∃ τ : ℝ, 0 < law.εII τ ϕ :=
  ⟨powerlaw ⟨1, 1, 1⟩, 26, 0.05, by norm_num [ValidExponent], 1, by
    simp [powerlaw, SimpleViscous.Powerlaw.εII_def]⟩

/-- Invariant: the strain rate at the stress that `compute_τII` returns is the given one, if that
holds for the wrapped law at positive strain rates. -/
theorem εII_τII (_ha : ValidExponent a) (hlaw : ∀ ε, 0 < ε → law.εII (law.τII ε ϕ) ϕ = ε) {ε : ℝ}
    (hε : 0 < ε) : εII law a (τII law a ε ϕ) ϕ = ε := by
  have hf := factor_pos a ϕ
  rw [εII, τII, hlaw _ (div_pos hε hf)]; field_simp

theorem εII_τII_witness :
    ∃ (law : Law ℝ) (a ϕ : ℝ), ValidExponent a ∧
      (∀ ε, 0 < ε → law.εII (law.τII ε ϕ) ϕ = ε) ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨powerlaw thinning, 26, 0.05, by norm_num [ValidExponent],
    fun _ h => SimpleViscous.Powerlaw.εII_τII thinning_valid h.le, 1, one_pos⟩

/-- Invariant: the stress at the strain rate that `compute_εII` returns is the given one, if that
holds for the wrapped law at positive stresses. -/
theorem τII_εII (_ha : ValidExponent a) (hlaw : ∀ τ, 0 < τ → law.τII (law.εII τ ϕ) ϕ = τ) {τ : ℝ}
    (hτ : 0 < τ) : τII law a (εII law a τ ϕ) ϕ = τ := by
  rw [εII, τII, mul_div_cancel_left₀ _ (factor_pos a ϕ).ne', hlaw _ hτ]

theorem τII_εII_witness :
    ∃ (law : Law ℝ) (a ϕ : ℝ), ValidExponent a ∧
      (∀ τ, 0 < τ → law.τII (law.εII τ ϕ) ϕ = τ) ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨powerlaw thinning, 26, 0.05, by norm_num [ValidExponent],
    fun _ h => SimpleViscous.Powerlaw.τII_εII thinning_valid h.le, 1, one_pos⟩

/-- Invariant: `dεII_dτII` is the derivative of `compute_εII` with respect to stress, if that holds
for the wrapped law at positive stresses. -/
theorem hasDerivAt_εII (_ha : ValidExponent a)
    (hlaw : ∀ τ, 0 < τ → HasDerivAt (fun τ => law.εII τ ϕ) (law.dεII_dτII τ ϕ) τ) {τ : ℝ}
    (hτ : 0 < τ) : HasDerivAt (fun τ => εII law a τ ϕ) (dεII_dτII law a τ ϕ) τ :=
  (hlaw τ hτ).const_mul (factor a ϕ)

theorem hasDerivAt_εII_witness :
    ∃ (law : Law ℝ) (a ϕ : ℝ), ValidExponent a ∧
      (∀ τ, 0 < τ → HasDerivAt (fun τ => law.εII τ ϕ) (law.dεII_dτII τ ϕ) τ) ∧ ∃ τ : ℝ, 0 < τ :=
  ⟨powerlaw thinning, 26, 0.05, by norm_num [ValidExponent],
    fun _ h => SimpleViscous.Powerlaw.hasDerivAt_εII thinning_valid h, 1, one_pos⟩

/-- Invariant: `dτII_dεII` is the derivative of `compute_τII` with respect to strain rate, if that
holds for the wrapped law at positive strain rates. -/
theorem hasDerivAt_τII (_ha : ValidExponent a)
    (hlaw : ∀ ε, 0 < ε → HasDerivAt (fun ε => law.τII ε ϕ) (law.dτII_dεII ε ϕ) ε) {ε : ℝ}
    (hε : 0 < ε) : HasDerivAt (fun ε => τII law a ε ϕ) (dτII_dεII law a ε ϕ) ε := by
  have h := (hlaw _ (div_pos hε (factor_pos a ϕ))).comp ε
    ((hasDerivAt_id' ε).div_const (factor a ϕ))
  rwa [mul_one_div] at h

theorem hasDerivAt_τII_witness :
    ∃ (law : Law ℝ) (a ϕ : ℝ), ValidExponent a ∧
      (∀ ε, 0 < ε → HasDerivAt (fun ε => law.τII ε ϕ) (law.dτII_dεII ε ϕ) ε) ∧ ∃ ε : ℝ, 0 < ε :=
  ⟨powerlaw thinning, 26, 0.05, by norm_num [ValidExponent],
    fun _ h => SimpleViscous.Powerlaw.hasDerivAt_τII thinning_valid h, 1, one_pos⟩

/-- Invariant: wrapping twice adds the exponents, for the strain rate and the stress. -/
theorem nested {b : ℝ} (_ha : ValidExponent a) (_hb : ValidExponent b) (x : ℝ) :
    εII (weakened law a) b x ϕ = εII law (a + b) x ϕ ∧
      τII (weakened law a) b x ϕ = τII law (a + b) x ϕ := by
  have h : factor (a + b) ϕ = factor b ϕ * factor a ϕ := by
    simp only [factor_def, ← Real.exp_add]; ring_nf
  constructor
  · simp only [εII, weakened, h, mul_assoc]
  · simp only [τII, weakened, h, div_div]

theorem nested_witness :
    ∃ (_law : Law ℝ) (a _ϕ b : ℝ), ValidExponent a ∧ ValidExponent b :=
  ⟨powerlaw thinning, 26, 0.05, 5, by norm_num [ValidExponent], by norm_num [ValidExponent]⟩

/-- Invariant: at a given strain rate the stress of a power law `τ ∝ ε̇ⁿ` drops by `e^{-nαϕ}`. -/
theorem τII_powerlaw_drop {p : SimpleViscous.Powerlaw.Params ℝ} (hp : p.Valid)
    (_ha : ValidExponent a) {ε : ℝ} (hε : 0 ≤ ε) :
    τII (powerlaw p) a ε ϕ = Real.exp (-(p.n * (a * ϕ))) * SimpleViscous.Powerlaw.τII p ε := by
  have h2 := hp.ε0_pos
  have hr : ε / Real.exp (a * ϕ) / p.ε0 = Real.exp (-(a * ϕ)) * (ε / p.ε0) := by
    rw [Real.exp_neg]; field_simp
  simp only [τII, powerlaw, factor_def, SimpleViscous.Powerlaw.τII_def, hr]
  rw [Real.mul_rpow (Real.exp_pos _).le (by positivity), ← Real.exp_mul,
    show -(a * ϕ) * p.n = -(p.n * (a * ϕ)) by ring]
  ring

theorem τII_powerlaw_drop_witness :
    ∃ (a _ϕ : ℝ) (p : SimpleViscous.Powerlaw.Params ℝ), p.Valid ∧ ValidExponent a ∧
      ∃ ε : ℝ, 0 ≤ ε :=
  ⟨26, 0.05, thinning, thinning_valid, by norm_num [ValidExponent], 1, zero_le_one⟩

def entries : List Registry.Entry := [
  { thm := ``no_melt, id := "meltweakening-no-melt" },
  { thm := ``viscosity_drop, id := "meltweakening-viscosity-drop" },
  { thm := ``εII_τII, id := "meltweakening-rate-inverts-stress" },
  { thm := ``τII_εII, id := "meltweakening-stress-inverts-rate" },
  { thm := ``hasDerivAt_εII, id := "meltweakening-rate-derivative" },
  { thm := ``hasDerivAt_τII, id := "meltweakening-stress-derivative" },
  { thm := ``nested, id := "meltweakening-nested-exponents-add" },
  { thm := ``τII_powerlaw_drop, id := "meltweakening-powerlaw-stress-drop" }]

end GeoParamsSpec.MeltWeakening

end
