module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry

/-!
# Permeability

Specification of `HazenPermeability`, `PowerLawPermeability` and `CarmanKozenyPermeability` in
`src/Permeability/Permeability.jl`.

The constructors reject the parameters outside `ValidHazen`, `PowerLaw.Valid` and
`CarmanKozeny.Valid` with an `ArgumentError`. They also reject parameters that are not finite; real
numbers have none of these. A porosity is not negative, so the laws are stated for `0 ≤ ϕ`. There
`fastpow`, which takes integer powers by multiplication and others as `exp(log(x) * n)`, is the real
power.
-/

@[expose] public section

namespace GeoParamsSpec.Permeability

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- `HazenPermeability(; C, D10)` -/
def hazen (C D10 : α) : α := C * (D10 * D10)

/-- The fields of `PowerLawPermeability`. -/
structure PowerLaw (α : Type) where
  c : α
  k0 : α
  /-- The stored reference porosity, called `ϕ` in Julia. -/
  ϕref : α
  n : α

/-- `PowerLawPermeability(; c, k0, ϕ = ϕref, n)(; ϕ)` -/
def powerLaw (p : PowerLaw α) (ϕ : α) : α := p.c * p.k0 * rpow ϕ p.n

/-- `pow_check(x, n)`, to which `@pow` turns `x^n` -/
def powCheck (x n : α) : α :=
  if isZero (x - 1) || isZero (n - 1) then x else if isZero n then 1 else rpow x n

/-- The fields of `CarmanKozenyPermeability`. -/
structure CarmanKozeny (α : Type) where
  c : α
  ϕ0 : α
  n : α

/-- `CarmanKozenyPermeability(; c, ϕ0, n)(; ϕ)` -/
def carmanKozeny (p : CarmanKozeny α) (ϕ : α) : α := p.c * powCheck (ϕ / p.ϕ0) p.n

end Generic

/-! ## Theorems over ℝ -/

section Real

open Set

/-- `HazenPermeability` accepts these parameters. -/
abbrev ValidHazen (C D10 : ℝ) : Prop := 0 ≤ C ∧ 0 ≤ D10

/-- `PowerLawPermeability` accepts these parameters. -/
structure PowerLaw.Valid (p : PowerLaw ℝ) : Prop where
  c : 0 ≤ p.c
  k0 : 0 ≤ p.k0
  n : 0 ≤ p.n

/-- `CarmanKozenyPermeability` accepts these parameters. -/
structure CarmanKozeny.Valid (p : CarmanKozeny ℝ) : Prop where
  c : 0 ≤ p.c
  ϕ0 : 0 < p.ϕ0
  n : 0 ≤ p.n

/-- The shortcuts of `pow_check` do not change the power. -/
private theorem powCheck_real (x n : ℝ) : powCheck x n = x ^ n := by
  simp only [powCheck, Scalar.isZero_real, Scalar.rpow_real, Bool.or_eq_true, decide_eq_true_eq,
    sub_eq_zero]
  split_ifs with h h'
  · rcases h with rfl | rfl <;> simp
  · simp [h']
  · rfl

/-! ### Hazen -/

/-- Invariant: for a positive Hazen constant the permeability increases with the effective grain
size, over all grain sizes that the constructor accepts. With `C = 0` it is zero. -/
theorem hazen_strictMonoOn (C : ℝ) (hC : 0 < C) : StrictMonoOn (hazen C) (Ici 0) := by
  intro a ha b _ hab
  have ha : 0 ≤ a := ha
  simp only [hazen]
  exact mul_lt_mul_of_pos_left (by nlinarith) hC

/-- `C` has no unit and `D10` is a length, so the permeability `k = C D10²` is an area: with lengths
scaled by a characteristic length `L`, as `nondimensionalize` does, it is scaled by `L²`. -/
theorem hazen_homogeneous (C D10 L : ℝ) (h : ValidHazen C D10) (hL : 0 < L) :
    ValidHazen C (D10 / L) ∧ hazen C (D10 / L) = hazen C D10 / L ^ 2 := by
  refine ⟨⟨h.1, div_nonneg h.2 hL.le⟩, ?_⟩
  simp only [hazen]
  field_simp

/-! ### Power law -/

/-- Invariant: the permeability increases with the porosity. The constructor also accepts zeros for
`c`, `k0` and `n`, with which the permeability is constant. -/
theorem powerLaw_strictMonoOn (p : PowerLaw ℝ) (hc : 0 < p.c) (hk : 0 < p.k0) (hn : 0 < p.n) :
    StrictMonoOn (powerLaw p) (Ici 0) := fun _ ha _ _ hab =>
  mul_lt_mul_of_pos_left (Real.rpow_lt_rpow ha hab hn) (mul_pos hc hk)

/-- "`k0`: The reference permeability, reached for `c = 1` at `ϕ = 1`": over all porosities the
permeability is not negative and at most `c k0`, its value at `ϕ = 1`. -/
theorem powerLaw_bounds (p : PowerLaw ℝ) (ϕ : ℝ) (hp : p.Valid) (hϕ : ϕ ∈ Icc 0 1) :
    0 ≤ powerLaw p ϕ ∧ powerLaw p ϕ ≤ powerLaw p 1 ∧ powerLaw p 1 = p.c * p.k0 := by
  have hck := mul_nonneg hp.c hp.k0
  refine ⟨mul_nonneg hck (Real.rpow_nonneg hϕ.1 _), ?_, by simp [powerLaw]⟩
  exact mul_le_mul_of_nonneg_left (Real.rpow_le_rpow hϕ.1 hϕ.2 hp.n) hck

/-- "`n`: The exponent": a porosity `a` times as large gives a permeability `a ^ n` times as large.
At `a = 0` this is the permeability without pores, which is zero for `n > 0`. The parameters are
valid to leave out `n < 0`, with which the power is infinite there. -/
theorem powerLaw_rescale (p : PowerLaw ℝ) (a ϕ : ℝ) (_hp : p.Valid) (ha : 0 ≤ a) (hϕ : 0 ≤ ϕ) :
    powerLaw p (a * ϕ) = a ^ p.n * powerLaw p ϕ := by
  simp only [powerLaw, Scalar.rpow_real, Real.mul_rpow ha hϕ]
  ring

/-- "`ϕ`: A reference porosity that is stored but does not enter the permeability": at the stored
porosity the permeability is below `c k0`. A law `c k0 (ϕ / ϕref) ^ n` would give `c k0` there. The
stored porosity is taken between 0 and 1, as a porosity is. -/
theorem powerLaw_at_stored_porosity (p : PowerLaw ℝ) (hc : 0 < p.c) (hk : 0 < p.k0) (hn : 0 < p.n)
    (hϕ : p.ϕref ∈ Ioo 0 1) : powerLaw p p.ϕref < p.c * p.k0 :=
  mul_lt_of_lt_one_right (mul_pos hc hk) (Real.rpow_lt_one hϕ.1.le hϕ.2 hn)

/-! ### Carman-Kozeny -/

/-- "`c`: The Carman-Kozeny constant, the permeability at `ϕ = ϕ0`". -/
theorem carmanKozeny_reference (p : CarmanKozeny ℝ) (hp : p.Valid) :
    carmanKozeny p p.ϕ0 = p.c := by
  simp [carmanKozeny, powCheck_real, div_self hp.ϕ0.ne']

/-- Invariant: the permeability increases with the porosity. The constructor also accepts zeros for
`c` and `n`, with which the permeability is constant. -/
theorem carmanKozeny_strictMonoOn (p : CarmanKozeny ℝ) (hc : 0 < p.c) (hϕ0 : 0 < p.ϕ0)
    (hn : 0 < p.n) : StrictMonoOn (carmanKozeny p) (Ici 0) := by
  intro a ha b _ hab
  simp only [carmanKozeny, powCheck_real]
  exact mul_lt_mul_of_pos_left
    (Real.rpow_lt_rpow (div_nonneg ha hϕ0.le) (div_lt_div_of_pos_right hab hϕ0) hn) hc

/-- "`n`: The exponent": a porosity `a` times as large gives a permeability `a ^ n` times as large.
At `a = 0` this is the permeability without pores, which is zero for `n > 0`. -/
theorem carmanKozeny_rescale (p : CarmanKozeny ℝ) (a ϕ : ℝ) (hp : p.Valid) (ha : 0 ≤ a)
    (hϕ : 0 ≤ ϕ) : carmanKozeny p (a * ϕ) = a ^ p.n * carmanKozeny p ϕ := by
  simp only [carmanKozeny, powCheck_real, mul_div_assoc,
    Real.mul_rpow ha (div_nonneg hϕ hp.ϕ0.le)]
  ring

/-- Invariant: the law is the power law whose permeability at `ϕ = 1` is `c / ϕ0 ^ n`, and that
power law is one that `PowerLawPermeability` accepts, whatever porosity it stores. -/
theorem carmanKozeny_eq_powerLaw (p : CarmanKozeny ℝ) (ϕ ϕref : ℝ) (hp : p.Valid) (hϕ : 0 ≤ ϕ) :
    let q : PowerLaw ℝ := { c := 1, k0 := p.c / p.ϕ0 ^ p.n, ϕref, n := p.n }
    q.Valid ∧ carmanKozeny p ϕ = powerLaw q ϕ := by
  refine ⟨⟨zero_le_one, div_nonneg hp.c (Real.rpow_nonneg hp.ϕ0.le _), hp.n⟩, ?_⟩
  simp only [carmanKozeny, powCheck_real, powerLaw, Scalar.rpow_real, Real.div_rpow hϕ hp.ϕ0.le]
  ring

/-! ### Witnesses -/

private theorem powerLaw_default_valid : (⟨1, 1e-12, 1e-2, 3⟩ : PowerLaw ℝ).Valid := by
  constructor <;> norm_num

private theorem carmanKozeny_default_valid : (⟨1, 1e-2, 3⟩ : CarmanKozeny ℝ).Valid := by
  constructor <;> norm_num

theorem hazen_strictMonoOn_witness : ∃ C : ℝ, 0 < C := ⟨1, one_pos⟩

theorem hazen_homogeneous_witness : ∃ C D10 L : ℝ, ValidHazen C D10 ∧ 0 < L :=
  ⟨1, 1e-4, 1e5, by norm_num [ValidHazen], by norm_num⟩

theorem powerLaw_strictMonoOn_witness : ∃ p : PowerLaw ℝ, 0 < p.c ∧ 0 < p.k0 ∧ 0 < p.n :=
  ⟨⟨1, 1e-12, 1e-2, 3⟩, by norm_num⟩

theorem powerLaw_bounds_witness : ∃ (p : PowerLaw ℝ) (ϕ : ℝ), p.Valid ∧ ϕ ∈ Icc 0 1 :=
  ⟨_, 0.1, powerLaw_default_valid, by norm_num⟩

theorem powerLaw_rescale_witness : ∃ (p : PowerLaw ℝ) (a ϕ : ℝ), p.Valid ∧ 0 ≤ a ∧ 0 ≤ ϕ :=
  ⟨_, 2, 0.1, powerLaw_default_valid, by norm_num⟩

theorem powerLaw_at_stored_porosity_witness :
    ∃ p : PowerLaw ℝ, 0 < p.c ∧ 0 < p.k0 ∧ 0 < p.n ∧ p.ϕref ∈ Ioo 0 1 :=
  ⟨⟨1, 1e-12, 1e-2, 3⟩, by norm_num⟩

theorem carmanKozeny_reference_witness : ∃ p : CarmanKozeny ℝ, p.Valid :=
  ⟨_, carmanKozeny_default_valid⟩

theorem carmanKozeny_strictMonoOn_witness :
    ∃ p : CarmanKozeny ℝ, 0 < p.c ∧ 0 < p.ϕ0 ∧ 0 < p.n := ⟨⟨1, 1e-2, 3⟩, by norm_num⟩

theorem carmanKozeny_rescale_witness :
    ∃ (p : CarmanKozeny ℝ) (a ϕ : ℝ), p.Valid ∧ 0 ≤ a ∧ 0 ≤ ϕ :=
  ⟨_, 2, 0.1, carmanKozeny_default_valid, by norm_num⟩

theorem carmanKozeny_eq_powerLaw_witness :
    ∃ (p : CarmanKozeny ℝ) (ϕ _ϕref : ℝ), p.Valid ∧ 0 ≤ ϕ :=
  ⟨_, 0.1, 1e-2, carmanKozeny_default_valid, by norm_num⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``hazen_strictMonoOn, id := "permeability-hazen-increasing" },
  { thm := ``hazen_homogeneous, id := "permeability-hazen-homogeneous" },
  { thm := ``powerLaw_strictMonoOn, id := "permeability-powerlaw-increasing" },
  { thm := ``powerLaw_bounds, id := "permeability-powerlaw-bounds" },
  { thm := ``powerLaw_rescale, id := "permeability-powerlaw-exponent" },
  { thm := ``powerLaw_at_stored_porosity, id := "permeability-powerlaw-stored-porosity" },
  { thm := ``carmanKozeny_reference, id := "permeability-carmankozeny-reference" },
  { thm := ``carmanKozeny_strictMonoOn, id := "permeability-carmankozeny-increasing" },
  { thm := ``carmanKozeny_rescale, id := "permeability-carmankozeny-exponent" },
  { thm := ``carmanKozeny_eq_powerLaw, id := "permeability-carmankozeny-power-law" }]

end GeoParamsSpec.Permeability

end
