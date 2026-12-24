module

public import GeoParamsSpec.CreepLaw.Diffusion
public import Mathlib.Topology.Order.IntermediateValue
public import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

/-!
# Composite rheology: elements in series

Specification of `CompositeRheology` without parallel elements in
`src/CompositeRheologies/`. Elements in series carry the same stress and their
strain rates add:

  ε̇(τ) = Σᵢ ε̇ᵢ(τ).

`compute_τII` solves `ε̇(τ) = ε̇` by Newton iteration (`local_iterations_εII`).
`series_root_unique` shows that this equation has exactly one root `τ ≥ 0` for
every `ε̇ ≥ 0` when every element is a `SeriesElement` and one is unbounded.
Linear viscous, dislocation and diffusion creep are such elements.
-/

@[expose] public section

namespace GeoParamsSpec.Composite

open Scalar Filter Set

section Generic

variable {α : Type} [Scalar α]

/-- `compute_εII(::LinearViscous, τ)` -/
def linearεII (η τ : α) : α := τ / η / 2

/-- `compute_τII(::LinearViscous, ε)` -/
def linearτII (η ε : α) : α := 2 * η * ε

/-- `compute_εII(c, τ, (; T, P, f, d))` for
`c = CompositeRheology(DislocationCreep, DiffusionCreep, LinearViscous)` -/
def seriesεII (pdis : Dislocation.Params α) (pdif : Diffusion.Params α) (η τ T P f d : α) : α :=
  Dislocation.εII pdis τ T P f + Diffusion.εII pdif τ T P f d + linearεII η τ

end Generic

/-- Admissible strain rate of an element in series: continuous, strictly
increasing, and zero at zero stress, on `τ ≥ 0`. -/
structure SeriesElement (g : ℝ → ℝ) : Prop where
  cont : ContinuousOn g (Ici 0)
  mono : StrictMonoOn g (Ici 0)
  zero : g 0 = 0

theorem SeriesElement.nonneg {g : ℝ → ℝ} (h : SeriesElement g) {τ : ℝ} (hτ : 0 ≤ τ) :
    0 ≤ g τ := h.zero ▸ h.mono.monotoneOn self_mem_Ici hτ hτ

/-- The stress of a series composite exists and is unique. -/
theorem series_root_unique {k : ℕ} (g : Fin k → ℝ → ℝ) (hg : ∀ i, SeriesElement (g i))
    (i₀ : Fin k) (hunb : Tendsto (g i₀) atTop atTop) {ε : ℝ} (hε : 0 ≤ ε) :
    ∃! τ, 0 ≤ τ ∧ ∑ i, g i τ = ε := by
  set G := fun τ => ∑ i, g i τ
  have hcont : ContinuousOn G (Ici 0) := continuousOn_finsetSum _ fun i _ => (hg i).cont
  have hmono : StrictMonoOn G (Ici 0) := by
    intro a ha b hb hab
    exact Finset.sum_lt_sum (fun i _ => (hg i).mono.monotoneOn ha hb hab.le)
      ⟨i₀, Finset.mem_univ _, (hg i₀).mono ha hb hab⟩
  have hG0 : G 0 = 0 := Finset.sum_eq_zero fun i _ => (hg i).zero
  have hgle : ∀ τ, 0 ≤ τ → g i₀ τ ≤ G τ := fun τ hτ =>
    Finset.single_le_sum (fun i _ => (hg i).nonneg hτ) (Finset.mem_univ i₀)
  obtain ⟨b, hb⟩ := (hunb.eventually (eventually_ge_atTop ε)).and (eventually_ge_atTop 0)
    |>.exists
  have hεb : ε ≤ G b := hb.1.trans (hgle b hb.2)
  obtain ⟨τ, hτ, hτε⟩ := intermediate_value_Icc hb.2 (hcont.mono Icc_subset_Ici_self)
    ⟨hG0.symm ▸ hε, hεb⟩
  refine ⟨τ, ⟨hτ.1, hτε⟩, fun σ hσ => hmono.injOn hσ.1 hτ.1 ?_⟩
  exact hσ.2.trans hτε.symm

theorem linearεII_def (η τ : ℝ) : linearεII η τ = τ / η / 2 := rfl

theorem linearτII_def (η ε : ℝ) : linearτII η ε = 2 * η * ε := rfl

/-- For linear viscous elements the root is `τ = 2 ε / Σᵢ ηᵢ⁻¹`. -/
theorem linear_series_root {k : ℕ} (η : Fin k → ℝ) (hpos : ∑ i, (η i)⁻¹ ≠ 0) (ε τ : ℝ) :
    ∑ i, linearεII (η i) τ = ε ↔ τ = 2 * ε / ∑ i, (η i)⁻¹ := by
  have : ∑ i, linearεII (η i) τ = τ / 2 * ∑ i, (η i)⁻¹ := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [linearεII_def]; ring
  rw [this, eq_div_iff hpos]
  constructor <;> intro h <;> linarith

theorem linearεII_series {η : ℝ} (hη : 0 < η) : SeriesElement (linearεII η) where
  cont := by
    change ContinuousOn (fun τ : ℝ => τ / η / 2) _; fun_prop
  mono := by
    intro a _ b _ hab
    simp only [linearεII_def]
    gcongr
  zero := by simp [linearεII_def]

theorem linearεII_tendsto {η : ℝ} (hη : 0 < η) : Tendsto (linearεII η) atTop atTop := by
  change Tendsto (fun τ : ℝ => τ / η / 2) _ _
  exact (tendsto_id.atTop_div_const hη).atTop_div_const two_pos

/-- `linearτII` inverts `linearεII`. -/
theorem linearεII_τII {η : ℝ} (hη : η ≠ 0) (ε : ℝ) : linearεII η (linearτII η ε) = ε := by
  simp only [linearεII_def, linearτII_def]
  field_simp

section Dislocation

variable {p : Dislocation.Params ℝ} {T P f : ℝ}

theorem dislocation_series (hp : p.Valid) (hA : 0 < p.A) (hf : 0 < f) :
    SeriesElement (fun τ => Dislocation.εII p τ T P f) where
  cont := by
    simp only [Dislocation.εII_def]
    have := Real.continuous_rpow_const hp.n_pos.le
    fun_prop
  mono := by
    intro a ha b hb hab
    simp only [Dislocation.εII_def]
    have := hp.FE_pos
    have ha' : (0 : ℝ) ≤ a * p.FT := mul_nonneg ha hp.FT_pos.le
    have hpow : (a * p.FT) ^ p.n < (b * p.FT) ^ p.n :=
      Real.rpow_lt_rpow ha' (mul_lt_mul_of_pos_right hab hp.FT_pos) hp.n_pos
    gcongr
  zero := by
    simp [Dislocation.εII_def, Real.zero_rpow hp.n_pos.ne']

theorem dislocation_tendsto (hp : p.Valid) (hA : 0 < p.A) (hf : 0 < f) :
    Tendsto (fun τ => Dislocation.εII p τ T P f) atTop atTop := by
  simp only [Dislocation.εII_def]
  have := hp.FT_pos; have := hp.FE_pos
  have hc : 0 < p.A * f ^ p.r * Real.exp (-(p.E + P * p.V) / (p.R * T)) / p.FE := by positivity
  have h : Tendsto (fun τ => (τ * p.FT) ^ p.n) atTop atTop :=
    (tendsto_rpow_atTop hp.n_pos).comp (tendsto_id.atTop_mul_const hp.FT_pos)
  refine (h.const_mul_atTop hc).congr fun τ => ?_
  ring

end Dislocation

section Diffusion

variable {q : Diffusion.Params ℝ} {T P f d : ℝ}

theorem diffusion_series (hq : q.Valid) (hA : 0 < q.A) (hf : 0 < f) (hd : 0 < d) :
    SeriesElement (fun τ => Diffusion.εII q τ T P f d) := by
  simp only [Diffusion.εII_eq]
  exact dislocation_series (hq.toDislocation hd) (Diffusion.Params.toDislocation_A_pos hA hd) hf

theorem diffusion_tendsto (hq : q.Valid) (hA : 0 < q.A) (hf : 0 < f) (hd : 0 < d) :
    Tendsto (fun τ => Diffusion.εII q τ T P f d) atTop atTop := by
  simp only [Diffusion.εII_eq]
  exact dislocation_tendsto (hq.toDislocation hd) (Diffusion.Params.toDislocation_A_pos hA hd) hf

end Diffusion

/-- The composite of dislocation creep, diffusion creep and a linear viscous
element, as in the golden vectors, has a unique stress for every `ε ≥ 0`.
The prefactors are positive: both mechanisms are active. -/
theorem seriesεII_root_unique {pdis : Dislocation.Params ℝ} {pdif : Diffusion.Params ℝ}
    {η T P f d ε : ℝ} (hdis : pdis.Valid) (hdif : pdif.Valid) (hη : 0 < η)
    (hAdis : 0 < pdis.A) (hAdif : 0 < pdif.A)
    (hf : 0 < f) (hd : 0 < d) (hε : 0 ≤ ε) :
    ∃! τ, 0 ≤ τ ∧ seriesεII pdis pdif η τ T P f d = ε := by
  have := series_root_unique
    ![fun τ => Dislocation.εII pdis τ T P f, fun τ => Diffusion.εII pdif τ T P f d,
      linearεII η]
    (fun i => by
      fin_cases i
      · exact dislocation_series hdis hAdis hf
      · exact diffusion_series hdif hAdif hf hd
      · exact linearεII_series hη)
    2 (linearεII_tendsto hη) hε
  simpa [Fin.sum_univ_three, seriesεII, add_assoc] using this

end GeoParamsSpec.Composite
