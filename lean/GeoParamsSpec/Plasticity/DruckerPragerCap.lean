module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Drucker–Prager cap plasticity

Specification of the constructor check, the cohesion softening, the cap geometry and the branch
test of the yield function of `DruckerPragerCap` in `src/Plasticity/DruckerPragerCap.jl`. The values
of the yield function and the flow potential are modeled in
`GeoParamsSpec.Plasticity.DruckerPragerCapYield`. Here `cap_at_apex` proves the geometry of "With
`pT` at the apex the cap vanishes and the law is Drucker-Prager".

In the plane of pressure `P` and stress invariant `τII`, the yield surface is the line
`τII = k P + c` with `k = sin ϕ` and `c = C cos ϕ`, closed by a circle of center `(py, 0)` and
radius `Ry`. The flow potential has the slope `kq = sin Ψ` and a circle of center `(pq, 0)` and
radius `Rf`. The angle `α` has `tan α = k`, so `cos α = 1 / √(1 + k²)` and `sin α = k cos α`.
-/

@[expose] public section

namespace GeoParamsSpec.DruckerPragerCap

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- Tensile strength scaled with the effective cohesion `Ceff`, for the cohesion `C₀` stored in
the law. -/
def softenedTensileStrength (C₀ pT Ceff : α) : α :=
  pT * (if isZero C₀ then 1 else Ceff / C₀)

/-- `_soften_cap_cohesion(s, EII, perturbation_C, C, pT)`, where `Csoft = s.softening_C(EII, C)`:
the effective cohesion and tensile strength. -/
def softenedCapStrengths (C₀ pT Csoft perturbationC : α) : α × α :=
  let Ceff := Csoft * perturbationC
  (Ceff, softenedTensileStrength C₀ pT Ceff)

/-- Result of `compute_tensile_cap`. -/
structure TensileCap (α : Type) where
  k : α
  kq : α
  c : α
  a : α
  b : α
  py : α
  Ry : α
  pd : α
  τd : α
  pq : α
  Rf : α
  pdf : α
  sdf : α
  normvRf : α

/-- `compute_tensile_cap(sinϕ, cosϕ, sinψ, C, pT)` -/
def tensileCap (sinϕ cosϕ sinψ C pT : α) : TensileCap α :=
  let k := sinϕ
  let kq := sinψ
  let c := C * cosϕ
  let a := sqrt (1 + k * k)
  let b := sqrt (1 + kq * kq)
  let cosa := a⁻¹
  let sina := k * cosa
  let g := k * pT + c
  let Ry := (if lt g 0 then 0 else g) * cosa * (1 - sina)⁻¹
  let py := pT + Ry
  let pd := py - Ry * sina
  let τd := Ry * cosa
  let pq := pd + kq * τd
  let Rf := pq - pT
  let sdf := Rf * b⁻¹
  let pdf := pq - kq * sdf
  let normvRf := b * cosa * (1 - sina + kq * cosa)⁻¹
  { k, kq, c, a, b, py, Ry, pd, τd, pq, Rf, pdf, sdf, normvRf }

/-- `ismode2_yield(py, pd, τd, τII, P)`: the yield function takes its shear branch. -/
def ismode2Yield (py pd τd τII P : α) : Bool :=
  le (τd * (py - P)) (τII * (py - pd))

end Generic

/-! ## Theorems over ℝ -/

section Real

variable {sinϕ cosϕ sinψ C pT : ℝ}

/-- Conditions that the constructor enforces: "`pT ≤ 0` and `C cos(ϕ) + pT sin(ϕ) ≥ 0`". Julia
admits a rounding error in the second condition, and also requires `0 ≤ ϕ < 90` in degrees, finite
values, and the second condition at the friction angles that a softening law of GeoParams gives. The
further condition `sin(Ψ) > sin(ϕ) - √(1 + sin(ϕ)²)`, under which `Rf` is positive if `pT` is above
the apex, is not part of this definition, so the theorems also hold without it. -/
abbrev ValidCap (sinϕ cosϕ C pT : ℝ) : Prop := pT ≤ 0 ∧ 0 ≤ C * cosϕ + pT * sinϕ

/-- `cos α` for `tan α = k`. -/
noncomputable abbrev cosα (k : ℝ) : ℝ := 1 / Real.sqrt (1 + k ^ 2)

/-- `sin α` for `tan α = k`. -/
noncomputable abbrev sinα (k : ℝ) : ℝ := k * cosα k

private theorem cosα_pos (k : ℝ) : 0 < cosα k := by unfold cosα; positivity

private theorem sinα_sq (k : ℝ) : sinα k ^ 2 + cosα k ^ 2 = 1 := by
  have h : Real.sqrt (1 + k ^ 2) ^ 2 = 1 + k ^ 2 := Real.sq_sqrt (by positivity)
  have h0 : Real.sqrt (1 + k ^ 2) ≠ 0 := by positivity
  unfold sinα cosα
  field_simp
  linarith

private theorem sinα_lt_one (k : ℝ) : 0 < 1 - sinα k := by
  nlinarith [sinα_sq k, cosα_pos k, sq_nonneg (sinα k - 1), sq_pos_of_pos (cosα_pos k)]

/-- Cap radius: the distance `k pT + c` of `pT` from the apex, bounded below by zero. -/
private noncomputable abbrev radius (sinϕ cosϕ C pT : ℝ) : ℝ :=
  max (sinϕ * pT + C * cosϕ) 0 * cosα sinϕ / (1 - sinα sinϕ)

private theorem radius_nonneg : 0 ≤ radius sinϕ cosϕ C pT :=
  div_nonneg (mul_nonneg (le_max_right _ _) (cosα_pos _).le) (sinα_lt_one _).le

private theorem cap_eq (sinϕ cosϕ sinψ C pT : ℝ) :
    let R := radius sinϕ cosϕ C pT
    let D := 1 - sinα sinϕ + sinψ * cosα sinϕ
    let b := Real.sqrt (1 + sinψ ^ 2)
    tensileCap sinϕ cosϕ sinψ C pT =
      { k := sinϕ, kq := sinψ, c := C * cosϕ, a := Real.sqrt (1 + sinϕ ^ 2), b := b,
        py := pT + R, Ry := R, pd := pT + R * (1 - sinα sinϕ), τd := R * cosα sinϕ,
        pq := pT + R * D, Rf := R * D, pdf := pT + R * D - sinψ * (R * D / b),
        sdf := R * D / b, normvRf := b * cosα sinϕ / D } := by
  have hm (g : ℝ) : (if g < 0 then 0 else g) = max g 0 := by
    split_ifs with h
    · rw [max_eq_right h.le]
    · rw [max_eq_left (not_lt.1 h)]
  simp only [tensileCap, Scalar.sqrt_real, Scalar.lt_real, decide_eq_true_eq, hm, radius, sinα,
    cosα, ← pow_two, div_eq_mul_inv, one_mul, TensileCap.mk.injEq, true_and, and_true]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> ring

/-- `compute_tensile_cap` returns the "cap parameters from Popov et al. (2025)": the center of the
yield cap is `py = (pT + c cos α) / (1 - sin α)` and its radius reaches from there to `pT`. The
constructor check makes the bound of the radius at zero inactive. -/
theorem cap_center (sinψ : ℝ) (hv : ValidCap sinϕ cosϕ C pT) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    cap.py = (pT + C * cosϕ * cosα sinϕ) / (1 - sinα sinϕ) ∧ cap.Ry = cap.py - pT := by
  have h1 := (sinα_lt_one sinϕ).ne'
  have hg : max (sinϕ * pT + C * cosϕ) 0 = sinϕ * pT + C * cosϕ :=
    max_eq_left (by linarith [hv.2])
  simp only [cap_eq, radius, hg]
  refine ⟨?_, by ring⟩
  rw [eq_div_iff h1, add_mul, div_mul_cancel₀ _ h1]
  simp only [sinα]; ring

theorem cap_center_witness :
    ∃ sinϕ cosϕ C pT _sinψ : ℝ, ValidCap sinϕ cosϕ C pT :=
  ⟨3 / 5, 4 / 5, 1e7, -1e5, 0, by norm_num, by norm_num⟩

/-- The two branches of the documented yield function, "F = τII - k P - c or
a (√(τII² + (P - py)²) - Ry)", meet at the delimiter point `(pd, τd)`: it lies on the shear line
and on the circle, whose radius is perpendicular to the line there. The surface is therefore smooth
where the radius is positive, that is, for `pT` above the apex `-C cot ϕ` of the shear line. With
`pT` at the apex the circle is a point and the surface has the corner of the Drucker-Prager cone.
The other end of the circle is the tensile strength `pT`. -/
theorem yieldCap_tangent (sinψ : ℝ) (hv : ValidCap sinϕ cosϕ C pT) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    cap.τd - cap.k * cap.pd - cap.c = 0 ∧
      cap.τd ^ 2 + (cap.pd - cap.py) ^ 2 = cap.Ry ^ 2 ∧
      (cap.pd - cap.py) + cap.k * cap.τd = 0 ∧ cap.py - cap.Ry = pT := by
  have h1 := (sinα_lt_one sinϕ).ne'
  have hs := sinα_sq sinϕ
  have hg : max (sinϕ * pT + C * cosϕ) 0 = sinϕ * pT + C * cosϕ :=
    max_eq_left (by linarith [hv.2])
  have hR : radius sinϕ cosϕ C pT * (1 - sinα sinϕ) = (sinϕ * pT + C * cosϕ) * cosα sinϕ := by
    rw [radius, hg, div_mul_cancel₀ _ h1]
  have hc : cosα sinϕ * (1 + sinϕ ^ 2) * cosα sinϕ = 1 := by
    simp only [sinα] at hs; linear_combination hs
  simp only [cap_eq]
  refine ⟨?_, ?_, ?_, by ring⟩
  · have hR' : radius sinϕ cosϕ C pT * cosα sinϕ * (1 - sinα sinϕ) =
        (sinϕ * (pT + radius sinϕ cosϕ C pT * (1 - sinα sinϕ)) + C * cosϕ) *
          (1 - sinα sinϕ) := by
      rw [hR]; simp only [sinα] at hR ⊢
      linear_combination cosα sinϕ * hR + (sinϕ * pT + C * cosϕ) * hc
    linarith [mul_right_cancel₀ h1 hR']
  · linear_combination radius sinϕ cosϕ C pT ^ 2 * hs
  · simp only [sinα]; ring

theorem yieldCap_tangent_witness :
    ∃ sinϕ cosϕ C pT _sinψ : ℝ, ValidCap sinϕ cosϕ C pT :=
  ⟨3 / 5, 4 / 5, 1e7, -1e5, 0, by norm_num, by norm_num⟩

/-- The same for the documented flow potential, "Q = τII - kq P - const or
b (√(τII² + (P - pq)²) - Rf)", for a dilation angle of at least zero, although the constructor also
accepts negative ones: the shear line of slope `kq`
through `(pdf, sdf)` touches the circle there, the circle ends at the tensile strength `pT`, and
`(pd, τd)` lies on the ray from the center `(pq, 0)` through `(pdf, sdf)`, at `normvRf` times its
distance. -/
theorem flowCap_tangent (sinϕ cosϕ C pT : ℝ) (hψ : 0 ≤ sinψ) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    cap.sdf ^ 2 + (cap.pdf - cap.pq) ^ 2 = cap.Rf ^ 2 ∧
      (cap.pdf - cap.pq) + cap.kq * cap.sdf = 0 ∧ cap.pq - cap.Rf = pT ∧
      cap.pd - cap.pq = cap.normvRf * (cap.pdf - cap.pq) ∧ cap.τd = cap.normvRf * cap.sdf := by
  have hD : 1 - sinα sinϕ + sinψ * cosα sinϕ ≠ 0 :=
    (add_pos_of_pos_of_nonneg (sinα_lt_one _) (mul_nonneg hψ (cosα_pos _).le)).ne'
  have hb : Real.sqrt (1 + sinψ ^ 2) ≠ 0 := by positivity
  have hb2 : Real.sqrt (1 + sinψ ^ 2) ^ 2 = 1 + sinψ ^ 2 := Real.sq_sqrt (by positivity)
  simp only [cap_eq]
  generalize radius sinϕ cosϕ C pT = R at *
  generalize 1 - sinα sinϕ = s at *
  generalize cosα sinϕ = q at *
  generalize Real.sqrt (1 + sinψ ^ 2) = b at *
  refine ⟨?_, by ring, by ring, ?_, ?_⟩
  · field_simp; linear_combination -(R ^ 2 * (s + sinψ * q) ^ 2) * hb2
  · field_simp; ring
  · rw [div_mul_div_comm, eq_div_iff (mul_ne_zero hD hb)]; ring

theorem flowCap_tangent_witness : ∃ sinψ _sinϕ _cosϕ _C _pT : ℝ, 0 ≤ sinψ :=
  ⟨1 / 2, 3 / 5, 4 / 5, 1e7, -1e5, by norm_num⟩

/-- Invariant: for friction angles of at least zero, which the constructor requires, and dilation
angles of at least zero, which it does not, the pressures are ordered
`pT ≤ pd ≤ py` and `pd ≤ pq`, and the radii and the stress `τd` at the delimiter are not
negative. -/
theorem cap_order (cosϕ C pT : ℝ) (hϕ : 0 ≤ sinϕ) (hψ : 0 ≤ sinψ) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    (pT ≤ cap.pd ∧ cap.pd ≤ cap.py ∧ cap.pd ≤ cap.pq) ∧ 0 ≤ cap.τd ∧ 0 ≤ cap.Ry ∧ 0 ≤ cap.Rf := by
  have hR := radius_nonneg (sinϕ := sinϕ) (cosϕ := cosϕ) (C := C) (pT := pT)
  have h1 := (sinα_lt_one sinϕ).le
  have hq := (cosα_pos sinϕ).le
  have hs : 0 ≤ sinα sinϕ := mul_nonneg hϕ hq
  have hd := mul_nonneg hψ hq
  simp only [cap_eq]
  refine ⟨⟨?_, ?_, ?_⟩, mul_nonneg hR hq, hR, mul_nonneg hR (add_nonneg h1 hd)⟩
  · linarith [mul_nonneg hR h1]
  · nlinarith [mul_nonneg hR hs]
  · nlinarith [mul_nonneg hR hd]

theorem cap_order_witness : ∃ sinϕ sinψ _cosϕ _C _pT : ℝ, 0 ≤ sinϕ ∧ 0 ≤ sinψ :=
  ⟨1 / 2, 1 / 2, 4 / 5, 1e7, -1e5, by norm_num, by norm_num⟩

/-- `radius` is positive for `pT` above the apex. -/
private theorem radius_pos (h : 0 < C * cosϕ + pT * sinϕ) : 0 < radius sinϕ cosϕ C pT := by
  have : 0 < max (sinϕ * pT + C * cosϕ) 0 := lt_max_of_lt_left (by linarith)
  exact div_pos (mul_pos this (cosα_pos _)) (sinα_lt_one _)

/-- The delimiter pressure is `pd = pT (1 + sin α) + C cos ϕ cos α`, and at the stress `τII = τd` of
the delimiter point the yield function changes from the cap to its shear branch at `P = pd`. The
pressure at which the test `τII (py - pd) ≥ τd (py - P)` changes depends on `τII`. `pT` lies above
the apex of the shear line; the constructor also accepts the apex itself, where `τd = 0`. -/
theorem modeSwitchPressure (sinψ : ℝ) (h : 0 < C * cosϕ + pT * sinϕ) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    cap.pd = pT * (1 + sinα sinϕ) + C * cosϕ * cosα sinϕ ∧
      ∀ P, ismode2Yield cap.py cap.pd cap.τd cap.τd P = true ↔ cap.pd ≤ P := by
  have hτ := mul_pos (radius_pos h) (cosα_pos sinϕ)
  have hg : max (sinϕ * pT + C * cosϕ) 0 = sinϕ * pT + C * cosϕ :=
    max_eq_left (by linarith)
  refine ⟨?_, fun P => ?_⟩
  · simp only [cap_eq, radius, hg]
    rw [div_mul_cancel₀ _ (sinα_lt_one sinϕ).ne']
    simp only [sinα]; ring
  · simp only [ismode2Yield, Scalar.le_real, decide_eq_true_eq, cap_eq]
    rw [mul_le_mul_iff_right₀ hτ]
    constructor <;> intro _ <;> linarith

theorem modeSwitchPressure_witness :
    ∃ sinϕ cosϕ C pT _sinψ : ℝ, 0 < C * cosϕ + pT * sinϕ :=
  ⟨3 / 5, 4 / 5, 1e7, -1e5, 0, by norm_num⟩

/-- "On the yield surface the branch thus changes at `P = pd`": at every point with `τII ≥ 0` where
one of the two documented branches of `F` is zero, the test selects the shear branch exactly when
`pd ≤ P`. The constructor requires `ϕ ≥ 0`; `pT` lies above the apex, as in `modeSwitchPressure`. -/
theorem modeSwitch_on_yieldSurface (sinψ : ℝ) {τII P : ℝ} (hϕ : 0 ≤ sinϕ)
    (h : 0 < C * cosϕ + pT * sinϕ) (hτ : 0 ≤ τII) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    (τII - cap.k * P - cap.c = 0 ∨
        cap.a * (Real.sqrt (τII ^ 2 + (P - cap.py) ^ 2) - cap.Ry) = 0) →
      (ismode2Yield cap.py cap.pd cap.τd τII P = true ↔ cap.pd ≤ P) := by
  have hR := radius_pos h
  have hq := cosα_pos sinϕ
  have hs : 0 ≤ sinα sinϕ := mul_nonneg hϕ hq.le
  have hsq := sinα_sq sinϕ
  have hg : max (sinϕ * pT + C * cosϕ) 0 = sinϕ * pT + C * cosϕ :=
    max_eq_left (by linarith)
  have hR' : radius sinϕ cosϕ C pT * (1 - sinα sinϕ) = (sinϕ * pT + C * cosϕ) * cosα sinϕ := by
    rw [radius, hg, div_mul_cancel₀ _ (sinα_lt_one sinϕ).ne']
  have hsk : sinα sinϕ = sinϕ * cosα sinϕ := rfl
  simp only [ismode2Yield, Scalar.le_real, decide_eq_true_eq, cap_eq]
  generalize radius sinϕ cosϕ C pT = R at *
  generalize sinα sinϕ = s at *
  generalize cosα sinϕ = q at *
  -- The test compares `τII s + (P - py) q` with zero.
  have htest : R * q * (pT + R - P) ≤ τII * (pT + R - (pT + R * (1 - s))) ↔
      0 ≤ τII * s + (P - (pT + R)) * q := by
    rw [← mul_le_mul_iff_right₀ hR (b := 0)]
    constructor <;> intro _ <;> linarith
  rw [htest]
  rintro (hl | hc)
  · -- On the line the compared quantity is `(P - pd) / q`.
    have e : (τII * s + (P - (pT + R)) * q) * q = P - (pT + R * (1 - s)) := by
      have hτ' : τII = sinϕ * P + C * cosϕ := by linarith
      rw [hτ']
      linear_combination (P - pT - R) * hsq - s * hR' + (s * pT - P * s) * hsk
    constructor
    · intro h0; nlinarith [mul_nonneg h0 hq.le]
    · intro h0; exact nonneg_of_mul_nonneg_left (by linarith) hq
  · have ha : Real.sqrt (1 + sinϕ ^ 2) ≠ 0 := by positivity
    have hr : Real.sqrt (τII ^ 2 + (P - (pT + R)) ^ 2) = R := by
      have := (mul_eq_zero.1 hc).resolve_left ha; linarith
    have hr2 : τII ^ 2 + (P - (pT + R)) ^ 2 = R ^ 2 := by
      rw [← Real.sq_sqrt (by positivity : 0 ≤ τII ^ 2 + (P - (pT + R)) ^ 2), hr]
    generalize hu : P - (pT + R) = u at *
    have hP : pT + R * (1 - s) ≤ P ↔ -(R * s) ≤ u := by
      constructor <;> intro _ <;> linarith
    rw [hP]
    have key : (τII * s) ^ 2 - (u * q) ^ 2 = (R * s) ^ 2 - u ^ 2 := by
      linear_combination s ^ 2 * hr2 - u ^ 2 * hsq
    have hRs := mul_nonneg hR.le hs
    have hτs := mul_nonneg hτ hs
    constructor
    · intro h0
      by_contra hlt
      rw [not_le] at hlt
      have h1 : 0 ≤ -u * q := mul_nonneg (by linarith) hq.le
      have h2 : (-u * q) ^ 2 ≤ (τII * s) ^ 2 := pow_le_pow_left₀ h1 (by linarith) 2
      have h3 : (R * s) ^ 2 < (-u) ^ 2 := pow_lt_pow_left₀ (by linarith) hRs two_ne_zero
      linarith [mul_pow (-u) q 2, mul_pow u q 2, neg_sq u]
    · intro h0
      by_contra hlt
      rw [not_le] at hlt
      have h1 : u < 0 := by
        by_contra hu0
        linarith [mul_nonneg (not_lt.1 hu0) hq.le]
      have h2 : (τII * s) ^ 2 < (-u * q) ^ 2 := pow_lt_pow_left₀ (by linarith) hτs two_ne_zero
      have h3 : (-u) ^ 2 ≤ (R * s) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
      linarith [mul_pow (-u) q 2, mul_pow u q 2, neg_sq u]

theorem modeSwitch_on_yieldSurface_witness :
    ∃ sinϕ cosϕ C pT _sinψ τII _P : ℝ, 0 ≤ sinϕ ∧ 0 < C * cosϕ + pT * sinϕ ∧ 0 ≤ τII :=
  ⟨3 / 5, 4 / 5, 1e7, -1e5, 0, 1e7, 1e7, by norm_num, by norm_num, by norm_num⟩

/-- "With `pT` at the apex the cap vanishes": for `pT = -C cot ϕ`, both radii are zero and the
delimiter point is the apex `(pT, 0)`. -/
theorem cap_at_apex (cosϕ sinψ C : ℝ) (hϕ : 0 < sinϕ) :
    let pT := -(C * (cosϕ / sinϕ))
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    cap.Ry = 0 ∧ cap.Rf = 0 ∧ cap.τd = 0 ∧ cap.pd = pT ∧ cap.k * cap.pd + cap.c = 0 := by
  have hg : sinϕ * -(C * (cosϕ / sinϕ)) + C * cosϕ = 0 := by field_simp; ring
  have hR : radius sinϕ cosϕ C (-(C * (cosϕ / sinϕ))) = 0 := by simp only [radius, hg]; simp
  simp only [cap_eq, hR, zero_mul, add_zero, hg, and_self]

theorem cap_at_apex_witness : ∃ sinϕ _cosϕ _sinψ _C : ℝ, 0 < sinϕ :=
  ⟨1 / 2, 4 / 5, 0, 1e7, by norm_num⟩

private theorem softened_eq {C₀ : ℝ} (hC : C₀ ≠ 0) (pT Csoft pert : ℝ) :
    softenedCapStrengths C₀ pT Csoft pert = (Csoft * pert / C₀ * C₀, Csoft * pert / C₀ * pT) := by
  simp only [softenedCapStrengths, softenedTensileStrength, Scalar.isZero_real, hC, decide_false,
    Bool.false_eq_true, ↓reduceIte, Prod.mk.injEq]
  exact ⟨(div_mul_cancel₀ _ hC).symm, mul_comm _ _⟩

/-- "When cohesion softens, `pT` is scaled by the same cohesion ratio to preserve the cap
geometry": whatever cohesion the softening law returns, and with a perturbation of it, all
pressures, stresses and radii of the cap are those of the unsoftened law times the ratio of the
effective to the stored cohesion. -/
theorem softenedCap_similar (sinϕ cosϕ sinψ pT : ℝ) {C₀ Csoft pert : ℝ} (hC : 0 < C₀)
    (hs : 0 ≤ Csoft) (hp : 0 ≤ pert) :
    let S := softenedCapStrengths C₀ pT Csoft pert
    let r := Csoft * pert / C₀
    let cap := tensileCap sinϕ cosϕ sinψ C₀ pT
    let soft := tensileCap sinϕ cosϕ sinψ S.1 S.2
    soft.c = r * cap.c ∧ soft.py = r * cap.py ∧ soft.Ry = r * cap.Ry ∧ soft.pd = r * cap.pd ∧
      soft.τd = r * cap.τd ∧ soft.pq = r * cap.pq ∧ soft.Rf = r * cap.Rf ∧
      soft.pdf = r * cap.pdf ∧ soft.sdf = r * cap.sdf := by
  have hr : 0 ≤ Csoft * pert / C₀ := by positivity
  simp only [softened_eq hC.ne', cap_eq]
  generalize Csoft * pert / C₀ = r at *
  have hR : radius sinϕ cosϕ (r * C₀) (r * pT) = r * radius sinϕ cosϕ C₀ pT := by
    have : max (sinϕ * (r * pT) + r * C₀ * cosϕ) 0 = r * max (sinϕ * pT + C₀ * cosϕ) 0 := by
      rw [mul_max_of_nonneg _ _ hr, mul_zero]; congr 1; ring
    rw [radius, this, radius]; ring
  rw [hR]
  refine ⟨?_, ?_, rfl, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ring

theorem softenedCap_similar_witness :
    ∃ _sinϕ _cosϕ _sinψ _pT C₀ Csoft pert : ℝ, 0 < C₀ ∧ 0 ≤ Csoft ∧ 0 ≤ pert :=
  ⟨1 / 2, 4 / 5, 0, -1e5, 1e7, 5e6, 1, by norm_num, by norm_num, by norm_num⟩

/-- Invariant: softening and perturbing the cohesion keeps the strengths in the range that the
constructor checks, also for a law without cohesion, whose `pT` is not scaled. -/
theorem softenedCap_valid {C₀ Csoft pert : ℝ} (hv : ValidCap sinϕ cosϕ C₀ pT) (hc : 0 ≤ cosϕ)
    (hC : 0 ≤ C₀) (hs : 0 ≤ Csoft) (hp : 0 ≤ pert) :
    let S := softenedCapStrengths C₀ pT Csoft pert
    ValidCap sinϕ cosϕ S.1 S.2 := by
  intro S
  rcases hC.eq_or_lt with rfl | hC
  · have hS : S = (Csoft * pert, pT) := by
      simp [S, softenedCapStrengths, softenedTensileStrength]
    rw [hS]
    refine ⟨hv.1, ?_⟩
    have h := hv.2
    have : 0 ≤ Csoft * pert * cosϕ := by positivity
    simp only [zero_mul, zero_add] at h
    linarith
  · have hr : 0 ≤ Csoft * pert / C₀ := by positivity
    simp only [S, softened_eq hC.ne']
    exact ⟨mul_nonpos_of_nonneg_of_nonpos hr hv.1, by nlinarith [mul_nonneg hr hv.2]⟩

theorem softenedCap_valid_witness :
    ∃ sinϕ cosϕ pT C₀ Csoft pert : ℝ, ValidCap sinϕ cosϕ C₀ pT ∧ 0 ≤ cosϕ ∧ 0 ≤ C₀ ∧
      0 ≤ Csoft ∧ 0 ≤ pert :=
  ⟨3 / 5, 4 / 5, -1e5, 1e7, 5e6, 1, by constructor <;> norm_num, by norm_num, by norm_num,
    by norm_num, by norm_num⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``cap_center, id := "druckerpragercap-center" },
  { thm := ``yieldCap_tangent, id := "druckerpragercap-yield-tangent" },
  { thm := ``flowCap_tangent, id := "druckerpragercap-flow-tangent" },
  { thm := ``cap_order, id := "druckerpragercap-order" },
  { thm := ``modeSwitchPressure, id := "druckerpragercap-switch-pressure" },
  { thm := ``modeSwitch_on_yieldSurface, id := "druckerpragercap-switch-surface" },
  { thm := ``cap_at_apex, id := "druckerpragercap-apex" },
  { thm := ``softenedCap_similar, id := "druckerpragercap-softening-similar" },
  { thm := ``softenedCap_valid, id := "druckerpragercap-softening-valid" }]

end GeoParamsSpec.DruckerPragerCap

end
