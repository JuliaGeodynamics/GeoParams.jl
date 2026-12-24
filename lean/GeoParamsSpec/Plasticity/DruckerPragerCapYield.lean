module

public import GeoParamsSpec.Plasticity.DruckerPrager
public import GeoParamsSpec.Plasticity.DruckerPragerCap
public import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Yield function and flow potential of the Drucker–Prager cap

Specification of `compute_yieldfunction`, `compute_flowpotential`, their derivatives and the plastic
strain rate of `DruckerPragerCap` in `src/Plasticity/DruckerPragerCap.jl`, with the cap geometry of
`GeoParamsSpec.Plasticity.DruckerPragerCap`.

`F` and `Q` each have a shear branch, linear in `P` and `τII`, and a cap, a multiple of the distance
from a center `(p, 0)` minus a constant. The branches meet on the ray from the center along which
the slope of the shear branch is perpendicular to the cap, so value and gradient agree there. This
holds for any slope, so the theorems on continuity and derivatives assume nothing about the
angles, the strengths and the softening laws. They cover dilation angles below zero, and softening
laws that move `pT` below the apex of the shear branch, for which the radius is zero and only the
shear branch is left.

Not covered: the convention at zero stress on the shear branch, where `Q` is a cone and has no
gradient ("zeros are returned by convention"); the center of the cap, likewise; `param_info`.
-/

@[expose] public section

namespace GeoParamsSpec.DruckerPragerCapYield

open Scalar TensorAlgebra DruckerPragerCap

section Generic

variable {α : Type} [Scalar α]

/-- Parameters of a `DruckerPragerCap` that the yield function and the flow potential use: the sines
and the cosine of the friction and dilation angles, cohesion and tensile strength. -/
structure Law (α : Type) where
  sinϕ : α
  cosϕ : α
  sinΨ : α
  C : α
  pT : α

/-- What the softening laws give at the accumulated strain `EII`: `sincosd(softening_ϕ(EII, ϕ))`,
`sind(softening_Ψ(EII, Ψ))` and `softening_C(EII, C)`. -/
structure Softened (α : Type) where
  sinϕ : α
  cosϕ : α
  sinΨ : α
  C : α

/-- The parameters in effect at `EII`. The angles are the stored ones at zero strain. -/
def effective (l : Law α) (s : Softened α) (EII pert : α) : Law α :=
  let S := softenedCapStrengths l.C l.pT s.C pert
  if isZero EII then { sinϕ := l.sinϕ, cosϕ := l.cosϕ, sinΨ := l.sinΨ, C := S.1, pT := S.2 }
  else { sinϕ := s.sinϕ, cosϕ := s.cosϕ, sinΨ := s.sinΨ, C := S.1, pT := S.2 }

/-- `_softened_cap(s, Tc, EII, perturbation_C)` -/
def softenedCap (l : Law α) (s : Softened α) (EII pert : α) : TensileCap α :=
  let e := effective l s EII pert
  tensileCap e.sinϕ e.cosϕ e.sinΨ e.C e.pT

/-- `hypot(x, y)` -/
def hypot (x y : α) : α := sqrt (x * x + y * y)

/-- `ismode2_flowpotential(pq, pd, τd, τII, P)`: the flow potential takes its shear branch. -/
def ismode2Flow (pq pd τd τII P : α) : Bool :=
  le (τd * (pq - P)) (τII * (pq - pd))

/-- `compute_F(k, c, py, a, Ry, pd, τd, τII, P)` -/
def computeF (cap : TensileCap α) (τII P : α) : α :=
  if ismode2Yield cap.py cap.pd cap.τd τII P then τII - cap.k * P - cap.c
  else cap.a * (hypot τII (P - cap.py) - cap.Ry)

/-- `compute_Q(cp, τII, P)` -/
def computeQ (cap : TensileCap α) (τII P : α) : α :=
  if ismode2Flow cap.pq cap.pd cap.τd τII P then
    τII - cap.kq * P - (cap.sdf - cap.kq * cap.pdf)
  else cap.b * (hypot τII (P - cap.pq) - cap.Rf)

/-- `_Aτ_Ap(cp, τII, P)` -/
def AτAp (cap : TensileCap α) (τII P : α) : α × α :=
  if ismode2Flow cap.pq cap.pd cap.τd τII P then (1 / 2, cap.kq)
  else
    let Rq := hypot τII (P - cap.pq)
    if isZero Rq then (0, 0) else (cap.b * τII * Rq⁻¹ / 2, -cap.b * (P - cap.pq) * Rq⁻¹)

/-- `compute_yieldfunction(::DruckerPragerCap; P, τII, Pf, EII, perturbation_C)` -/
def yieldFunction (l : Law α) (s : Softened α) (EII pert P τII Pf : α) : α :=
  computeF (softenedCap l s EII pert) τII (P - Pf)

/-- `compute_flowpotential(::DruckerPragerCap; P, τII, Pf, EII, perturbation_C)` -/
def flowPotential (l : Law α) (s : Softened α) (EII pert P τII Pf : α) : α :=
  computeQ (softenedCap l s EII pert) τII (P - Pf)

/-- `∂Q∂P(::DruckerPragerCap, P; τII, Pf, EII, perturbation_C)` -/
def dQdP (l : Law α) (s : Softened α) (EII pert P τII Pf : α) : α :=
  -(AτAp (softenedCap l s EII pert) τII (P - Pf)).2

/-- `∂Q∂τII(::DruckerPragerCap, τII; P, Pf, EII, perturbation_C)` -/
def dQdτII (l : Law α) (s : Softened α) (EII pert P τII Pf : α) : α :=
  (AτAp (softenedCap l s EII pert) τII (P - Pf)).1

/-- `∂F∂P(::DruckerPragerCap, P; τII, Pf, EII, perturbation_C)` -/
def dFdP (l : Law α) (s : Softened α) (EII pert P τII Pf : α) : α :=
  let cap := softenedCap l s EII pert
  if ismode2Yield cap.py cap.pd cap.τd τII (P - Pf) then -cap.k
  else
    let Ry := hypot τII (P - Pf - cap.py)
    if isZero Ry then 0 else cap.a * (P - Pf - cap.py) * Ry⁻¹

/-- `∂F∂τII(::DruckerPragerCap, τII; P, Pf, EII, perturbation_C)` -/
def dFdτII (l : Law α) (s : Softened α) (EII pert P τII Pf : α) : α :=
  let cap := softenedCap l s EII pert
  if ismode2Yield cap.py cap.pd cap.τd τII (P - Pf) then 1
  else
    let Ry := hypot τII (P - Pf - cap.py)
    if isZero Ry then 0 else cap.a * τII * Ry⁻¹

/-- `_flow_component(p, x, τII; P, Pf, EII, perturbation_C)` -/
def flowComponent (l : Law α) (s : Softened α) (EII pert P Pf x τII : α) : α :=
  if isZero τII then
    let cap := softenedCap l s EII pert
    if ismode2Flow cap.pq cap.pd cap.τd 0 (P - Pf) then 0
    else cap.b / (2 * (cap.pq - (P - Pf))) * x
  else dQdτII l s EII pert P τII Pf * x / τII

/-- `∂Q∂τ(::DruckerPragerCap, τij::NTuple{3}; P, Pf, EII, perturbation_C)` -/
def dQdτ2 (l : Law α) (s : Softened α) (EII pert P Pf xx yy xy : α) : α × α × α :=
  let f x := flowComponent l s EII pert P Pf x (secondInvariantVoigt2 xx yy xy)
  (f xx, f yy, 2 * f xy)

/-- `∂Q∂τ(::DruckerPragerCap, τij::NTuple{6}; P, Pf, EII, perturbation_C)` -/
def dQdτ3 (l : Law α) (s : Softened α) (EII pert P Pf xx yy zz yz xz xy : α) :
    α × α × α × α × α × α :=
  let f x := flowComponent l s EII pert P Pf x (secondInvariantVoigt3 xx yy zz yz xz xy)
  (f xx, f yy, f zz, 2 * f yz, 2 * f xz, 2 * f xy)

/-- `compute_εII(::DruckerPragerCap, λdot, τII, args)` -/
def plasticInvariant (l : Law α) (s : Softened α) (EII pert P Pf lam τII : α) : α :=
  if lt 0 (yieldFunction l s EII pert P τII Pf) then lam * dQdτII l s EII pert P τII Pf else 0

end Generic

/-! ## Theorems over ℝ -/

section Real

/-! ### A linear function continued by a multiple of the distance -/

/-- `τ - k x` right of the ray `x = -k τ`, and left of it the distance from the origin times
`√(1 + k²)`. -/
private noncomputable def cone (k x τ : ℝ) : ℝ :=
  if 0 ≤ τ * k + x then τ - k * x else Real.sqrt (1 + k * k) * Real.sqrt (τ * τ + x * x)

private noncomputable def coneX (k x τ : ℝ) : ℝ :=
  if 0 ≤ τ * k + x then -k else Real.sqrt (1 + k * k) * x * (Real.sqrt (τ * τ + x * x))⁻¹

private noncomputable def coneT (k x τ : ℝ) : ℝ :=
  if 0 ≤ τ * k + x then 1 else Real.sqrt (1 + k * k) * τ * (Real.sqrt (τ * τ + x * x))⁻¹

private theorem slope_pos (k : ℝ) : 0 < Real.sqrt (1 + k * k) :=
  Real.sqrt_pos.2 (by nlinarith [mul_self_nonneg k])

private theorem slope_sq (k : ℝ) : Real.sqrt (1 + k * k) * Real.sqrt (1 + k * k) = 1 + k * k :=
  Real.mul_self_sqrt (by nlinarith [mul_self_nonneg k])

/-- On the ray the distance is `τ √(1 + k²)`. -/
private theorem dist_ray {k x τ : ℝ} (hτ : 0 ≤ τ) (h : τ * k + x = 0) :
    Real.sqrt (τ * τ + x * x) = τ * Real.sqrt (1 + k * k) := by
  have hx : x = -(τ * k) := by linarith
  rw [show τ * τ + x * x = τ * τ * (1 + k * k) by rw [hx]; ring,
    Real.sqrt_mul (mul_self_nonneg τ), Real.sqrt_mul_self hτ]

private theorem cone_ray {k x τ : ℝ} (hτ : 0 ≤ τ) (h : τ * k + x = 0) :
    τ - k * x = Real.sqrt (1 + k * k) * Real.sqrt (τ * τ + x * x) := by
  rw [dist_ray hτ h, mul_left_comm, slope_sq, show x = -(τ * k) by linarith]; ring

private theorem cone_continuousOn (k : ℝ) :
    ContinuousOn (fun p : ℝ × ℝ => cone k p.1 p.2) {p | 0 ≤ p.2} := by
  unfold cone
  refine ContinuousOn.if ?_ ?_ ?_
  · rintro ⟨x, τ⟩ ⟨hτ, hf⟩
    have h0 : (0 : ℝ) = τ * k + x :=
      frontier_le_subset_eq (f := fun _ : ℝ × ℝ => (0 : ℝ)) (g := fun p => p.2 * k + p.1)
        (by fun_prop) (by fun_prop) hf
    exact cone_ray hτ h0.symm
  · fun_prop
  · fun_prop

/-- Two functions that agree in value and derivative at `x` can be glued along any condition. -/
private theorem hasDerivAt_ite {p : ℝ → Prop} [DecidablePred p] {f g : ℝ → ℝ} {d x : ℝ}
    (hf : HasDerivAt f d x) (hg : HasDerivAt g d x) (h : f x = g x) :
    HasDerivAt (fun y => if p y then f y else g y) d x := by
  rw [← hasDerivWithinAt_univ, ← Set.union_compl_self {y | p y}]
  refine HasDerivWithinAt.union ?_ ?_
  · refine hf.hasDerivWithinAt.congr (fun y hy => ite_eq_left hy) ?_
    split_ifs
    exacts [rfl, h.symm]
  · refine hg.hasDerivWithinAt.congr (fun y hy => ite_eq_right hy) ?_
    split_ifs
    exacts [h, rfl]

private theorem sq_pos_of {x τ : ℝ} (h : τ ≠ 0 ∨ x ≠ 0) : 0 < τ * τ + x * x := by
  rcases h with h | h
  · have := mul_self_pos.2 h; nlinarith [mul_self_nonneg x]
  · have := mul_self_pos.2 h; nlinarith [mul_self_nonneg τ]

private theorem hasDerivAt_dist (c τ : ℝ) {x : ℝ} (h : 0 < τ * τ + x * x) :
    HasDerivAt (fun y => c * Real.sqrt (τ * τ + y * y)) (c * x * (Real.sqrt (τ * τ + x * x))⁻¹)
      x := by
  have h1 : HasDerivAt (fun y => τ * τ + y * y) (x + x) x := by
    have := ((hasDerivAt_id' x).mul (hasDerivAt_id' x)).const_add (τ * τ)
    convert this using 1; ring
  convert (h1.sqrt h.ne').const_mul c using 1
  have := (Real.sqrt_pos.2 h).ne'
  field_simp
  ring

/-- Away from the origin, with `τ ≥ 0`, the partial derivatives of `cone` are `coneX` and
`coneT`. -/
private theorem cone_hasDerivAt {k x τ : ℝ} (hτ : 0 ≤ τ) (h : τ ≠ 0 ∨ x ≠ 0) :
    HasDerivAt (fun y => cone k y τ) (coneX k x τ) x ∧
      HasDerivAt (fun t => cone k x t) (coneT k x τ) τ := by
  have hr := sq_pos_of h
  have lx : HasDerivAt (fun y => τ - k * y) (-k) x := by
    simpa using ((hasDerivAt_id' x).const_mul k).const_sub τ
  have lt : HasDerivAt (fun t => t - k * x) 1 τ := (hasDerivAt_id' τ).sub_const _
  have cx := hasDerivAt_dist (Real.sqrt (1 + k * k)) τ hr
  have ct : HasDerivAt (fun t => Real.sqrt (1 + k * k) * Real.sqrt (t * t + x * x))
      (Real.sqrt (1 + k * k) * τ * (Real.sqrt (τ * τ + x * x))⁻¹) τ := by
    have := hasDerivAt_dist (Real.sqrt (1 + k * k)) x (x := τ) (by linarith)
    simpa only [add_comm (x * x)] using this
  unfold cone coneX coneT
  by_cases h0 : τ * k + x = 0
  · have hτ0 : τ ≠ 0 := by
      rintro rfl
      rcases h with h | h
      exacts [h rfl, h (by linarith)]
    have ha := (slope_pos k).ne'
    have ex : Real.sqrt (1 + k * k) * x * (Real.sqrt (τ * τ + x * x))⁻¹ = -k := by
      rw [dist_ray hτ h0, show x = -(τ * k) by linarith]; field_simp
    have et : Real.sqrt (1 + k * k) * τ * (Real.sqrt (τ * τ + x * x))⁻¹ = 1 := by
      rw [dist_ray hτ h0]; field_simp
    rw [ex] at cx; rw [et] at ct
    simp only [h0, le_refl, ite_true]
    exact ⟨hasDerivAt_ite lx cx (cone_ray hτ h0), hasDerivAt_ite lt ct (cone_ray hτ h0)⟩
  · have nx : ContinuousAt (fun y => τ * k + y) x := by fun_prop
    have nt : ContinuousAt (fun t => t * k + x) τ := by fun_prop
    rcases lt_or_gt_of_ne h0 with hn | hp
    · simp only [not_le.2 hn, ite_false]
      exact ⟨cx.congr_of_eventuallyEq <| (nx.eventually_lt_const hn).mono fun y hy =>
          ite_eq_right (not_le.2 hy),
        ct.congr_of_eventuallyEq <| (nt.eventually_lt_const hn).mono fun y hy =>
          ite_eq_right (not_le.2 hy)⟩
    · simp only [hp.le, ite_true]
      exact ⟨lx.congr_of_eventuallyEq <| (nx.eventually_const_lt hp).mono fun y hy =>
          ite_eq_left hy.le,
        lt.congr_of_eventuallyEq <| (nt.eventually_const_lt hp).mono fun y hy => ite_eq_left hy.le⟩

/-! ### The branches of `F` and `Q` in terms of the geometry -/

/-- Relations of the cap parameters that hold for all arguments. -/
private theorem cap_facts (sinϕ cosϕ sinψ C pT : ℝ) :
    let cap := tensileCap sinϕ cosϕ sinψ C pT
    (cap.k = sinϕ ∧ cap.kq = sinψ ∧ cap.c = C * cosϕ) ∧
    cap.a = Real.sqrt (1 + cap.k * cap.k) ∧ cap.b = Real.sqrt (1 + cap.kq * cap.kq) ∧
    cap.py - cap.pd = cap.k * cap.τd ∧ cap.pq - cap.pd = cap.kq * cap.τd ∧ 0 ≤ cap.τd ∧
    0 ≤ cap.Ry ∧ cap.py = pT + cap.Ry ∧ (0 < cap.τd → cap.k * cap.py + cap.c = cap.a * cap.Ry) ∧
    cap.sdf - cap.kq * cap.pdf = cap.b * cap.Rf - cap.kq * cap.pq ∧
    (0 < cap.τd ↔ 0 < C * cosϕ + pT * sinϕ) := by
  have ha := slope_pos sinϕ
  have ha2 := slope_sq sinϕ
  have hb := slope_pos sinψ
  have hb2 := slope_sq sinψ
  have hs : 0 < 1 - sinϕ * (Real.sqrt (1 + sinϕ * sinϕ))⁻¹ := by
    have : sinϕ < Real.sqrt (1 + sinϕ * sinϕ) := by
      apply Real.lt_sqrt_of_sq_lt; nlinarith
    rw [sub_pos, ← div_eq_mul_inv, div_lt_one ha]; exact this
  simp only [tensileCap, Scalar.sqrt_real, Scalar.lt_real, decide_eq_true_eq]
  generalize Real.sqrt (1 + sinϕ * sinϕ) = a at *
  generalize Real.sqrt (1 + sinψ * sinψ) = b at *
  generalize hg : sinϕ * pT + C * cosϕ = g
  have hg0 : 0 ≤ (if g < 0 then 0 else g) := by split_ifs with h; exacts [le_rfl, not_lt.1 h]
  have hflow (p Rf : ℝ) :
      Rf * b⁻¹ - sinψ * (p - sinψ * (Rf * b⁻¹)) = b * Rf - sinψ * p := by
    linear_combination -(Rf * b⁻¹) * hb2 + Rf * b * mul_inv_cancel₀ hb.ne'
  have hinv : 0 < (1 - sinϕ * a⁻¹)⁻¹ := inv_pos.2 hs
  have hai : 0 < a⁻¹ := inv_pos.2 ha
  have hR : 0 ≤ (if g < 0 then 0 else g) * a⁻¹ * (1 - sinϕ * a⁻¹)⁻¹ := by positivity
  have hτd : 0 < (if g < 0 then 0 else g) * a⁻¹ * (1 - sinϕ * a⁻¹)⁻¹ * a⁻¹ ↔ 0 < g := by
    constructor
    · intro h
      by_contra hn
      have : (if g < 0 then 0 else g) = 0 := by
        split_ifs with h1; exacts [rfl, le_antisymm (not_lt.1 hn) (not_lt.1 h1)]
      simp [this] at h
    · intro h
      rw [ite_eq_right (not_lt.2 h.le)]; positivity
  refine ⟨⟨trivial, trivial, trivial⟩, trivial, trivial, by ring, by ring, by positivity, hR,
    trivial, ?_, ?_, ?_⟩
  · intro h
    have hg1 := hτd.1 h
    rw [ite_eq_right (not_lt.2 hg1.le)]
    have hd : a - sinϕ ≠ 0 := by
      intro h0
      have : a = sinϕ := by linarith
      rw [← this, mul_inv_cancel₀ ha.ne'] at hs; linarith
    have e : (1 - sinϕ * a⁻¹)⁻¹ = a / (a - sinϕ) := by
      rw [inv_eq_one_div, div_eq_div_iff hs.ne' hd]; field_simp
    rw [e]
    have hc : C * cosϕ = g - sinϕ * pT := by linarith
    rw [hc]; field_simp; ring
  · exact hflow _ _
  · rw [hτd]
    constructor <;> intro h <;> linarith

variable (l : Law ℝ) (s : Softened ℝ) (EII pert : ℝ)

/-- The yield function without a cap, or in terms of `cone`. -/
private theorem computeF_cases (cap : TensileCap ℝ) (ha : cap.a = Real.sqrt (1 + cap.k * cap.k))
    (hd : cap.py - cap.pd = cap.k * cap.τd) (h0 : 0 ≤ cap.τd)
    (hc : 0 < cap.τd → cap.k * cap.py + cap.c = cap.a * cap.Ry) :
    (∀ τII P, ismode2Yield cap.py cap.pd cap.τd τII P = true ↔
        cap.τd = 0 ∨ 0 ≤ τII * cap.k + (P - cap.py)) ∧
      (0 < cap.τd →
        ∀ τII P, computeF cap τII P = cone cap.k (P - cap.py) τII - cap.a * cap.Ry) := by
  have hm (τII P : ℝ) : ismode2Yield cap.py cap.pd cap.τd τII P = true ↔
      cap.τd = 0 ∨ 0 ≤ τII * cap.k + (P - cap.py) := by
    simp only [ismode2Yield, Scalar.le_real, decide_eq_true_eq, hd]
    rcases h0.eq_or_lt with h | h
    · simp [← h]
    · rw [show τII * (cap.k * cap.τd) = cap.τd * (τII * cap.k) by ring, mul_le_mul_iff_right₀ h]
      simp only [h.ne', false_or]
      constructor <;> intro _ <;> linarith
  refine ⟨hm, fun h τII P => ?_⟩
  have := hc h
  simp only [computeF, hm, h.ne', false_or, cone, hypot, Scalar.sqrt_real, ← ha]
  split_ifs
  · linarith
  · ring

private theorem computeQ_cases (cap : TensileCap ℝ) (hb : cap.b = Real.sqrt (1 + cap.kq * cap.kq))
    (hd : cap.pq - cap.pd = cap.kq * cap.τd) (h0 : 0 ≤ cap.τd)
    (hc : cap.sdf - cap.kq * cap.pdf = cap.b * cap.Rf - cap.kq * cap.pq) :
    (∀ τII P, ismode2Flow cap.pq cap.pd cap.τd τII P = true ↔
        cap.τd = 0 ∨ 0 ≤ τII * cap.kq + (P - cap.pq)) ∧
      (0 < cap.τd →
        ∀ τII P, computeQ cap τII P = cone cap.kq (P - cap.pq) τII - cap.b * cap.Rf) := by
  have hm (τII P : ℝ) : ismode2Flow cap.pq cap.pd cap.τd τII P = true ↔
      cap.τd = 0 ∨ 0 ≤ τII * cap.kq + (P - cap.pq) := by
    simp only [ismode2Flow, Scalar.le_real, decide_eq_true_eq, hd]
    rcases h0.eq_or_lt with h | h
    · simp [← h]
    · rw [show τII * (cap.kq * cap.τd) = cap.τd * (τII * cap.kq) by ring, mul_le_mul_iff_right₀ h]
      simp only [h.ne', false_or]
      constructor <;> intro _ <;> linarith
  refine ⟨hm, fun h τII P => ?_⟩
  simp only [computeQ, hm, h.ne', false_or, cone, hypot, Scalar.sqrt_real, ← hb]
  split_ifs
  · linarith
  · ring

private theorem F_cases (cap : TensileCap ℝ) (hcap : cap = softenedCap l s EII pert) :
    (∀ τII P, ismode2Yield cap.py cap.pd cap.τd τII P = true ↔
        cap.τd = 0 ∨ 0 ≤ τII * cap.k + (P - cap.py)) ∧
      (0 < cap.τd → ∀ τII P, computeF cap τII P = cone cap.k (P - cap.py) τII - cap.a * cap.Ry) ∧
      cap.a = Real.sqrt (1 + cap.k * cap.k) ∧ 0 ≤ cap.τd := by
  subst hcap
  obtain ⟨-, ha, -, hd, -, h0, -, -, hc, -⟩ := cap_facts (effective l s EII pert).sinϕ
    (effective l s EII pert).cosϕ (effective l s EII pert).sinΨ (effective l s EII pert).C
    (effective l s EII pert).pT
  have h := computeF_cases _ ha hd h0 hc
  exact ⟨h.1, h.2, ha, h0⟩

private theorem Q_cases (cap : TensileCap ℝ) (hcap : cap = softenedCap l s EII pert) :
    (∀ τII P, ismode2Flow cap.pq cap.pd cap.τd τII P = true ↔
        cap.τd = 0 ∨ 0 ≤ τII * cap.kq + (P - cap.pq)) ∧
      (0 < cap.τd → ∀ τII P, computeQ cap τII P = cone cap.kq (P - cap.pq) τII - cap.b * cap.Rf) ∧
      cap.b = Real.sqrt (1 + cap.kq * cap.kq) ∧ 0 ≤ cap.τd := by
  subst hcap
  obtain ⟨-, -, hb, -, hd, h0, -, -, -, hc, -⟩ := cap_facts (effective l s EII pert).sinϕ
    (effective l s EII pert).cosϕ (effective l s EII pert).sinΨ (effective l s EII pert).C
    (effective l s EII pert).pT
  have h := computeQ_cases _ hb hd h0 hc
  exact ⟨h.1, h.2, hb, h0⟩

/-! ### Continuity -/

/-- The two branches of the yield function, "F = τII - k P - c or a (√(τII² + (P - py)²) - Ry)",
meet wherever the test "τII (py - pd) ≥ τd (py - P)" changes, not only on the yield surface: `F` is
continuous in pressure and stress together, for `τII ≥ 0`, which is a square root. This holds for
every angle and strength and whatever the softening laws return. -/
theorem yieldFunction_continuous (Pf : ℝ) :
    ContinuousOn (fun p : ℝ × ℝ => yieldFunction l s EII pert p.1 p.2 Pf) {p | 0 ≤ p.2} := by
  obtain ⟨hm, hF, -, h0⟩ := F_cases l s EII pert _ rfl
  simp only [yieldFunction]
  rcases h0.eq_or_lt with h | h
  · simp only [computeF, (hm _ _).2 (Or.inl h.symm), ite_true]; fun_prop
  · simp only [hF h]
    refine ContinuousOn.sub ?_ continuousOn_const
    exact (cone_continuousOn _).comp
      (f := fun p : ℝ × ℝ => (p.1 - Pf - (softenedCap l s EII pert).py, p.2)) (by fun_prop)
      fun p hp => hp

/-- "The branches of `Q` join smoothly on the ray from (pq, 0) through (pd, τd), for a dilation
angle of either sign": the flow potential is continuous in pressure and stress together, for `τII
≥ 0`. No sign of `sin Ψ` is assumed. -/
theorem flowPotential_continuous (Pf : ℝ) :
    ContinuousOn (fun p : ℝ × ℝ => flowPotential l s EII pert p.1 p.2 Pf) {p | 0 ≤ p.2} := by
  obtain ⟨hm, hQ, -, h0⟩ := Q_cases l s EII pert _ rfl
  simp only [flowPotential]
  rcases h0.eq_or_lt with h | h
  · simp only [computeQ, (hm _ _).2 (Or.inl h.symm), ite_true]; fun_prop
  · simp only [hQ h]
    refine ContinuousOn.sub ?_ continuousOn_const
    exact (cone_continuousOn _).comp
      (f := fun p : ℝ × ℝ => (p.1 - Pf - (softenedCap l s EII pert).pq, p.2)) (by fun_prop)
      fun p hp => hp

/-! ### Derivatives -/

private theorem shear_hasDerivAt (k c Pf P τII : ℝ) :
    HasDerivAt (fun p => τII - k * (p - Pf) - c) (-k) P ∧
      HasDerivAt (fun t => t - k * (P - Pf) - c) 1 τII := by
  constructor
  · simpa using ((((hasDerivAt_id' P).sub_const Pf).const_mul k).const_sub τII).sub_const c
  · exact ((hasDerivAt_id' τII).sub_const _).sub_const _

private theorem cone_shift {k p₀ e Pf P τII : ℝ} (hτ : 0 ≤ τII) (h : τII ≠ 0 ∨ P - Pf ≠ p₀) :
    HasDerivAt (fun p => cone k (p - Pf - p₀) τII - e) (coneX k (P - Pf - p₀) τII) P ∧
      HasDerivAt (fun t => cone k (P - Pf - p₀) t - e) (coneT k (P - Pf - p₀) τII) τII := by
  obtain ⟨hx, ht⟩ := cone_hasDerivAt (k := k) hτ (h.imp_right fun h => sub_ne_zero.2 h)
  refine ⟨?_, ht.sub_const e⟩
  have hs : HasDerivAt (fun p => p - Pf - p₀) 1 P := ((hasDerivAt_id' P).sub_const _).sub_const _
  simpa [Function.comp_def] using (HasDerivAt.comp P hx hs).sub_const e

private theorem ne_zero_of_cap {k x τ : ℝ} (h : ¬ 0 ≤ τ * k + x) :
    Real.sqrt (τ * τ + x * x) ≠ 0 := by
  refine (Real.sqrt_pos.2 (sq_pos_of ?_)).ne'
  by_contra hc
  rw [not_or, not_not, not_not] at hc
  simp [hc.1, hc.2] at h

/-- "Returns the derivative of the yield function `F` with respect to pressure" and "to the second
invariant of the deviatoric stress": `∂F∂P` and `∂F∂τII` are the derivatives of `F` everywhere,
across the switch of the branches included, except at the center `(py, 0)` of the cap, the apex of a
cone. `τII ≥ 0` is a square root. -/
theorem yieldFunction_hasDerivAt {P τII Pf : ℝ} (hτ : 0 ≤ τII)
    (h : τII ≠ 0 ∨ P - Pf ≠ (softenedCap l s EII pert).py) :
    HasDerivAt (fun p => yieldFunction l s EII pert p τII Pf) (dFdP l s EII pert P τII Pf) P ∧
      HasDerivAt (fun t => yieldFunction l s EII pert P t Pf)
        (dFdτII l s EII pert P τII Pf) τII := by
  obtain ⟨hm, hF, ha, h0⟩ := F_cases l s EII pert _ rfl
  simp only [yieldFunction, dFdP, dFdτII]
  generalize softenedCap l s EII pert = cap at *
  rcases h0.eq_or_lt with h1 | h1
  · simp only [computeF, (hm _ _).2 (Or.inl h1.symm), ite_true]
    exact shear_hasDerivAt _ _ _ _ _
  · have := cone_shift (k := cap.k) (e := cap.a * cap.Ry) hτ h
    simp only [hF h1, hm, h1.ne', false_or]
    convert this using 2 <;>
    · simp only [coneX, coneT, hypot, Scalar.sqrt_real, Scalar.isZero_real, decide_eq_true_eq, ← ha]
      split_ifs with h2 h3
      · rfl
      · exact absurd h3 (ne_zero_of_cap h2)
      · rfl

theorem yieldFunction_hasDerivAt_witness :
    ∃ (l : Law ℝ) (s : Softened ℝ) (EII pert P τII Pf : ℝ),
      0 ≤ τII ∧ (τII ≠ 0 ∨ P - Pf ≠ (softenedCap l s EII pert).py) :=
  ⟨⟨3 / 5, 4 / 5, 0, 1e7, -1e5⟩, ⟨3 / 5, 4 / 5, 0, 1e7⟩, 0, 1, 0, 1, 0, by norm_num, by norm_num⟩

/-- "Returns the derivative of the plastic flow potential `Q` with respect to pressure" and "half
the derivative of the plastic flow potential `Q` with respect to the second invariant of the
deviatoric stress": `∂Q∂P` and twice `∂Q∂τII` are the derivatives of `Q` everywhere, across the
switch of the branches included and for a dilation angle of either sign, except at the center
`(pq, 0)` of the cap. -/
theorem flowPotential_hasDerivAt {P τII Pf : ℝ} (hτ : 0 ≤ τII)
    (h : τII ≠ 0 ∨ P - Pf ≠ (softenedCap l s EII pert).pq) :
    HasDerivAt (fun p => flowPotential l s EII pert p τII Pf) (dQdP l s EII pert P τII Pf) P ∧
      HasDerivAt (fun t => flowPotential l s EII pert P t Pf)
        (2 * dQdτII l s EII pert P τII Pf) τII := by
  obtain ⟨hm, hQ, hb, h0⟩ := Q_cases l s EII pert _ rfl
  simp only [flowPotential, dQdP, dQdτII, AτAp]
  generalize softenedCap l s EII pert = cap at *
  rcases h0.eq_or_lt with h1 | h1
  · simp only [computeQ, (hm _ _).2 (Or.inl h1.symm), ite_true]
    have := shear_hasDerivAt cap.kq (cap.sdf - cap.kq * cap.pdf) Pf P τII
    exact ⟨this.1, by convert this.2 using 1; norm_num⟩
  · have := cone_shift (k := cap.kq) (e := cap.b * cap.Rf) hτ h
    simp only [hQ h1, hm, h1.ne', false_or]
    convert this using 2 <;>
    · simp only [coneX, coneT, hypot, Scalar.sqrt_real, Scalar.isZero_real, decide_eq_true_eq, ← hb]
      split_ifs with h2 h3
      · norm_num
      · exact absurd h3 (ne_zero_of_cap h2)
      · ring

theorem flowPotential_hasDerivAt_witness :
    ∃ (l : Law ℝ) (s : Softened ℝ) (EII pert P τII Pf : ℝ),
      0 ≤ τII ∧ (τII ≠ 0 ∨ P - Pf ≠ (softenedCap l s EII pert).pq) :=
  ⟨⟨3 / 5, 4 / 5, 0, 1e7, -1e5⟩, ⟨3 / 5, 4 / 5, 0, 1e7⟩, 0, 1, 0, 1, 0, by norm_num, by norm_num⟩

/-- A function with derivative zero at zero, composed with one that is at most proportional. -/
private theorem hasDerivAt_comp_abs {f : ℝ → ℝ} (hf : HasDerivAt f 0 0) {u : ℝ → ℝ} {c : ℝ}
    (hu : ∀ x, u x = c * |x|) : HasDerivAt (fun x => f (u x)) 0 0 := by
  have hu0 : u 0 = 0 := by simp [hu]
  rw [hasDerivAt_iff_isLittleO_nhds_zero] at hf ⊢
  simp only [zero_add, smul_zero, sub_zero, hu0] at hf ⊢
  have ht : Filter.Tendsto u (nhds 0) (nhds 0) := by
    have : Continuous u := by rw [show u = fun x => c * |x| from funext hu]; fun_prop
    simpa [hu0] using this.tendsto 0
  refine (hf.comp_tendsto ht).trans_isBigO ?_
  refine Asymptotics.IsBigO.of_bound |c| (Filter.Eventually.of_forall fun x => ?_)
  simp [hu]

/-- "Returns the gradient of the plastic flow potential `Q` with respect to the deviatoric stress
tensor `τij`": the 3D `∂Q∂τ` is the gradient of `Q` in the six independent Voigt components, so
that its shear entries are engineering strain rates. Zero stress is excluded on the shear branch
only: "on the tensile cap `Q` is smooth at zero stress and zero is its gradient". -/
theorem dQdτ3_hasDerivAt {P Pf xx yy zz yz xz xy : ℝ}
    (h : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0 ∨
      ismode2Flow (softenedCap l s EII pert).pq (softenedCap l s EII pert).pd
        (softenedCap l s EII pert).τd 0 (P - Pf) = false) :
    let Q := fun xx yy zz yz xz xy =>
      flowPotential l s EII pert P (secondInvariantVoigt3 xx yy zz yz xz xy) Pf
    let g := dQdτ3 l s EII pert P Pf xx yy zz yz xz xy
    HasDerivAt (fun x => Q x yy zz yz xz xy) g.1 xx ∧
    HasDerivAt (fun y => Q xx y zz yz xz xy) g.2.1 yy ∧
    HasDerivAt (fun z => Q xx yy z yz xz xy) g.2.2.1 zz ∧
    HasDerivAt (fun v => Q xx yy zz v xz xy) g.2.2.2.1 yz ∧
    HasDerivAt (fun v => Q xx yy zz yz v xy) g.2.2.2.2.1 xz ∧
    HasDerivAt (fun v => Q xx yy zz yz xz v) g.2.2.2.2.2 xy := by
  intro Q g
  by_cases h0 : secondInvariantVoigt3 xx yy zz yz xz xy = 0
  · have hc := h.resolve_left (not_not.2 h0)
    obtain ⟨hm, -, -, -⟩ := Q_cases l s EII pert _ rfl
    have hne : P - Pf ≠ (softenedCap l s EII pert).pq := by
      intro he
      have := (hm 0 (P - Pf)).2 (Or.inr (by rw [he]; simp))
      rw [hc] at this; exact absurd this (by simp)
    have hd := (flowPotential_hasDerivAt l s EII pert (P := P) (Pf := Pf) le_rfl (Or.inr hne)).2
    have hz : 2 * dQdτII l s EII pert P 0 Pf = 0 := by
      simp only [dQdτII, AτAp, hc, Bool.false_eq_true, ite_false]
      split_ifs <;> simp
    rw [hz] at hd
    have hv : xx = 0 ∧ yy = 0 ∧ zz = 0 ∧ yz = 0 ∧ xz = 0 ∧ xy = 0 := by
      rw [secondInvariantVoigt3_eq] at h0
      exact (secondInvariant3_eq_zero ..).1 h0
    obtain ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ := hv
    have hg : g = (0, 0, 0, 0, 0, 0) := by
      simp [g, dQdτ3, flowComponent, h0]
    rw [hg]
    have hh : ∀ x : ℝ, Real.sqrt (x * x / 2) = Real.sqrt (1 / 2) * |x| := fun x => by
      rw [show x * x / 2 = 1 / 2 * (x * x) by ring, Real.sqrt_mul (by norm_num),
        Real.sqrt_mul_self_eq_abs]
    have hh1 : ∀ x : ℝ, Real.sqrt (x * x) = 1 * |x| := fun x => by
      rw [Real.sqrt_mul_self_eq_abs, one_mul]
    have diag {u : ℝ → ℝ} := hasDerivAt_comp_abs hd (u := u) (c := Real.sqrt (1 / 2))
    have shear {u : ℝ → ℝ} := hasDerivAt_comp_abs hd (u := u) (c := 1)
    refine ⟨diag fun x => ?_, diag fun x => ?_, diag fun x => ?_, shear fun x => ?_,
      shear fun x => ?_, shear fun x => ?_⟩
    · exact .trans (by simp [secondInvariantVoigt3_eq, secondInvariant3]) (hh x)
    · exact .trans (by simp [secondInvariantVoigt3_eq, secondInvariant3]) (hh x)
    · exact .trans (by simp [secondInvariantVoigt3_eq, secondInvariant3]) (hh x)
    · exact .trans (by simp [secondInvariantVoigt3_eq, secondInvariant3]) (hh1 x)
    · exact .trans (by simp [secondInvariantVoigt3_eq, secondInvariant3]) (hh1 x)
    · exact .trans (by simp [secondInvariantVoigt3_eq, secondInvariant3]) (hh1 x)
  · have hpos : 0 ≤ secondInvariantVoigt3 xx yy zz yz xz xy := Real.sqrt_nonneg _
    have hd := (flowPotential_hasDerivAt l s EII pert (P := P) (Pf := Pf) hpos (Or.inl h0)).2
    obtain ⟨d1, d2, d3, d4, d5, d6⟩ := DruckerPrager.dQdτ3_hasDerivAt h0
    simp only [g, dQdτ3, flowComponent, Scalar.isZero_real, h0, decide_false, Bool.false_eq_true,
      ite_false]
    simp only [DruckerPrager.dQdτ3, DruckerPrager.divideByInvariant, Scalar.isZero_real, h0,
      decide_false, Bool.false_eq_true, ite_false] at d1 d2 d3 d4 d5 d6
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · refine (HasDerivAt.comp xx hd d1).congr_deriv ?_; ring
    · refine (HasDerivAt.comp yy hd d2).congr_deriv ?_; ring
    · refine (HasDerivAt.comp zz hd d3).congr_deriv ?_; ring
    · refine (HasDerivAt.comp yz hd d4).congr_deriv ?_; ring
    · refine (HasDerivAt.comp xz hd d5).congr_deriv ?_; ring
    · refine (HasDerivAt.comp xy hd d6).congr_deriv ?_; ring

theorem dQdτ3_hasDerivAt_witness :
    ∃ (l : Law ℝ) (s : Softened ℝ) (EII pert P Pf xx yy zz yz xz xy : ℝ),
      secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0 ∨
      ismode2Flow (softenedCap l s EII pert).pq (softenedCap l s EII pert).pd
        (softenedCap l s EII pert).τd 0 (P - Pf) = false :=
  ⟨⟨3 / 5, 4 / 5, 0, 1e7, -1e5⟩, ⟨3 / 5, 4 / 5, 0, 1e7⟩, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, Or.inl <| by
    rw [secondInvariantVoigt3_eq, Ne, secondInvariant3_eq_zero]; norm_num⟩

/-- Invariant: the 2D `∂Q∂τ` is the 3D one under plane strain (`zz = -xx - yy`, `yz = xz = 0`),
restricted to `(xx, yy, xy)`, zero stress included. -/
theorem dQdτ2_eq_planar (P Pf xx yy xy : ℝ) :
    let g := dQdτ3 l s EII pert P Pf xx yy (-xx - yy) 0 0 xy
    dQdτ2 l s EII pert P Pf xx yy xy = (g.1, g.2.1, g.2.2.2.2.2) := by
  have : secondInvariantVoigt3 xx yy (-xx - yy) 0 0 xy = secondInvariantVoigt2 xx yy xy := by
    rw [secondInvariantVoigt3_eq, secondInvariantVoigt2_eq, secondInvariant2_eq_planar]
  simp only [dQdτ3, dQdτ2, this]

/-! ### Plastic strain rate, tensile strength and the apex -/

/-- "Returns the invariant λ̇ Aτ of the deviatoric plastic strain rate for a given `λdot` [...] or
zero unless the yield function is positive": above yield `compute_εII` is the second invariant of
the tensor `λ̇ ∂Q/∂τ`, whose shear components are half the engineering ones of `∂Q∂τ`. `λ̇ ≥ 0` in
plastic flow. Zero stress is excluded: there `∂Q∂τ` is zero by convention on the shear branch. -/
theorem plasticInvariant_eq {P Pf xx yy zz yz xz xy lam : ℝ} (hl : 0 ≤ lam)
    (hτ : secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0)
    (hF : 0 < yieldFunction l s EII pert P (secondInvariantVoigt3 xx yy zz yz xz xy) Pf) :
    let g := dQdτ3 l s EII pert P Pf xx yy zz yz xz xy
    plasticInvariant l s EII pert P Pf lam (secondInvariantVoigt3 xx yy zz yz xz xy) =
      secondInvariantVoigt3 (lam * g.1) (lam * g.2.1) (lam * g.2.2.1) (lam * g.2.2.2.1 / 2)
        (lam * g.2.2.2.2.1 / 2) (lam * g.2.2.2.2.2 / 2) := by
  have hpos : 0 ≤ secondInvariantVoigt3 xx yy zz yz xz xy := Real.sqrt_nonneg _
  have hA : 0 ≤ dQdτII l s EII pert P (secondInvariantVoigt3 xx yy zz yz xz xy) Pf := by
    obtain ⟨-, -, hb, -⟩ := Q_cases l s EII pert _ rfl
    have hb0 : 0 ≤ (softenedCap l s EII pert).b := hb ▸ Real.sqrt_nonneg _
    simp only [dQdτII, AτAp, hypot, Scalar.sqrt_real, Scalar.isZero_real, decide_eq_true_eq]
    split_ifs
    · norm_num
    · exact le_rfl
    · positivity
  have hsq : secondInvariantVoigt3 xx yy zz yz xz xy * secondInvariantVoigt3 xx yy zz yz xz xy =
      (xx * xx + yy * yy + zz * zz) / 2 + xy * xy + yz * yz + xz * xz := by
    rw [secondInvariantVoigt3_eq]
    refine Real.mul_self_sqrt ?_
    nlinarith [mul_self_nonneg xx, mul_self_nonneg yy, mul_self_nonneg zz, mul_self_nonneg xy,
      mul_self_nonneg yz, mul_self_nonneg xz]
  simp only [plasticInvariant, Scalar.lt_real, hF, decide_true, ite_true, dQdτ3, flowComponent,
    Scalar.isZero_real, hτ, decide_false, Bool.false_eq_true, ite_false]
  generalize dQdτII l s EII pert P (secondInvariantVoigt3 xx yy zz yz xz xy) Pf = A at *
  generalize secondInvariantVoigt3 xx yy zz yz xz xy = I at *
  rw [secondInvariantVoigt3_eq]
  change _ = Real.sqrt _
  rw [eq_comm, ← Real.sqrt_mul_self (mul_nonneg hl hA)]
  congr 1
  field_simp
  linear_combination -2 * (lam * A) ^ 2 * hsq

theorem plasticInvariant_eq_witness :
    ∃ (l : Law ℝ) (s : Softened ℝ) (EII pert P Pf xx yy zz yz xz xy lam : ℝ), 0 ≤ lam ∧
      secondInvariantVoigt3 xx yy zz yz xz xy ≠ 0 ∧
      0 < yieldFunction l s EII pert P (secondInvariantVoigt3 xx yy zz yz xz xy) Pf := by
  have h : secondInvariantVoigt3 (0 : ℝ) 0 0 0 0 1 = 1 := by
    rw [secondInvariantVoigt3_eq]; simp [secondInvariant3]
  refine ⟨⟨0, 1, 0, 0, 0⟩, ⟨0, 1, 0, 0⟩, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, zero_le_one, ?_, ?_⟩
  · rw [h]; exact one_ne_zero
  · rw [h]
    simp [yieldFunction, softenedCap, effective, softenedCapStrengths, softenedTensileStrength,
      tensileCap, computeF, ismode2Yield]

/-- "`pT`: The tensile strength": without shear stress the yield function is zero at the effective
pressure `pT` in effect, and at a lower one it is positive for every shear stress. The constructor
requires `ϕ ≥ 0` and `C cos ϕ + pT sin ϕ ≥ 0`, also at the angles of the softening laws of
GeoParams, and the softening of `C` keeps the latter. Here `pT` lies above the apex; at the apex,
see `yieldFunction_apex`. -/
theorem yieldFunction_tensile (hϕ : 0 ≤ (effective l s EII pert).sinϕ)
    (h : 0 < (effective l s EII pert).C * (effective l s EII pert).cosϕ +
      (effective l s EII pert).pT * (effective l s EII pert).sinϕ) (Pf : ℝ) :
    yieldFunction l s EII pert ((effective l s EII pert).pT + Pf) 0 Pf = 0 ∧
      ∀ P τII, 0 ≤ τII → P - Pf < (effective l s EII pert).pT →
        0 < yieldFunction l s EII pert P τII Pf := by
  obtain ⟨hm, hF, ha, -⟩ := F_cases l s EII pert _ rfl
  obtain ⟨⟨hk, -, -⟩, -, -, -, -, -, hR, hpy, hc, -, hpos⟩ := cap_facts
    (effective l s EII pert).sinϕ (effective l s EII pert).cosϕ (effective l s EII pert).sinΨ
    (effective l s EII pert).C (effective l s EII pert).pT
  have h1 := hpos.2 h
  change 0 < (softenedCap l s EII pert).τd at h1
  change (softenedCap l s EII pert).k = _ at hk
  change (softenedCap l s EII pert).py = _ + (softenedCap l s EII pert).Ry at hpy
  change 0 ≤ (softenedCap l s EII pert).Ry at hR
  have hτd : (softenedCap l s EII pert).τd =
      (softenedCap l s EII pert).Ry * (softenedCap l s EII pert).a⁻¹ := rfl
  have hF' := hF h1
  simp only [yieldFunction, hF']
  rw [← hk] at hϕ
  generalize (effective l s EII pert).pT = pT at *
  generalize softenedCap l s EII pert = cap at *
  have hR0 : 0 < cap.Ry := hR.lt_of_ne fun h => by rw [hτd, ← h, zero_mul] at h1; exact h1.false
  have ha0 : 0 < cap.a := ha ▸ slope_pos _
  have ha2 : cap.a * cap.a = 1 + cap.k * cap.k := ha ▸ slope_sq _
  have hak : cap.k < cap.a := by nlinarith
  constructor
  · have : ¬ 0 ≤ 0 * cap.k + (pT + Pf - Pf - cap.py) := by rw [hpy]; simp [hR0]
    simp only [cone, this, ite_false, ← ha]
    rw [show 0 * 0 + (pT + Pf - Pf - cap.py) * (pT + Pf - Pf - cap.py) = cap.Ry * cap.Ry by
      rw [hpy]; ring, Real.sqrt_mul_self hR]
    ring
  · intro P τII hτ hP
    have hx : P - Pf - cap.py < -cap.Ry := by linarith
    generalize P - Pf - cap.py = x at *
    unfold cone
    split_ifs with h2
    · have hk0 : 0 < cap.k := hϕ.lt_of_ne fun h => by rw [← h] at h2; linarith
      have h3 : cap.Ry < τII * cap.k := by linarith
      have h4 : 0 < cap.k * (τII - cap.k * x - cap.a * cap.Ry) := by
        have e1 : cap.k * cap.k * cap.Ry < cap.k * cap.k * -x :=
          mul_lt_mul_of_pos_left (by linarith) (mul_pos hk0 hk0)
        have e2 : cap.k * cap.a * cap.Ry < cap.a * cap.a * cap.Ry := by
          have := mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_left hak ha0) hR0
          linarith
        rw [ha2] at e2
        nlinarith
      exact (mul_pos_iff_of_pos_left hk0).1 h4
    · rw [← ha, ← mul_sub]
      refine mul_pos ha0 (sub_pos.2 (Real.lt_sqrt_of_sq_lt ?_))
      nlinarith [mul_self_nonneg τII]

theorem yieldFunction_tensile_witness :
    ∃ (l : Law ℝ) (s : Softened ℝ) (EII pert : ℝ), 0 ≤ (effective l s EII pert).sinϕ ∧
      0 < (effective l s EII pert).C * (effective l s EII pert).cosϕ +
        (effective l s EII pert).pT * (effective l s EII pert).sinϕ :=
  ⟨⟨3 / 5, 4 / 5, 0, 1e7, -1e5⟩, ⟨3 / 5, 4 / 5, 0, 1e7⟩, 0, 1, by norm_num [effective], by
    norm_num [effective, softenedCapStrengths, softenedTensileStrength]⟩

/-- "With `pT` at the apex the cap vanishes and the law is Drucker-Prager", with the yield function
`F = τII - cos(ϕ) C - sin(ϕ) (P - Pf)` and the flow potential `Q = τII - sin(Ψ) (P - Pf)` up to a
constant. The same holds for `pT` below the apex, to which only softening laws of a range unknown to
the constructor can lead: "the radius of the cap is zero". -/
theorem yieldFunction_apex (h : (effective l s EII pert).C * (effective l s EII pert).cosϕ +
      (effective l s EII pert).pT * (effective l s EII pert).sinϕ ≤ 0) :
    let e := effective l s EII pert
    (∀ P τII Pf, yieldFunction l s EII pert P τII Pf =
        DruckerPrager.yieldFunction e.sinϕ e.cosϕ e.C τII P Pf 1) ∧
      ∃ const, ∀ P τII Pf,
        flowPotential l s EII pert P τII Pf = τII - e.sinΨ * (P - Pf) - const := by
  obtain ⟨hm, -, -, h0⟩ := F_cases l s EII pert _ rfl
  obtain ⟨hq, -, -, -⟩ := Q_cases l s EII pert _ rfl
  obtain ⟨⟨hk, hkq, hc⟩, -, -, -, -, -, -, -, -, -, hpos⟩ := cap_facts
    (effective l s EII pert).sinϕ (effective l s EII pert).cosϕ (effective l s EII pert).sinΨ
    (effective l s EII pert).C (effective l s EII pert).pT
  have h1 : (softenedCap l s EII pert).τd = 0 :=
    le_antisymm (not_lt.1 fun h2 => not_lt.2 h (hpos.1 h2)) h0
  change (softenedCap l s EII pert).k = _ at hk
  change (softenedCap l s EII pert).kq = _ at hkq
  change (softenedCap l s EII pert).c = _ at hc
  refine ⟨fun P τII Pf => ?_, (softenedCap l s EII pert).sdf -
    (softenedCap l s EII pert).kq * (softenedCap l s EII pert).pdf, fun P τII Pf => ?_⟩
  · simp only [yieldFunction, computeF, (hm _ _).2 (Or.inl h1), ite_true, hk, hc,
      DruckerPrager.yieldFunction]
    ring
  · simp only [flowPotential, computeQ, (hq _ _).2 (Or.inl h1), ite_true, hkq]

theorem yieldFunction_apex_witness : ∃ (l : Law ℝ) (s : Softened ℝ) (EII pert : ℝ),
    (effective l s EII pert).C * (effective l s EII pert).cosϕ +
      (effective l s EII pert).pT * (effective l s EII pert).sinϕ ≤ 0 :=
  ⟨⟨3 / 5, 4 / 5, 0, 3, -4⟩, ⟨3 / 5, 4 / 5, 0, 3⟩, 0, 1, by
    norm_num [effective, softenedCapStrengths, softenedTensileStrength]⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``yieldFunction_continuous, id := "druckerpragercapyield-yield-continuous" },
  { thm := ``flowPotential_continuous, id := "druckerpragercapyield-potential-continuous" },
  { thm := ``yieldFunction_hasDerivAt, id := "druckerpragercapyield-yield-derivatives" },
  { thm := ``flowPotential_hasDerivAt, id := "druckerpragercapyield-potential-derivatives" },
  { thm := ``dQdτ3_hasDerivAt, id := "druckerpragercapyield-flow-gradient" },
  { thm := ``dQdτ2_eq_planar, id := "druckerpragercapyield-flow-plane-strain" },
  { thm := ``plasticInvariant_eq, id := "druckerpragercapyield-strain-rate" },
  { thm := ``yieldFunction_tensile, id := "druckerpragercapyield-tensile-strength" },
  { thm := ``yieldFunction_apex, id := "druckerpragercapyield-apex" }]

end GeoParamsSpec.DruckerPragerCapYield

end
