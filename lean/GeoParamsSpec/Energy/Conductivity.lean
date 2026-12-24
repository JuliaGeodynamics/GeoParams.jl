module

public import GeoParamsSpec.Scalar
public import GeoParamsSpec.Registry
public import GeoParamsSpec.Energy.HeatCapacity
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
public import Mathlib.Topology.Order.LeftRightNhds

/-!
# Thermal conductivity

Specification of the conductivity laws in `src/Energy/Conductivity.jl`, except the constant one.

The laws of Moitra et al. multiply the diffusivity by a density and a heat capacity, and the laws of
H2O, gas mixtures and bubbly magma combine the values of other laws. Julia evaluates these sub-laws
at the same state. Here their values are arguments, so the theorems hold for every choice of
sub-laws.

Where Julia returns `NaN` for a mole or volume fraction outside [0, 1], the definitions return
`0 / 0`: that is `NaN` in `Float` and a meaningless `0` in `ℝ`, so every theorem about these laws
assumes a fraction in [0, 1].

Documented but not formalized:
* the result is `NaN` for a fraction outside [0, 1], or without `P` where the default H2O density
  needs it: `ℝ` has no `NaN`, so golden vectors and Julia tests check this;
* the default `T_Conductivity_Moitra` reproduces Table 3 of Moitra et al. (2018): measured data,
  compared in `test/test_MagmaThermal.jl`;
* the accuracy and the validated range of the IAPWS formulation, the conductivity of CO2 at magmatic
  conditions, and the range over which the Maxwell law was tested: comparisons with other data.
-/

@[expose] public section

namespace GeoParamsSpec.Conductivity

open Scalar

section Generic

variable {α : Type} [Scalar α]

/-- Fields of `T_Conductivity_Whittington` -/
structure Whittington (α : Type) where
  a0 : α
  a1 : α
  b0 : α
  b1 : α
  c0 : α
  c1 : α
  molmass : α
  Tcutoff : α
  rho : α
  d : α
  e : α
  f : α
  g : α

/-- `T_Conductivity_Whittington(; ...)(; T)` -/
def whittington (p : Whittington α) (T : α) : α :=
  if le T p.Tcutoff then
    (p.a0 + p.b0 * T - p.c0 / (T * T)) / p.molmass * (p.d / T - p.e) * p.rho
  else (p.a1 + p.b1 * T - p.c1 / (T * T)) / p.molmass * (p.f - p.g * T) * p.rho

/-- The default parameters of `T_Conductivity_Whittington`. -/
def whittingtonDefault : Whittington α where
  a0 := 1995 / 10
  a1 := 22932 / 100
  b0 := 857 / 10000
  b1 := 323 / 10000
  c0 := 5000000
  c1 := 479 / 10000000
  molmass := 22178 / 100000
  Tcutoff := 846
  rho := 2700
  d := 5673 / 10000000
  e := 62 / 1000000000
  f := 732 / 1000000000
  g := 135 / 1000000000000

/-- `T_Conductivity_Whittington_parameterised(; a, b, c, d, Ts)(; T)` -/
def parameterised (a b c d Ts T : α) : α :=
  let x := T - Ts
  a * (x * x * x) + b * (x * x) + c * x + d

/-- `T_Conductivity_Whittington_parameterised()(; T)` -/
def parameterisedDefault (T : α) : α :=
  parameterised (-(2 / 1000000000)) (6 / 1000000) (-(62 / 10000)) 4 (27315 / 100) T

/-- `TP_Conductivity(; a, b, c, d)(; P, T)` -/
def tp (a b c d P T : α) : α :=
  if isZero d then a + b / (T + c) else (a + b / (T + c)) * (1 + d * P)

/-- The diffusivity of glass in the laws of Moitra et al. -/
def glass (a0 b0 T : α) : α := a0 * rpow T (-(41 / 100)) + b0 * T

/-- The diffusivity of melt in the laws of Moitra et al. -/
def melt (a1 b1 T : α) : α := a1 + b1 * T

/-- `T_Conductivity_Moitra(; ρ, Cp, a0, b0, a1, b1, Tg)(; T)`, where `ρ` and `cp` are the values of
the density and heat-capacity laws. -/
def moitra (a0 b0 a1 b1 Tg ρ cp T : α) : α :=
  ρ * cp * if lt T Tg then glass a0 b0 T else melt a1 b1 T

/-- `T_Conductivity_Moitra(; ρ, Cp)(; T)` -/
def moitraDefault (ρ cp T : α) : α :=
  moitra (598 / 100000000) (923 / 10000000000000) (-(6 / 100000000)) (457 / 1000000000000) 1000
    ρ cp T

/-- `T_Conductivity_Moitra()(; T)`, with the default density of 3000 kg/m³ and the default heat
capacity `T_HeatCapacity_Moitra()` -/
def moitraLaw (T : α) : α := moitraDefault 3000 (HeatCapacity.moitraDefault.cp T) T

/-- `smooth_step(θ)` -/
def smoothStep (θ : α) : α :=
  let e := exp (if lt 0 θ then -θ else θ)
  (if lt 0 θ then 1 else e) / (1 + e)

/-- `T_Conductivity_Moitra_smoothed(; ρ, Cp, a0, b0, a1, b1, Tg, ΔTg)(; T)`, where `ρ` and `cp` are
the values of the density and heat-capacity laws. -/
def moitraSmoothed (a0 b0 a1 b1 Tg ΔTg ρ cp T : α) : α :=
  let H := smoothStep (4 * (T - Tg) / ΔTg)
  ρ * cp * ((1 - H) * glass a0 b0 T + H * melt a1 b1 T)

/-- `T_Conductivity_Moitra_smoothed()(; T)`, with the default density of 3000 kg/m³ and the default
heat capacity `T_HeatCapacity_Moitra_smoothed()` -/
def moitraSmoothedLaw (T : α) : α :=
  moitraSmoothed (598 / 100000000) (923 / 10000000000000) (-(6 / 100000000)) (457 / 1000000000000)
    1000 20 3000 (HeatCapacity.moitraDefault.cpSmoothed 20 T) T

/-- `evalpoly(x, c)` for five coefficients -/
def evalpoly5 (x : α) (c : Fin 5 → α) : α := c 0 + x * (c 1 + x * (c 2 + x * (c 3 + x * c 4)))

/-- `evalpoly(x, c)` for six coefficients -/
def evalpoly6 (x : α) (c : Fin 6 → α) : α :=
  c 0 + x * (c 1 + x * (c 2 + x * (c 3 + x * (c 4 + x * c 5))))

/-- `IAPWS_H2O_Conductivity(; ρ, Tref, ρref, kref, L0, L1)(; P, T)`, where `ρ` is the value of the
density law. -/
def iapws (Tref ρref kref : α) (L0 : Fin 5 → α) (L1 : Fin 5 → Fin 6 → α) (ρ T : α) : α :=
  let t := T / Tref
  let d := ρ / ρref
  kref * (sqrt t / evalpoly5 (1 / t) L0) *
    exp (d * evalpoly5 (1 / t - 1) fun i => evalpoly6 (d - 1) (L1 i))

/-- The default `L0` of `IAPWS_H2O_Conductivity`. -/
def defaultL0 : Fin 5 → α :=
  ![2443221 / 1000000000, 1323095 / 100000000, 6770357 / 1000000000, -(3454586 / 1000000000),
    4096266 / 10000000000]

/-- The default `L1` of `IAPWS_H2O_Conductivity`. -/
def defaultL1 : Fin 5 → Fin 6 → α :=
  ![![160397357 / 100000000, -(646013523 / 1000000000), 111443906 / 1000000000,
      102997357 / 1000000000, -(504123634 / 10000000000), 609859258 / 100000000000],
    ![233771842 / 100000000, -(278843778 / 100000000), 153616167 / 100000000,
      -(463045512 / 1000000000), 832827019 / 10000000000, -(719201245 / 100000000000)],
    ![219650529 / 100000000, -(454580785 / 100000000), 355777244 / 100000000,
      -(140944978 / 100000000), 275418278 / 1000000000, -(205938816 / 10000000000)],
    ![-(121051378 / 100000000), 160812989 / 100000000, -(621178141 / 1000000000),
      716373224 / 10000000000, 0, 0],
    ![-(2720337 / 1000000), 457586331 / 100000000, -(318369245 / 100000000),
      11168348 / 10000000, -(19268305 / 100000000), 12913842 / 1000000000]]

/-- `IAPWS_H2O_Conductivity(; ρ)(; P, T)` -/
def iapwsDefault (ρ T : α) : α := iapws (647096 / 1000) 322 (1 / 1000) defaultL0 defaultL1 ρ T

/-- `GasMixture_Conductivity(; kh2o, kco2)(; X_co2)`, where `kw` and `kc` are the values of the
conductivity laws of H2O and CO2. -/
def gasMixture (kw kc X : α) : α :=
  if le 0 X && le X 1 then
    let Xw := 1 - X
    (Xw * kw + X * kc + kw * kc / (Xw * kc + X * kw)) / 2
  else 0 / 0

/-- `Maxwell_Conductivity(; kmatrix, kgas)(; ϕ_gas)`, where `k0` and `kg` are the values of the
conductivity laws of the matrix and the gas. -/
def maxwell (k0 kg ϕ : α) : α :=
  if le 0 ϕ && le ϕ 1 then
    if isZero ϕ then k0
    else
      let a := (1 - ϕ) * (2 * k0 + kg)
      k0 * (a + 3 * ϕ * kg) / (a + 3 * ϕ * k0)
  else 0 / 0

end Generic

/-! ## Theorems over ℝ -/

section Real

open Filter Topology Set

/-! ### Whittington et al. (2009) -/

private theorem whittington_low {T : ℝ} (hT : T ≤ 846) :
    whittington whittingtonDefault T = (1995 / 10 + 857 / 10000 * T - 5000000 / (T * T)) /
      (22178 / 100000) * (5673 / 10000000 / T - 62 / 1000000000) * 2700 := by
  simp [whittington, whittingtonDefault, hT]

private theorem whittington_high {T : ℝ} (hT : 846 < T) :
    whittington whittingtonDefault T = (22932 / 100 + 323 / 10000 * T - 479 / 10000000 / (T * T)) /
      (22178 / 100000) * (732 / 1000000000 - 135 / 1000000000000 * T) * 2700 := by
  simp [whittington, whittingtonDefault, not_le.2 hT]

/-- The docstring of `T_Conductivity_Whittington`: `k` "is positive between 200 and 5000 K", for the
default parameters. -/
theorem whittington_default_pos {T : ℝ} (hT : T ∈ Icc 200 5000) :
    0 < whittington whittingtonDefault T := by
  obtain ⟨h1, h2⟩ := hT
  have h0 : 0 < T := by linarith
  have hTT : 40000 ≤ T * T := by nlinarith
  rcases le_or_gt T 846 with h | h
  · rw [whittington_low h]
    have hc : 5000000 / (T * T) ≤ 125 := by rw [div_le_iff₀ (by positivity)]; linarith
    have hκ : (6 / 10000000 : ℝ) < 5673 / 10000000 / T := by rw [lt_div_iff₀ h0]; linarith
    have : 0 < 1995 / 10 + 857 / 10000 * T - 5000000 / (T * T) := by linarith
    have : 0 < 5673 / 10000000 / T - 62 / 1000000000 := by linarith
    positivity
  · rw [whittington_high h]
    have hc : 479 / 10000000 / (T * T) ≤ 1 := by rw [div_le_iff₀ (by positivity)]; linarith
    have : 0 < 22932 / 100 + 323 / 10000 * T - 479 / 10000000 / (T * T) := by linarith
    have : 0 < 732 / 1000000000 - 135 / 1000000000000 * T := by linarith
    positivity

theorem whittington_default_pos_witness : ∃ T : ℝ, T ∈ Icc (200 : ℝ) 5000 := ⟨300, by norm_num⟩

/-- The docstring of `T_Conductivity_Whittington`: "extrapolated to lower temperatures, the heat
capacity and `k` turn negative near 153 K". -/
theorem whittington_default_negative :
    (∀ T ∈ Ioc (0 : ℝ) 153, whittington whittingtonDefault T < 0) ∧
      0 < whittington whittingtonDefault (154 : ℝ) := by
  constructor
  · rintro T ⟨h0, h1⟩
    rw [whittington_low (by linarith)]
    have hc : 213 < 5000000 / (T * T) := by rw [lt_div_iff₀ (by positivity)]; nlinarith
    have hκ : (3 / 1000000 : ℝ) < 5673 / 10000000 / T := by rw [lt_div_iff₀ h0]; linarith
    have h2 : 1995 / 10 + 857 / 10000 * T - 5000000 / (T * T) < 0 := by linarith
    have h3 : 0 < 5673 / 10000000 / T - 62 / 1000000000 := by linarith
    exact mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (div_neg_of_neg_of_pos h2 (by norm_num)) h3)
      (by norm_num)
  · rw [whittington_low (by norm_num)]; norm_num

/-- The docstring of `T_Conductivity_Whittington`: "The two branches do not meet: `k` falls from
1.963 to 1.930 W/m/K at 846 K". The first is the value at the cutoff, the second the limit from
above. -/
theorem whittington_default_jump :
    whittington whittingtonDefault (846 : ℝ) ∈ Ioo 1.9625 1.9635 ∧
      ∃ L ∈ Ioo (1.9295 : ℝ) 1.9305,
        Tendsto (whittington whittingtonDefault) (𝓝[>] (846 : ℝ)) (𝓝 L) := by
  constructor
  · rw [whittington_low le_rfl]; constructor <;> norm_num
  · refine ⟨(22932 / 100 + 323 / 10000 * 846 - 479 / 10000000 / (846 * 846)) /
      (22178 / 100000) * (732 / 1000000000 - 135 / 1000000000000 * 846) * 2700,
      by constructor <;> norm_num, ?_⟩
    have hc : ContinuousAt (fun T : ℝ =>
        (22932 / 100 + 323 / 10000 * T - 479 / 10000000 / (T * T)) /
        (22178 / 100000) * (732 / 1000000000 - 135 / 1000000000000 * T) * 2700) 846 := by
      fun_prop (disch := norm_num)
    refine (hc.tendsto.mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with T hT
    exact (whittington_high hT).symm

private theorem parameterisedDefault_eq (T : ℝ) : parameterisedDefault T =
    -(2 / 1000000000) * (T - 27315 / 100) ^ 3 + 6 / 1000000 * (T - 27315 / 100) ^ 2 -
      62 / 10000 * (T - 27315 / 100) + 4 := by
  simp only [parameterisedDefault, parameterised]; ring

/-- Invariant: like the measured conductivity of the crust, the default polynomial of
`T_Conductivity_Whittington_parameterised` decreases with temperature, for all temperatures. -/
theorem parameterisedDefault_strictAnti : StrictAnti (parameterisedDefault : ℝ → ℝ) := by
  intro x y hxy
  rw [parameterisedDefault_eq, parameterisedDefault_eq]
  set u := x - 27315 / 100
  set v := y - 27315 / 100
  have huv : 0 < v - u := by simp only [u, v]; linarith
  have key : 0 < 2 / 1000000000 * (u ^ 2 + u * v + v ^ 2) - 6 / 1000000 * (u + v) + 62 / 10000 := by
    nlinarith [sq_nonneg (u - v), sq_nonneg (u + v - 2000)]
  nlinarith [mul_pos huv key]

/-- The docstring of `T_Conductivity_Whittington_parameterised`: "this is a polynomial fit that is
roughly valid from 0-1000 Celsius". There it differs from the default `T_Conductivity_Whittington`
by less than 0.18 W/m/K, on both sides of the cutoff. -/
theorem parameterisedDefault_near_whittington {T : ℝ} (hT : T ∈ Icc 273.15 1273.15) :
    |parameterisedDefault T - whittington whittingtonDefault T| < 0.18 := by
  obtain ⟨h1, h2⟩ := hT
  have h0 : 0 < T := by linarith
  suffices h : whittington whittingtonDefault T < parameterisedDefault T + 0.18 ∧
      parameterisedDefault T - 0.18 < whittington whittingtonDefault T by
    rw [abs_lt]; constructor <;> linarith [h.1, h.2]
  rw [parameterisedDefault_eq]
  -- After multiplication by a power of `T` each side is a polynomial. The products `b i j` are,
  -- up to a factor, its Bernstein basis on the interval, where all its coefficients are positive.
  rcases le_or_gt T 846 with h | h
  · have hu : 0 ≤ T - 273.15 := by linarith
    have hv : 0 ≤ 846 - T := by linarith
    have b (i j : ℕ) : 0 ≤ (T - 273.15) ^ i * (846 - T) ^ j :=
      mul_nonneg (pow_nonneg hu i) (pow_nonneg hv j)
    have hW : whittington whittingtonDefault T =
        (1995 / 10 * T ^ 2 + 857 / 10000 * T ^ 3 - 5000000) / (22178 / 100000) *
          (5673 / 10000000 - 62 / 1000000000 * T) * 2700 / T ^ 3 := by
      rw [whittington_low h]; field_simp
    rw [hW, div_lt_iff₀ (by positivity), lt_div_iff₀ (by positivity)]
    constructor <;> linarith [b 0 6, b 1 5, b 2 4, b 3 3, b 4 2, b 5 1, b 6 0]
  · have hu : 0 ≤ T - 846 := by linarith
    have hv : 0 ≤ 1273.15 - T := by linarith
    have b (i j : ℕ) : 0 ≤ (T - 846) ^ i * (1273.15 - T) ^ j :=
      mul_nonneg (pow_nonneg hu i) (pow_nonneg hv j)
    have hW : whittington whittingtonDefault T =
        (22932 / 100 * T ^ 2 + 323 / 10000 * T ^ 3 - 479 / 10000000) / (22178 / 100000) *
          (732 / 1000000000 - 135 / 1000000000000 * T) * 2700 / T ^ 2 := by
      rw [whittington_high h]; field_simp
    rw [hW, div_lt_iff₀ (by positivity), lt_div_iff₀ (by positivity)]
    constructor <;> linarith [b 0 5, b 1 4, b 2 3, b 3 2, b 4 1, b 5 0]

theorem parameterisedDefault_near_whittington_witness :
    ∃ T : ℝ, T ∈ Icc (273.15 : ℝ) 1273.15 := ⟨300, by norm_num⟩

/-! ### Temperature and pressure dependent conductivity -/

/-- The docstring of `TP_Conductivity`: `k = (a + b / (T + c)) (1 + d P)`. The branch that skips the
pressure factor at `d = 0` returns the same value. The hypothesis leaves out the pole. -/
theorem tp_formula {a b c d P T : ℝ} (_hT : T + c ≠ 0) :
    tp a b c d P T = (a + b / (T + c)) * (1 + d * P) := by
  by_cases hd : d = 0 <;> simp [tp, hd]

theorem tp_formula_witness : ∃ (_a _b c _d _P T : ℝ), T + c ≠ 0 :=
  ⟨118 / 100, 474, 77, 0, 0, 300, by norm_num⟩

/-- Invariant: the conductivity is positive and falls with temperature, for the signs of `a`, `b`,
`c` and `d` that the default and all laws of `Set_TP_Conductivity` have, at any `P ≥ 0`. -/
theorem tp_strictAntiOn {a b c d P : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hP : 0 ≤ P) :
    (∀ T ∈ Ioi (0 : ℝ), 0 < tp a b c d P T) ∧ StrictAntiOn (tp a b c d P) (Ioi 0) := by
  have hf : 0 < 1 + d * P := by positivity
  constructor
  · intro T hT
    have hT : 0 < T := hT
    rw [tp_formula (by positivity)]; positivity
  · intro x hx y hy hxy
    have hx : 0 < x := hx
    have hy : 0 < y := hy
    rw [tp_formula (by positivity), tp_formula (by positivity)]
    have : b / (y + c) < b / (x + c) := div_lt_div_of_pos_left hb (by positivity) (by linarith)
    exact mul_lt_mul_of_pos_right (by linarith) hf

theorem tp_strictAntiOn_witness :
    ∃ a b c d P : ℝ, 0 < a ∧ 0 < b ∧ 0 ≤ c ∧ 0 ≤ d ∧ 0 ≤ P :=
  ⟨73 / 100, 1293, 77, 4 / 100000, 1000, by norm_num⟩

/-- Invariant: with `d > 0`, as for the mantle, the conductivity rises with pressure at every
temperature above absolute zero. -/
theorem tp_strictMono_pressure {a b c d T : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (hd : 0 < d)
    (hT : 0 < T) : StrictMono fun P => tp a b c d P T := by
  intro x y hxy
  have : 0 < a + b / (T + c) := by positivity
  simp only
  rw [tp_formula (by positivity), tp_formula (by positivity)]
  exact mul_lt_mul_of_pos_left (by linarith [mul_lt_mul_of_pos_left hxy hd]) this

theorem tp_strictMono_pressure_witness :
    ∃ a b c d T : ℝ, 0 < a ∧ 0 < b ∧ 0 ≤ c ∧ 0 < d ∧ 0 < T :=
  ⟨73 / 100, 1293, 77, 4 / 100000, 1000, by norm_num⟩

/-! ### Moitra et al. (2018) -/

private theorem glass_continuousAt (a0 b0 : ℝ) {T : ℝ} (hT : 0 < T) :
    ContinuousAt (glass a0 b0) T := by
  have := Real.continuousAt_rpow_const T (-(41 / 100)) (.inl hT.ne')
  unfold glass
  simp only [Scalar.rpow_real]
  fun_prop

/-- Invariant: with positive density and heat capacity, the default diffusivities give a positive
conductivity at every temperature above absolute zero. -/
theorem moitra_default_pos {ρ cp T : ℝ} (hρ : 0 < ρ) (hcp : 0 < cp) (hT : 0 < T) :
    0 < moitraDefault ρ cp T := by
  simp only [moitraDefault, moitra, Scalar.lt_real, decide_eq_true_eq]
  refine mul_pos (mul_pos hρ hcp) ?_
  split_ifs with h
  · simp only [glass, Scalar.rpow_real]; positivity
  · simp only [melt]; linarith [not_lt.1 h]

theorem moitra_default_pos_witness : ∃ ρ cp T : ℝ, 0 < ρ ∧ 0 < cp ∧ 0 < T :=
  ⟨3000, 1200, 900, by norm_num⟩

private theorem rpow_1000_bounds :
    (0.05886 : ℝ) < (1000 : ℝ) ^ (-(41 / 100) : ℝ) ∧
      (1000 : ℝ) ^ (-(41 / 100) : ℝ) < 0.05889 := by
  have h : ((1000 : ℝ) ^ (-(41 / 100) : ℝ)) ^ 100 = (1000 ^ 41)⁻¹ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num),
      show (-(41 / 100) : ℝ) * (100 : ℕ) = -((41 : ℕ) : ℝ) by norm_num,
      Real.rpow_neg (by norm_num), Real.rpow_natCast]
  constructor
  · refine lt_of_pow_lt_pow_left₀ 100 (by positivity) ?_
    rw [h]; norm_num
  · refine lt_of_pow_lt_pow_left₀ 100 (by norm_num) ?_
    rw [h]; norm_num

/-- The docstring of `T_Conductivity_Moitra`: "`k` jumps at `T_g`", for any density and
heat-capacity laws; `moitraLaw_jump` is about the default ones. For the default diffusivities, `L`
is the limit of `k` from the glass side. The diffusivity `k / (ρ cp)` drops there by a factor
between 1.119 and 1.12, for every density law that is continuous at `T_g`. The heat capacity has
the limit `cL` from the glass side and may jump itself, as that of the default law does. -/
theorem moitra_default_jump {ρ cp : ℝ → ℝ} {cL : ℝ} (hρ : ContinuousAt ρ 1000) (hρ0 : 0 < ρ 1000)
    (hcp : Tendsto cp (𝓝[<] 1000) (𝓝 cL)) (hcL : 0 < cL) (hcp0 : 0 < cp 1000) :
    ∃ L, Tendsto (fun T => moitraDefault (ρ T) (cp T) T) (𝓝[<] 1000) (𝓝 L) ∧
      1.119 * (moitraDefault (ρ 1000) (cp 1000) 1000 / (ρ 1000 * cp 1000)) < L / (ρ 1000 * cL) ∧
      L / (ρ 1000 * cL) < 1.12 * (moitraDefault (ρ 1000) (cp 1000) 1000 / (ρ 1000 * cp 1000)) := by
  refine ⟨ρ 1000 * cL * glass (598 / 100000000) (923 / 10000000000000) 1000, ?_, ?_⟩
  · have h := ((hρ.tendsto.mono_left nhdsWithin_le_nhds).mul hcp).mul
      ((glass_continuousAt (598 / 100000000) (923 / 10000000000000)
        (by norm_num : (0 : ℝ) < 1000)).tendsto.mono_left (nhdsWithin_le_nhds (s := Iio 1000)))
    refine h.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with T hT
    have hT : T < 1000 := hT
    simp [moitraDefault, moitra, hT]
  · have hR : moitraDefault (ρ 1000) (cp 1000) 1000 / (ρ 1000 * cp 1000) = 397 / 1000000000 := by
      simp only [moitraDefault, moitra, melt, Scalar.lt_real, lt_irrefl, decide_false,
        Bool.false_eq_true, ite_false]
      field_simp
      norm_num
    rw [hR, mul_div_cancel_left₀ _ (by positivity)]
    obtain ⟨h1, h2⟩ := rpow_1000_bounds
    simp only [glass, Scalar.rpow_real]
    constructor <;> linarith

theorem moitra_default_jump_witness : ∃ (ρ cp : ℝ → ℝ) (cL : ℝ), ContinuousAt ρ 1000 ∧
    0 < ρ 1000 ∧ Tendsto cp (𝓝[<] 1000) (𝓝 cL) ∧ 0 < cL ∧ 0 < cp 1000 :=
  ⟨fun _ => 3000, fun _ => 1200, 1200, continuousAt_const, by norm_num, tendsto_const_nhds,
    by norm_num, by norm_num⟩

/-- The docstring of `T_Conductivity_Moitra`: "`k` jumps at `T_g`, with the defaults from 1.632 to
1.965 W/m/K". The first is the limit from the glass side, the second the value at `T_g`. The rise of
the default heat capacity outweighs the drop of the diffusivity. -/
theorem moitraLaw_jump :
    (∃ L ∈ Ioo (1.6315 : ℝ) 1.6325, Tendsto moitraLaw (𝓝[<] (1000 : ℝ)) (𝓝 L)) ∧
      moitraLaw (1000 : ℝ) ∈ Ioo 1.9645 1.9655 := by
  constructor
  · refine ⟨3000 * (2020 - 133 / 1000 * 1000 + 4540000 / (1000 * 1000) - 21100 / √1000) *
      glass (598 / 100000000) (923 / 10000000000000) 1000, ?_, ?_⟩
    · obtain ⟨h1, h2⟩ := rpow_1000_bounds
      have s1 : (31.622 : ℝ) < √1000 := Real.lt_sqrt_of_sq_lt (by norm_num)
      have s2 : √1000 < (31.623 : ℝ) := (Real.sqrt_lt' (by norm_num)).2 (by norm_num)
      have q1 : (667.23 : ℝ) < 21100 / √1000 := by rw [lt_div_iff₀ (by linarith)]; linarith
      have q2 : 21100 / √1000 < (667.26 : ℝ) := by rw [div_lt_iff₀ (by linarith)]; linarith
      simp only [glass, Scalar.rpow_real]
      set x := (1000 : ℝ) ^ (-(41 / 100) : ℝ)
      set y := 21100 / √1000
      constructor <;> nlinarith
    · have hc : ContinuousAt (fun T : ℝ =>
          2020 - 133 / 1000 * T + 4540000 / (T * T) - 21100 / √T) 1000 := by
        fun_prop (disch := positivity)
      have h := ((continuousAt_const (y := (3000 : ℝ))).mul hc).mul
        (glass_continuousAt (598 / 100000000) (923 / 10000000000000)
          (by norm_num : (0 : ℝ) < 1000))
      refine (h.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio 1000))).congr' ?_
      filter_upwards [self_mem_nhdsWithin] with T hT
      have hT : T < 1000 := hT
      simp only [moitraLaw, moitraDefault, moitra, HeatCapacity.Moitra.cp,
        HeatCapacity.Moitra.glass, HeatCapacity.moitraDefault, Scalar.lt_real, hT, decide_true,
        ite_true, Scalar.sqrt_real, Pi.mul_apply]
      ring
  · simp only [moitraLaw, moitraDefault, moitra, melt, HeatCapacity.Moitra.cp,
      HeatCapacity.Moitra.melt, HeatCapacity.moitraDefault, Scalar.lt_real]
    norm_num

/-- The docstring of `T_Conductivity_Moitra`: "at 1473 K it gives `k ≈ 2.6` W/m/K", for the law with
its default density and heat capacity. -/
theorem moitra_default_extrapolated : moitraLaw (1473 : ℝ) ∈ Ioo 2.595 2.605 := by
  simp only [moitraLaw, moitraDefault, moitra, melt, HeatCapacity.Moitra.cp,
    HeatCapacity.Moitra.melt, HeatCapacity.moitraDefault, Scalar.lt_real]
  norm_num

/-- `smooth_step` is the documented `H`, although it is computed from decaying exponentials. -/
private theorem smoothStep_eq (θ : ℝ) : smoothStep θ = 1 / (1 + Real.exp (-θ)) := by
  simp only [smoothStep, Scalar.lt_real, Scalar.exp_real, decide_eq_true_eq]
  split_ifs with h
  · rfl
  · rw [Real.exp_neg]; field_simp; ring

/-- The docstring of `T_Conductivity_Moitra_smoothed`: `k = ρ cp ((1 - H) α_glass + H α_melt)` with
`H = 1 / (1 + exp(-4 (T - T_g) / ΔT_g))`. Julia computes `H` from decaying exponentials only.
`T > 0` is the range of the power of `T`, and the constructor requires `ΔT_g > 0`. -/
theorem moitraSmoothed_formula {a0 b0 a1 b1 Tg ΔTg ρ cp T : ℝ} (_hΔ : 0 < ΔTg) (_hT : 0 < T) :
    let H := 1 / (1 + Real.exp (-4 * (T - Tg) / ΔTg))
    moitraSmoothed a0 b0 a1 b1 Tg ΔTg ρ cp T =
      ρ * cp * ((1 - H) * (a0 * T ^ (-0.41 : ℝ) + b0 * T) + H * (a1 + b1 * T)) := by
  intro H
  have h : smoothStep (4 * (T - Tg) / ΔTg) = H := by
    rw [smoothStep_eq]; simp only [H]; congr 3; ring
  simp only [moitraSmoothed, h, glass, melt, Scalar.rpow_real]
  norm_num

theorem moitraSmoothed_formula_witness :
    ∃ (_a0 _b0 _a1 _b1 _Tg ΔTg _ρ _cp T : ℝ), 0 < ΔTg ∧ 0 < T :=
  ⟨1, 1, 1, 1, 1000, 20, 3000, 1200, 900, by norm_num⟩

/-- The docstring of `T_Conductivity_Moitra_smoothed`: the law is `T_Conductivity_Moitra` "with the
jump of the diffusivity at `T_g` replaced by a smooth transition". It is continuous at every
temperature above absolute zero, `T_g` included, when the density and heat-capacity laws are. -/
theorem moitraSmoothed_continuousOn {a0 b0 a1 b1 Tg ΔTg : ℝ} {ρ cp : ℝ → ℝ} (_hΔ : 0 < ΔTg)
    (hρ : ContinuousOn ρ (Ioi 0)) (hcp : ContinuousOn cp (Ioi 0)) :
    ContinuousOn (fun T => moitraSmoothed a0 b0 a1 b1 Tg ΔTg (ρ T) (cp T) T) (Ioi 0) := by
  have hg : ContinuousOn (glass a0 b0) (Ioi 0) := fun T hT =>
    (glass_continuousAt a0 b0 hT).continuousWithinAt
  have hH : Continuous fun T => smoothStep (4 * (T - Tg) / ΔTg) := by
    simp only [smoothStep_eq]
    fun_prop (disch := intros; positivity)
  have hm : Continuous (melt a1 b1) := by unfold melt; fun_prop
  exact (hρ.mul hcp).mul (((continuous_const.sub hH).continuousOn.mul hg).add
    (hH.mul hm).continuousOn)

theorem moitraSmoothed_continuousOn_witness :
    ∃ (_a0 _b0 _a1 _b1 _Tg ΔTg : ℝ) (ρ cp : ℝ → ℝ), 0 < ΔTg ∧ ContinuousOn ρ (Ioi 0) ∧
      ContinuousOn cp (Ioi 0) :=
  ⟨1, 1, 1, 1, 1000, 20, fun _ => 3000, fun _ => 1200, by norm_num, continuousOn_const,
    continuousOn_const⟩

/-- The docstring of `T_Conductivity_Moitra_smoothed`: a "transition of width `ΔT_g`". Away from
`T_g` the law approaches `T_Conductivity_Moitra` exponentially: the error is at most the fraction
`exp(-4 |T - T_g| / ΔT_g)` of the difference between the two branches. -/
theorem moitraSmoothed_near_stepped {a0 b0 a1 b1 Tg ΔTg ρ cp T : ℝ} (_hΔ : 0 < ΔTg)
    (_hT : 0 < T) :
    |moitraSmoothed a0 b0 a1 b1 Tg ΔTg ρ cp T - moitra a0 b0 a1 b1 Tg ρ cp T| ≤
      Real.exp (-4 * |T - Tg| / ΔTg) * |ρ * cp * (glass a0 b0 T - melt a1 b1 T)| := by
  have key : ∀ e : ℝ, 0 < e → e / (1 + e) ≤ e := fun e he =>
    div_le_self he.le (by linarith)
  simp only [moitraSmoothed, moitra, Scalar.lt_real, decide_eq_true_eq, smoothStep_eq]
  set g := glass a0 b0 T
  set m := melt a1 b1 T
  split_ifs with h
  · rw [abs_of_neg (sub_neg.2 h)]
    have he := Real.exp_pos (4 * (T - Tg) / ΔTg)
    have h1 : 1 / (1 + Real.exp (-(4 * (T - Tg) / ΔTg))) =
        Real.exp (4 * (T - Tg) / ΔTg) / (1 + Real.exp (4 * (T - Tg) / ΔTg)) := by
      rw [Real.exp_neg]; field_simp; ring
    rw [h1, show -4 * -(T - Tg) / ΔTg = 4 * (T - Tg) / ΔTg by ring]
    set e := Real.exp (4 * (T - Tg) / ΔTg)
    rw [show ρ * cp * ((1 - e / (1 + e)) * g + e / (1 + e) * m) - ρ * cp * g =
      -(e / (1 + e)) * (ρ * cp * (g - m)) by ring, abs_mul, abs_neg,
      abs_of_pos (by positivity)]
    exact mul_le_mul_of_nonneg_right (key e he) (abs_nonneg _)
  · rw [abs_of_nonneg (sub_nonneg.2 (not_lt.1 h)),
      show -4 * (T - Tg) / ΔTg = -(4 * (T - Tg) / ΔTg) by ring]
    have he := Real.exp_pos (-(4 * (T - Tg) / ΔTg))
    set e := Real.exp (-(4 * (T - Tg) / ΔTg))
    rw [show ρ * cp * ((1 - 1 / (1 + e)) * g + 1 / (1 + e) * m) - ρ * cp * m =
      e / (1 + e) * (ρ * cp * (g - m)) by field_simp; ring, abs_mul, abs_of_pos (by positivity)]
    exact mul_le_mul_of_nonneg_right (key e he) (abs_nonneg _)

theorem moitraSmoothed_near_stepped_witness :
    ∃ (_a0 _b0 _a1 _b1 _Tg ΔTg _ρ _cp T : ℝ), 0 < ΔTg ∧ 0 < T :=
  moitraSmoothed_formula_witness

/-! ### H₂O, IAPWS 2011 -/

/-- `IAPWS_H2O_Conductivity` accepts these reference scales. -/
abbrev ValidScales (Tref ρref kref : ℝ) : Prop := 0 < Tref ∧ 0 < ρref ∧ 0 < kref

private theorem evalpoly5_eq (x : ℝ) (c : Fin 5 → ℝ) : evalpoly5 x c = ∑ k, c k * x ^ (k : ℕ) := by
  simp only [evalpoly5, Fin.sum_univ_five]; norm_num; ring

private theorem evalpoly6_eq (x : ℝ) (c : Fin 6 → ℝ) : evalpoly6 x c = ∑ k, c k * x ^ (k : ℕ) := by
  simp only [evalpoly6, Fin.sum_univ_six]; norm_num; ring

/-- The formula in the docstring of `IAPWS_H2O_Conductivity`, with `T̄ = T/T*` and `ρ̄ = ρ/ρ*`.
Julia evaluates the sums as nested polynomials. The positive sum in the denominator is a
condition on `L0` that the default coefficients meet at every temperature. -/
theorem iapws_formula {Tref ρref kref ρ T : ℝ} {L0 : Fin 5 → ℝ} {L1 : Fin 5 → Fin 6 → ℝ}
    (_hs : ValidScales Tref ρref kref) (_hT : 0 < T)
    (_hL : 0 < ∑ k, L0 k / (T / Tref) ^ (k : ℕ)) :
    iapws Tref ρref kref L0 L1 ρ T =
      kref * (√(T / Tref) / ∑ k, L0 k / (T / Tref) ^ (k : ℕ)) *
        Real.exp (ρ / ρref * ∑ i : Fin 5, (1 / (T / Tref) - 1) ^ (i : ℕ) *
          ∑ j : Fin 6, L1 i j * (ρ / ρref - 1) ^ (j : ℕ)) := by
  have e1 : ∑ i : Fin 5, (1 / (T / Tref) - 1) ^ (i : ℕ) *
      ∑ j : Fin 6, L1 i j * (ρ / ρref - 1) ^ (j : ℕ) =
      evalpoly5 (1 / (T / Tref) - 1) fun i => evalpoly6 (ρ / ρref - 1) (L1 i) := by
    rw [evalpoly5_eq]
    exact Finset.sum_congr rfl fun i _ => by rw [evalpoly6_eq, mul_comm]
  have e2 : ∑ k, L0 k / (T / Tref) ^ (k : ℕ) = evalpoly5 (1 / (T / Tref)) L0 := by
    rw [evalpoly5_eq]
    exact Finset.sum_congr rfl fun k _ => by rw [one_div, inv_pow, div_eq_mul_inv]
  rw [e1, e2]
  rfl

private theorem defaultL0_pos {x : ℝ} (hx : 0 < x) : 0 < evalpoly5 x (defaultL0 : Fin 5 → ℝ) := by
  have h : evalpoly5 x (defaultL0 : Fin 5 → ℝ) = 2443221 / 1000000000 + 1323095 / 100000000 * x +
      6770357 / 1000000000 * x ^ 2 - 3454586 / 1000000000 * x ^ 3 +
      4096266 / 10000000000 * x ^ 4 := by
    simp [evalpoly5, defaultL0]; ring
  rw [h]
  rcases le_or_gt x 10 with h10 | h10
  · nlinarith [mul_nonneg (sq_nonneg x) (sq_nonneg (x - 4.2)), mul_pos hx hx,
      mul_nonneg hx.le (sub_nonneg.2 h10)]
  · have : 0 < x ^ 2 * (4096266 / 10000000000 * x ^ 2 - 3454586 / 1000000000 * x +
        6770357 / 1000000000) := by
      apply mul_pos (by positivity); nlinarith
    nlinarith

/-- Invariant: with the default `L0`, the conductivity of H₂O is positive at every temperature above
absolute zero and every density, for any `L1`. -/
theorem iapws_default_pos {Tref ρref kref ρ T : ℝ} {L1 : Fin 5 → Fin 6 → ℝ}
    (hs : ValidScales Tref ρref kref) (hT : 0 < T) :
    0 < iapws Tref ρref kref defaultL0 L1 ρ T := by
  obtain ⟨h1, h2, h3⟩ := hs
  have := defaultL0_pos (x := 1 / (T / Tref)) (by positivity)
  simp only [iapws, Scalar.sqrt_real, Scalar.exp_real]
  positivity

/-- The formula in the docstring of `IAPWS_H2O_Conductivity` has the dilute-gas limit
`λ = λ* λ̄₀(T̄)` as the density tends to zero, for the default `L0` and any `L1`. -/
theorem iapws_default_dilute {Tref ρref kref T : ℝ} {L1 : Fin 5 → Fin 6 → ℝ}
    (hs : ValidScales Tref ρref kref) (hT : 0 < T) :
    Tendsto (fun ρ => iapws Tref ρref kref defaultL0 L1 ρ T) (𝓝[>] 0)
      (𝓝 (kref * (√(T / Tref) / ∑ k, defaultL0 k / (T / Tref) ^ (k : ℕ)))) := by
  have hc : Continuous fun ρ => iapws Tref ρref kref defaultL0 L1 ρ T := by
    simp only [iapws, evalpoly5, evalpoly6, Scalar.exp_real]
    fun_prop
  have h := (hc.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
  have h0 : 0 < ∑ k, (defaultL0 k : ℝ) / (T / Tref) ^ (k : ℕ) := by
    have := defaultL0_pos (x := 1 / (T / Tref)) (by have := hs.1; positivity)
    simpa only [evalpoly5_eq, one_div, inv_pow, ← div_eq_mul_inv] using this
  rw [iapws_formula hs hT h0] at h
  simpa using h

/-- The docstring of `IAPWS_H2O_Conductivity`: the reference quantities "are not material
parameters". Expressing temperature, density and conductivity in other units, references included,
only rescales the result, for any coefficients. -/
theorem iapws_homogeneous {Tref ρref kref ρ T τ r κ : ℝ} {L0 : Fin 5 → ℝ} {L1 : Fin 5 → Fin 6 → ℝ}
    (_hs : ValidScales Tref ρref kref) (_hT : 0 < T)
    (_hL : 0 < ∑ k, L0 k / (T / Tref) ^ (k : ℕ)) (hτ : 0 < τ) (hr : 0 < r) (_hκ : 0 < κ) :
    iapws (Tref / τ) (ρref / r) (kref / κ) L0 L1 (ρ / r) (T / τ) =
      iapws Tref ρref kref L0 L1 ρ T / κ := by
  simp only [iapws, div_div_div_cancel_right₀ hτ.ne', div_div_div_cancel_right₀ hr.ne']
  ring

private theorem iapws_scales_witness : ValidScales 647.096 322 0.001 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num

private theorem iapws_sum_witness :
    0 < ∑ k, (defaultL0 k : ℝ) / (1000 / 647.096) ^ (k : ℕ) := by
  have := defaultL0_pos (x := 1 / (1000 / 647.096)) (by norm_num)
  simpa only [evalpoly5_eq, one_div, inv_pow, ← div_eq_mul_inv] using this

theorem iapws_formula_witness : ∃ (Tref ρref kref _ρ T : ℝ) (L0 : Fin 5 → ℝ)
    (_L1 : Fin 5 → Fin 6 → ℝ), ValidScales Tref ρref kref ∧ 0 < T ∧
      0 < ∑ k, L0 k / (T / Tref) ^ (k : ℕ) :=
  ⟨647.096, 322, 0.001, 100, 1000, defaultL0, defaultL1, iapws_scales_witness, by norm_num,
    iapws_sum_witness⟩

theorem iapws_default_pos_witness : ∃ (Tref ρref kref _ρ T : ℝ) (_L1 : Fin 5 → Fin 6 → ℝ),
    ValidScales Tref ρref kref ∧ 0 < T :=
  ⟨647.096, 322, 0.001, 100, 1000, defaultL1, iapws_scales_witness, by norm_num⟩

theorem iapws_default_dilute_witness : ∃ (Tref ρref kref T : ℝ) (_L1 : Fin 5 → Fin 6 → ℝ),
    ValidScales Tref ρref kref ∧ 0 < T :=
  ⟨647.096, 322, 0.001, 1000, defaultL1, iapws_scales_witness, by norm_num⟩

theorem iapws_homogeneous_witness : ∃ (Tref ρref kref _ρ T τ r κ : ℝ) (L0 : Fin 5 → ℝ)
    (_L1 : Fin 5 → Fin 6 → ℝ), ValidScales Tref ρref kref ∧ 0 < T ∧
      0 < ∑ k, L0 k / (T / Tref) ^ (k : ℕ) ∧ 0 < τ ∧ 0 < r ∧ 0 < κ :=
  ⟨647.096, 322, 0.001, 100, 1000, 1, 1, 1, defaultL0, defaultL1, iapws_scales_witness,
    by norm_num, iapws_sum_witness, one_pos, one_pos, one_pos⟩

/-! ### Gas mixture -/

private theorem gasMixture_eq {kw kc X : ℝ} (hX : X ∈ Icc 0 1) :
    gasMixture kw kc X =
      ((1 - X) * kw + X * kc + kw * kc / ((1 - X) * kc + X * kw)) / 2 := by
  simp [gasMixture, hX.1, hX.2]

private theorem mix_pos {a b X : ℝ} (ha : 0 < a) (hb : 0 < b) (hX : X ∈ Icc 0 1) :
    0 < (1 - X) * a + X * b := by
  obtain ⟨h0, h1⟩ := hX
  rcases h0.eq_or_lt with rfl | h0
  · simpa using ha
  · have : 0 ≤ (1 - X) * a := mul_nonneg (by linarith) ha.le
    have := mul_pos h0 hb
    linarith

/-- The docstring of `GasMixture_Conductivity`: "the mean of the parallel (eq. 14) and series
(eq. 9) arrangements of the two gases". Conductivities add in parallel and resistivities `1 / k` in
series, weighted by the mole fractions. The conductivities of both gases are positive. -/
theorem gasMixture_mean {kw kc X : ℝ} (hw : 0 < kw) (hc : 0 < kc) (hX : X ∈ Icc 0 1) :
    gasMixture kw kc X =
      (((1 - X) * kw + X * kc) + 1 / ((1 - X) * (1 / kw) + X * (1 / kc))) / 2 := by
  have := mix_pos hc hw hX
  rw [gasMixture_eq hX, show (1 - X) * (1 / kw) + X * (1 / kc) =
    ((1 - X) * kc + X * kw) / (kw * kc) by field_simp, one_div_div]

theorem gasMixture_mean_witness : ∃ kw kc X : ℝ, 0 < kw ∧ 0 < kc ∧ X ∈ Icc 0 1 :=
  ⟨0.1, 0.071, 0.2, by norm_num⟩

/-- Invariant: a mixture without CO₂ conducts like H₂O and one without H₂O like CO₂. -/
theorem gasMixture_ends {kw kc : ℝ} (hw : 0 < kw) (hc : 0 < kc) :
    gasMixture kw kc 0 = kw ∧ gasMixture kw kc 1 = kc := by
  constructor
  · rw [gasMixture_eq (by norm_num)]; field_simp; ring
  · rw [gasMixture_eq (by norm_num)]; field_simp; ring

theorem gasMixture_ends_witness : ∃ kw kc : ℝ, 0 < kw ∧ 0 < kc := ⟨0.1, 0.071, by norm_num⟩

/-- Invariant: the conductivity moves monotonically from that of H₂O to that of CO₂ as the CO₂
fraction rises, whichever gas conducts better. With `gasMixture_ends`, it stays between the two. -/
theorem gasMixture_monotone {kw kc : ℝ} (hw : 0 < kw) (hc : 0 < kc) :
    (kc < kw → StrictAntiOn (gasMixture kw kc) (Icc 0 1)) ∧
      (kw < kc → StrictMonoOn (gasMixture kw kc) (Icc 0 1)) := by
  constructor <;> intro h x hx y hy hxy
  · rw [gasMixture_eq hx, gasMixture_eq hy]
    have h1 := mix_pos hc hw hx
    have h2 : (1 - x) * kc + x * kw < (1 - y) * kc + y * kw := by nlinarith
    have h3 := div_lt_div_of_pos_left (mul_pos hw hc) h1 h2
    nlinarith
  · rw [gasMixture_eq hx, gasMixture_eq hy]
    have h1 := mix_pos hc hw hy
    have h2 : (1 - y) * kc + y * kw < (1 - x) * kc + x * kw := by nlinarith
    have h3 := div_lt_div_of_pos_left (mul_pos hw hc) h1 h2
    nlinarith

theorem gasMixture_monotone_witness : ∃ kw kc : ℝ, 0 < kw ∧ 0 < kc := ⟨0.1, 0.071, by norm_num⟩

/-! ### Bubbly magma -/

private theorem maxwell_den_pos {k0 kg ϕ : ℝ} (h0 : 0 < k0) (hg : 0 ≤ kg) (hϕ : ϕ ∈ Icc 0 1) :
    0 < (1 - ϕ) * (2 * k0 + kg) + 3 * ϕ * k0 := by
  have := mix_pos (a := 2 * k0 + kg) (b := 3 * k0) (by positivity) (by positivity) hϕ
  linarith

/-- The branch that returns `k0` at `ϕ = 0` agrees with the formula. -/
private theorem maxwell_eq {k0 kg ϕ : ℝ} (h0 : 0 < k0) (hg : 0 ≤ kg) (hϕ : ϕ ∈ Icc 0 1) :
    maxwell k0 kg ϕ = k0 * ((1 - ϕ) * (2 * k0 + kg) + 3 * ϕ * kg) /
      ((1 - ϕ) * (2 * k0 + kg) + 3 * ϕ * k0) := by
  by_cases h : ϕ = 0
  · have : 2 * k0 + kg ≠ 0 := by positivity
    simp [maxwell, h, this]
  · simp [maxwell, hϕ.1, hϕ.2, h]

/-- Invariant: without gas the magma conducts like the matrix, `k0`, and pure gas like the gas,
`kg`. The gas may be an insulator. -/
theorem maxwell_ends {k0 kg : ℝ} (h0 : 0 < k0) (hg : 0 ≤ kg) :
    maxwell k0 kg 0 = k0 ∧ maxwell k0 kg 1 = kg := by
  constructor
  · simp [maxwell]
  · rw [maxwell_eq h0 hg (by norm_num)]; field_simp; ring

theorem maxwell_ends_witness : ∃ k0 kg : ℝ, 0 < k0 ∧ 0 ≤ kg := ⟨1.5, 0.1, by norm_num⟩

/-- The first form of the Maxwell equation in the docstring of `Maxwell_Conductivity`, with
`m = kg / k0` and `β = 3 (1 - m) / (2 + m)`. The code uses the second form; the first is undefined
at `m = 1`. -/
theorem maxwell_first_form {k0 kg ϕ : ℝ} (h0 : 0 < k0) (hg : 0 ≤ kg) (hne : kg ≠ k0)
    (hϕ : ϕ ∈ Icc 0 1) :
    let m := kg / k0
    let β := 3 * (1 - m) / (2 + m)
    maxwell k0 kg ϕ / k0 =
      ((1 - ϕ) * (1 - m) + m * β * ϕ) / ((1 - ϕ) * (1 - m) + β * ϕ) := by
  intro m β
  have hd := maxwell_den_pos h0 hg hϕ
  have h2 : 0 < 2 * k0 + kg := by positivity
  have hm : k0 - kg ≠ 0 := sub_ne_zero.2 hne.symm
  have e1 : (1 - ϕ) * (1 - m) + m * β * ϕ = (k0 - kg) / (k0 * (2 * k0 + kg)) *
      ((1 - ϕ) * (2 * k0 + kg) + 3 * ϕ * kg) := by simp only [m, β]; field_simp
  have e2 : (1 - ϕ) * (1 - m) + β * ϕ = (k0 - kg) / (k0 * (2 * k0 + kg)) *
      ((1 - ϕ) * (2 * k0 + kg) + 3 * ϕ * k0) := by simp only [m, β]; field_simp
  rw [e1, e2, mul_div_mul_left _ _ (by positivity), maxwell_eq h0 hg hϕ]
  field_simp

theorem maxwell_first_form_witness :
    ∃ k0 kg ϕ : ℝ, 0 < k0 ∧ 0 ≤ kg ∧ kg ≠ k0 ∧ ϕ ∈ Icc 0 1 := ⟨1.5, 0.1, 0.3, by norm_num⟩

/-- The docstring of `Maxwell_Conductivity`: the form used "stays finite at `m = 1`". Bubbles that
conduct like the matrix change nothing. -/
theorem maxwell_equal {k0 ϕ : ℝ} (h0 : 0 < k0) (hϕ : ϕ ∈ Icc 0 1) : maxwell k0 k0 ϕ = k0 := by
  have := maxwell_den_pos h0 h0.le hϕ
  rw [maxwell_eq h0 h0.le hϕ, mul_div_cancel_right₀ _ this.ne']

theorem maxwell_equal_witness : ∃ k0 ϕ : ℝ, 0 < k0 ∧ ϕ ∈ Icc 0 1 := ⟨1.5, 0.3, by norm_num⟩

/-- The docstring of `Maxwell_Conductivity`: "For `k_gas < k0` it is the Hashin–Shtrikman upper
bound". That bound is `k0 + ϕ / (1 / (kg - k0) + (1 - ϕ) / (3 k0))`, for inclusions of volume
fraction `ϕ` in the better conductor. -/
theorem maxwell_hashin_shtrikman {k0 kg ϕ : ℝ} (hg : 0 ≤ kg) (hlt : kg < k0) (hϕ : ϕ ∈ Icc 0 1) :
    maxwell k0 kg ϕ = k0 + ϕ / (1 / (kg - k0) + (1 - ϕ) / (3 * k0)) := by
  have h0 : 0 < k0 := hg.trans_lt hlt
  have hd := maxwell_den_pos h0 hg hϕ
  have hm : kg - k0 ≠ 0 := (sub_neg.2 hlt).ne
  have e : 1 / (kg - k0) + (1 - ϕ) / (3 * k0) =
      ((1 - ϕ) * (2 * k0 + kg) + 3 * ϕ * k0) / (3 * k0 * (kg - k0)) := by field_simp; ring
  rw [e, maxwell_eq h0 hg hϕ, div_div_eq_mul_div, div_eq_iff hd.ne', add_mul,
    div_mul_cancel₀ _ hd.ne']
  ring

theorem maxwell_hashin_shtrikman_witness : ∃ k0 kg ϕ : ℝ, 0 ≤ kg ∧ kg < k0 ∧ ϕ ∈ Icc 0 1 :=
  ⟨1.5, 0.1, 0.3, by norm_num⟩

/-- The conductivity manual: "the bubbles lower the magma conductivity". It falls strictly with the
gas fraction when the gas conducts less than the matrix, and rises when it conducts better. With
`maxwell_ends`, it stays between the two. -/
theorem maxwell_monotone {k0 kg : ℝ} (h0 : 0 < k0) (hg : 0 ≤ kg) :
    (kg < k0 → StrictAntiOn (maxwell k0 kg) (Icc 0 1)) ∧
      (k0 < kg → StrictMonoOn (maxwell k0 kg) (Icc 0 1)) := by
  constructor <;> intro h x hx y hy hxy
  · rw [maxwell_eq h0 hg hx, maxwell_eq h0 hg hy,
      div_lt_div_iff₀ (maxwell_den_pos h0 hg hy) (maxwell_den_pos h0 hg hx)]
    have : 0 < k0 * (3 * (2 * k0 + kg) * (k0 - kg) * (y - x)) := by
      have := sub_pos.2 h; have := sub_pos.2 hxy; positivity
    linarith
  · rw [maxwell_eq h0 hg hx, maxwell_eq h0 hg hy,
      div_lt_div_iff₀ (maxwell_den_pos h0 hg hx) (maxwell_den_pos h0 hg hy)]
    have : 0 < k0 * (3 * (2 * k0 + kg) * (kg - k0) * (y - x)) := by
      have := sub_pos.2 h; have := sub_pos.2 hxy; positivity
    linarith

theorem maxwell_monotone_witness : ∃ k0 kg : ℝ, 0 < k0 ∧ 0 ≤ kg := ⟨1.5, 0.1, by norm_num⟩

/-- Invariant: the conductivity is continuous in the gas fraction, also at `ϕ = 0`, where Julia
returns `k0` without evaluating the gas law. -/
theorem maxwell_continuousOn {k0 kg : ℝ} (h0 : 0 < k0) (hg : 0 ≤ kg) :
    ContinuousOn (maxwell k0 kg) (Icc 0 1) := by
  refine ContinuousOn.congr ?_ fun ϕ hϕ => maxwell_eq h0 hg hϕ
  exact ContinuousOn.div (by fun_prop) (by fun_prop) fun ϕ hϕ => (maxwell_den_pos h0 hg hϕ).ne'

theorem maxwell_continuousOn_witness : ∃ k0 kg : ℝ, 0 < k0 ∧ 0 ≤ kg := ⟨1.5, 0.1, by norm_num⟩

end Real

def entries : List Registry.Entry := [
  { thm := ``whittington_default_pos, id := "conductivity-whittington-positive" },
  { thm := ``whittington_default_negative, id := "conductivity-whittington-negative" },
  { thm := ``whittington_default_jump, id := "conductivity-whittington-jump" },
  { thm := ``parameterisedDefault_strictAnti, id := "conductivity-parameterised-decreasing" },
  { thm := ``parameterisedDefault_near_whittington, id := "conductivity-parameterised-fit" },
  { thm := ``tp_formula, id := "conductivity-tp-formula" },
  { thm := ``tp_strictAntiOn, id := "conductivity-tp-decreasing-temperature" },
  { thm := ``tp_strictMono_pressure, id := "conductivity-tp-increasing-pressure" },
  { thm := ``moitra_default_pos, id := "conductivity-moitra-positive" },
  { thm := ``moitra_default_jump, id := "conductivity-moitra-jump" },
  { thm := ``moitraLaw_jump, id := "conductivity-moitra-default-jump" },
  { thm := ``moitra_default_extrapolated, id := "conductivity-moitra-extrapolated" },
  { thm := ``moitraSmoothed_formula, id := "conductivity-smoothed-formula" },
  { thm := ``moitraSmoothed_continuousOn, id := "conductivity-smoothed-continuous" },
  { thm := ``moitraSmoothed_near_stepped, id := "conductivity-smoothed-near-stepped" },
  { thm := ``iapws_formula, id := "conductivity-iapws-formula" },
  { thm := ``iapws_default_pos, id := "conductivity-iapws-positive" },
  { thm := ``iapws_default_dilute, id := "conductivity-iapws-dilute" },
  { thm := ``iapws_homogeneous, id := "conductivity-iapws-homogeneous" },
  { thm := ``gasMixture_mean, id := "conductivity-gas-mean" },
  { thm := ``gasMixture_ends, id := "conductivity-gas-ends" },
  { thm := ``gasMixture_monotone, id := "conductivity-gas-monotone" },
  { thm := ``maxwell_ends, id := "conductivity-maxwell-ends" },
  { thm := ``maxwell_first_form, id := "conductivity-maxwell-first-form" },
  { thm := ``maxwell_equal, id := "conductivity-maxwell-equal" },
  { thm := ``maxwell_hashin_shtrikman, id := "conductivity-maxwell-hashin-shtrikman" },
  { thm := ``maxwell_monotone, id := "conductivity-maxwell-monotone" },
  { thm := ``maxwell_continuousOn, id := "conductivity-maxwell-continuous" }]

end GeoParamsSpec.Conductivity

end
