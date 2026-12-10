module

public import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Drucker–Prager cap plasticity

Specification of the cohesion-proportional tensile-strength scaling and cap
mode-switch pressure in `src/Plasticity/DruckerPragerCap.jl`.
-/

@[expose] public section

namespace GeoParamsSpec.DruckerPragerCap

/-- Tensile strength after scaling with effective cohesion. -/
noncomputable def softenedTensileStrength (C₀ pT Ceff : ℝ) : ℝ :=
  if C₀ = 0 then pT else pT * (Ceff / C₀)

/-- Scaling preserves the tensile-strength/cohesion ratio. -/
theorem softenedTensileStrength_ratio {C₀ pT Ceff : ℝ}
    (hC₀ : C₀ ≠ 0) (hCeff : Ceff ≠ 0) :
    softenedTensileStrength C₀ pT Ceff / Ceff = pT / C₀ := by
  rw [softenedTensileStrength, ite_eq_right hC₀]
  field_simp [hC₀, hCeff]

/-- Zero reference cohesion avoids division and preserves the input tensile strength. -/
theorem softenedTensileStrength_zero (pT Ceff : ℝ) :
    softenedTensileStrength 0 pT Ceff = pT := by
  simp [softenedTensileStrength]

/-- Julia helper `_soften_cap_cohesion`: soften cohesion, apply its perturbation,
then scale tensile strength by the effective/original cohesion ratio. -/
noncomputable def softenedCapStrengths (C₀ pT Csoft perturbationC : ℝ) : ℝ × ℝ :=
  let Ceff := Csoft * perturbationC
  (Ceff, softenedTensileStrength C₀ pT Ceff)

/-- The helper preserves `pT/C` when both reference and effective cohesion are nonzero. -/
theorem softenedCapStrengths_ratio {C₀ pT Csoft perturbationC : ℝ}
    (hC₀ : C₀ ≠ 0) (hCeff : Csoft * perturbationC ≠ 0) :
    (softenedCapStrengths C₀ pT Csoft perturbationC).2 /
      (softenedCapStrengths C₀ pT Csoft perturbationC).1 = pT / C₀ := by
  exact softenedTensileStrength_ratio hC₀ hCeff

/-- Cap branch-switch pressure `pT (1 + sin α) + C cos ϕ cos α`,
where `tan α = sin ϕ`. -/
noncomputable def modeSwitchPressure (sinϕ cosϕ C pT : ℝ) : ℝ :=
  let k := sinϕ
  let c := C * cosϕ
  let a := Real.sqrt (1 + k ^ 2)
  let cosa := 1 / a
  let sina := k * cosa
  let py := (pT + c * cosa) / (1 - sina)
  let Ry := py - pT
  py - Ry * sina

/-- Scaling cohesion and tensile strength together scales the cap switch pressure equally. -/
theorem modeSwitchPressure_homogeneous (sinϕ cosϕ C pT r : ℝ) :
    modeSwitchPressure sinϕ cosϕ (r * C) (r * pT) =
      r * modeSwitchPressure sinϕ cosϕ C pT := by
  simp only [modeSwitchPressure]
  ring

end GeoParamsSpec.DruckerPragerCap

end
