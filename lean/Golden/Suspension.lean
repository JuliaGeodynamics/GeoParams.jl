import GeoParamsSpec

/-! Golden vectors of the suspension laws, written by
`lake env lean --run Golden/Suspension.lean <directory>`. -/

open GeoParamsSpec Suspension

/-- The relative viscosities, numbered as in `test/test_LeanSuspension.jl`. Laws 2, 6 and 9 are the
GeoParams defaults, and law 1 is `nothing`. -/
def laws : List (Float × Law Float) :=
  [(1.0, .none), (2.0, .roscoe (1.0 / 1.35) 2.5), (3.0, .roscoe 0.58 2.32),
    (4.0, .roscoe (muellerPacking 1.0) 2.0), (5.0, .ishiiZuber), (6.0, .mader 1e-4 0.3),
    (7.0, .mader 2e-3 0.05), (8.0, .roscoe (muellerPacking 9.17) 2.0),
    (9.0, .vona (muellerPacking 6.5) 0.06 1.0), (10.0, .vona (muellerPacking 1.0) 0.3 0.1)]

/-- Relative viscosity, logarithmic slope and fluidity at volume fraction `phi` and rate `x`: the capillary
number of laws 6 and 7, the shear rate of laws 9 and 10. The other laws do not depend on it. -/
def relativeViscosityCSV : String :=
  csv ["law", "phi", "x", "eta", "slope", "fluidity"] <| Id.run do
    let mut rows := []
    for (i, f) in laws do
      for ϕ in [-0.1, 0.0, 1e-6, 0.05, 0.2, 0.31, 0.45, 0.57, 0.7, 1.0, 1.05] do
        for x in (if i < 6.0 || i == 8.0 then [0.0]
            else [-0.5, 0.0, 1e-40, 1e-20, 1e-5, 0.02, 0.5, 1.0, 3.0, 1e4]) do
          rows := rows ++ [[i, ϕ, x, f.η ϕ x, f.slope ϕ x, f.fluidity ϕ]]
    return rows

/-- Melt 1 is `LinearViscous(; η = 1e5Pa * s)`. Melt 2 is the dislocation creep law of
`test/test_LeanSuspension.jl` at `T = 1400`, `P = 1e8`, `f = 1`. -/
def melts : List (Float × Melt Float) :=
  let η := 1e5
  let p : Dislocation.Params Float := ⟨3.5, 0.0, 1e-16, 3e5, 1e-5, 8.3145, Float.sqrt 3.0, 2.0 / Float.sqrt 3.0⟩
  let (T, P, f) := (1400.0, 1e8, 1.0)
  [(1.0, ⟨fun ε => 2.0 * η * ε, fun _ => 2.0 * η, fun τ => τ / η / 2.0, fun _ => 1.0 / η / 2.0⟩),
    (2.0, ⟨fun ε => Dislocation.τII p ε T P f, fun ε => Dislocation.dτII_dεII p ε T P f,
      fun τ => Dislocation.εII p τ T P f, fun τ => Dislocation.dεII_dτII p τ T P f⟩)]

/-- Stress and its derivative at strain rate `eps`, and at that stress the strain rate, or -1 for
relative viscosities that depend on the strain rate, and its derivative. -/
def suspensionCSV : String :=
  csv ["crystals", "bubbles", "melt", "eps", "phi_x", "phi_gas", "tau", "dtau", "rate", "drate"] <|
    Id.run do
      let rateIndependent (i : Float) := i < 6.0 || i == 8.0
      let mut rows := []
      for (i, c) in laws do
        for (j, g) in laws do
          if i == 6.0 || i == 7.0 || i == 3.0 || i == 8.0 then continue
          if j == 9.0 || j == 10.0 || j == 2.0 || j == 4.0 || j == 8.0 then continue
          for (k, m) in melts do
            for ε in [1e-14, 1e-6, 1e-2, 0.3, 20.0] do
              -- without a crystal law, also crystals without melt, and bubbles that do not change the
              -- viscosity in fractions that sum to 1 within rounding
              let filled := if i == 1.0 then [(1.0, 0.0)] ++ (if j == 1.0 then [(0.9, 0.1)] else []) else []
              for (ϕx, ϕg) in [(0.0, 0.0), (0.2, 0.0), (0.0, 0.3), (0.15, 0.1), (0.3, 0.35)] ++ filled do
                let τ := τII c g m ε ϕx ϕg
                let inverse := if rateIndependent i && rateIndependent j then
                  [εII c g m τ ϕx ϕg, dεII_dτII c g m τ ϕx ϕg] else [-1.0, dεII_dτII_rate c g m τ ε ϕx ϕg]
                rows := rows ++ [[i, j, k, ε, ϕx, ϕg, τ, dτII_dεII c g m ε ϕx ϕg] ++ inverse]
      return rows

/-- Volume fraction of bubbles in the bubbly melt: the quotient, the fractions without melt, and fractions
whose sum exceeds 1 by less and by more than the allowance. -/
def bubbleFractionCSV : String :=
  csv ["phi_x", "phi_gas", "phi_b"] <|
    [(0.0, 0.0), (0.0, 1.0), (0.3, 0.35), (0.9, 0.05), (1.0, 0.0), (0.9, 0.1), (0.3, 0.7), (1.0, 5e-16),
      (0.7, 0.3 + 5e-16), (0.9, 0.1 + 5e-15), (0.7, 0.4)].map fun (ϕx, ϕg) => [ϕx, ϕg, bubbleFraction ϕx ϕg]

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "RelativeViscosity.csv") relativeViscosityCSV
  IO.FS.writeFile (dir / "Suspension.csv") suspensionCSV
  IO.FS.writeFile (dir / "BubbleFraction.csv") bubbleFractionCSV
