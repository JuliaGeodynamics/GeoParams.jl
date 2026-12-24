import GeoParamsSpec

/-! Golden vectors of `ArrheniusType` and `PowerlawViscous`, written by
`lake env lean --run Golden/SimpleViscous.lean <directory>`. -/

open GeoParamsSpec SimpleViscous

/-- Set 1 holds the GeoParams defaults; the others are listed in `test/test_LeanSimpleViscous.jl`.
Each set comes with its stresses, strain rates and temperatures. -/
def arrhenius : List (Float × Arrhenius.Params Float × List Float × List Float × List Float) :=
  [(1.0, ⟨1.0, 23.03, 1.0, 1.0⟩, [0.0, 0.3, 1.0, 40.0], [0.0, 0.5, 2.0, 1e3], [0.0, 0.4, 1.0, 1.7]),
    (2.0, ⟨1e20, 6e4, 0.0, 1273.0⟩, [0.0, 1e5, 1e8], [0.0, 1e-16, 1e-12], [900.0, 1273.0, 1650.0]),
    (3.0, ⟨5e2, 1.1e4, -400.0, 1400.0⟩, [1.0, 1e5], [1e-8, 1e-2], [800.0, 1400.0, 1700.0]),
    (4.0, ⟨3e19, 0.0, 10.0, 0.0⟩, [1e6], [1e-14], [300.0, 1500.0])]

/-- The exponents reach every branch of `pow_check` and `fastpow` in the four functions. -/
def powerlaw : List (Float × Powerlaw.Params Float × List Float × List Float) :=
  [(1.0, ⟨1e18, 2.0, 1e-15⟩, [0.0, 1.0, 1e3, 1e8], [0.0, 1e-20, 1e-15, 3e-13]),
    (2.0, ⟨1e22, 0.3, 1e-14⟩, [0.0, 1e5, 1e8, 7e8], [0.0, 1e-18, 1e-14, 1e-12]),
    (3.0, ⟨3e19, 1.0, 2e-15⟩, [0.0, 1e6], [0.0, 1e-14]),
    (4.0, ⟨10.0, 2.3, 1.0⟩, [0.0, 1.0, 10.0, 250.0], [0.0, 0.2, 1.0, 6.0]),
    (5.0, ⟨1e18, 30.0, 1e-15⟩, [1e2, 1e6], [5e-16, 3e-15])]

/-- Column `kind`: 1 `compute_εII`, 2 `compute_τII`, 3 `dεII_dτII`, 4 `dτII_dεII` at the invariant
`x`. Derivatives that are infinite at `x = 0` are left out. -/
def simpleViscousCSV : String :=
  csv ["law", "set", "kind", "x", "T", "value"] <|
    (arrhenius.flatMap fun (set, p, τs, εs, Ts) => Ts.flatMap fun T =>
      (τs.flatMap fun τ => [[1.0, set, 1.0, τ, T, Arrhenius.εII p τ T],
        [1.0, set, 3.0, τ, T, Arrhenius.dεII_dτII p τ T]]) ++
      (εs.flatMap fun ε => [[1.0, set, 2.0, ε, T, Arrhenius.τII p ε T],
        [1.0, set, 4.0, ε, T, Arrhenius.dτII_dεII p ε T]])) ++
    ((powerlaw.flatMap fun (set, p, τs, εs) =>
      (τs.flatMap fun τ => [[2.0, set, 1.0, τ, 0.0, Powerlaw.εII p τ],
        [2.0, set, 3.0, τ, 0.0, Powerlaw.dεII_dτII p τ]]) ++
      (εs.flatMap fun ε => [[2.0, set, 2.0, ε, 0.0, Powerlaw.τII p ε],
        [2.0, set, 4.0, ε, 0.0, Powerlaw.dτII_dεII p ε]])).filter fun row =>
          row.all Float.isFinite)

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "SimpleViscous.csv") simpleViscousCSV
