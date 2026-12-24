import GeoParamsSpec

/-! Golden vectors of `MeltWeakening`, written by
`lake env lean --run Golden/MeltWeakening.lean <directory>`. -/

open GeoParamsSpec MeltWeakening

/-- The wrapped laws with their exponents `α`, stresses and strain rates, as listed in
`test/test_LeanMeltWeakening.jl`: two power laws, an Arrhenius-type viscosity at 1500 K, dislocation
creep at 1500 K and 1 GPa, and a weakened power law, which is wrapped twice. -/
def laws : List (Float × Law Float × Float × List Float × List Float) :=
  let arrhenius : SimpleViscous.Arrhenius.Params Float := ⟨1e20, 6e4, 0.0, 1273.0⟩
  let dislocation : Dislocation.Params Float :=
    ⟨3.5, 0.0, 1.1e-16, 5.3e5, 1.4e-5, 8.3145, Float.sqrt 3.0, 2.0 / Float.sqrt 3.0⟩
  let thinning := powerlaw ⟨1e22, 0.3, 1e-14⟩
  let τs := [1e5, 3e7]
  let εs := [1e-16, 2e-13]
  [(1.0, powerlaw ⟨1e18, 2.0, 1e-15⟩, 26.0, τs, εs),
    (2.0, thinning, 31.0, τs, εs),
    (3.0, ⟨fun τ _ => SimpleViscous.Arrhenius.εII arrhenius τ 1500.0,
      fun ε _ => SimpleViscous.Arrhenius.τII arrhenius ε 1500.0,
      fun τ _ => SimpleViscous.Arrhenius.dεII_dτII arrhenius τ 1500.0,
      fun ε _ => SimpleViscous.Arrhenius.dτII_dεII arrhenius ε 1500.0⟩, 0.0, τs, εs),
    (4.0, ⟨fun τ _ => Dislocation.εII dislocation τ 1500.0 1e9 1.0,
      fun ε _ => Dislocation.τII dislocation ε 1500.0 1e9 1.0,
      fun τ _ => Dislocation.dεII_dτII dislocation τ 1500.0 1e9 1.0,
      fun ε _ => Dislocation.dτII_dεII dislocation ε 1500.0 1e9 1.0⟩, 31.0, τs, εs),
    (5.0, weakened thinning 26.0, 4.5, τs, εs)]

/-- Column `kind`: 1 `compute_εII`, 2 `compute_τII`, 3 `dεII_dτII`, 4 `dτII_dεII` at the invariant
`x`. -/
def meltWeakeningCSV : String :=
  csv ["law", "kind", "x", "phi", "value"] <| laws.flatMap fun (i, law, a, τs, εs) =>
    [0.0, 0.02, 0.12, 0.3].flatMap fun ϕ =>
      (τs.flatMap fun τ => [[i, 1.0, τ, ϕ, εII law a τ ϕ], [i, 3.0, τ, ϕ, dεII_dτII law a τ ϕ]]) ++
      (εs.flatMap fun ε => [[i, 2.0, ε, ϕ, τII law a ε ϕ], [i, 4.0, ε, ϕ, dτII_dεII law a ε ϕ]])

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "MeltWeakening.csv") meltWeakeningCSV
