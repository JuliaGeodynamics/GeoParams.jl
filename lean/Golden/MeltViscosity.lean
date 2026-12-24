import GeoParamsSpec

/-! Golden vectors of the melt viscosities, written by
`lake env lean --run Golden/MeltViscosity.lean <directory>`. -/

open GeoParamsSpec MeltViscosity

/-- Parameter sets of `LinearMeltViscosity`: the default basalt, the rhyolite of the docstring, and
others, one with `B < 0`. -/
def linearSets : List (Float × Linear Float) :=
  [(1.0, ⟨-9.6012, 13374.0, 307.8043, 1.0⟩),
    (2.0, ⟨-8.159, 24050.0, -430.9606, 1.0⟩),
    (3.0, ⟨-3.0, 5000.0, 600.0, 250.0⟩),
    (4.0, ⟨2.0, -500.0, 100.0, 1e3⟩)]

/-- Parameter sets of `GiordanoMeltViscosity`: the default, an intermediate melt, a rhyolite, and one
with other molar weights, coefficients and scaling viscosity, whose `AT < -6` brings the floor above
the pole. -/
def giordanoSets : List (Float × Giordano Float) :=
  let d : Giordano Float := defaultGiordano
  [(1.0, d),
    (2.0, { d with oxd := ![62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0], η0 := 1e15 }),
    (3.0, { d with oxd := ![76.38, 0.06, 11.59, 1.03, 0.36, 3.25, 2.44, 4.66, 3.0] }),
    (4.0, { oxd := ![40.0, 2.0, 10.0, 12.0, 15.0, 9.0, 3.0, 1.0, 0.0]
            MW := fun i => 50.0 + 5.0 * i.val.toFloat
            bb := fun i => d.bb i * 1.1
            cc := fun i => d.cc i * 0.9
            AT := -12.0
            η0 := 20.0 })]

/-- The viscosity, both conversions, at `τ = 1e6` and `ε = 1e-5`, and both derivatives. -/
def results (l : Law Float) : List Float :=
  [l.η, l.εII 1e6, l.τII 1e-5, l.dεII_dτII 1e6, l.dτII_dεII 1e-5]

/-- Laws 1 `LinearMeltViscosity` and 2 `GiordanoMeltViscosity`; the parameter sets are listed in
`test/test_LeanMeltViscosity.jl`. `mH2O = -1` stands for the stored water content; the linear law has
none. `B` and `pole` are `BT` and `CT` for the composition used. The temperatures lie on both sides
of the poles, below which the results are `NaN`, and reach the floor of law 2 with `AT < -6`. -/
def meltViscosityCSV : String :=
  csv ["law", "set", "mH2O", "T", "B", "pole", "eta", "eps", "tau", "deps", "dtau"] <| Id.run do
    let mut rows := []
    for (set, p) in linearSets do
      for T in [150.0, p.T0, 700.0, 873.15, 1273.15, 1473.0, 1900.0] do
        rows := rows ++ [[1.0, set, -1.0, T, p.B, p.T0] ++ results (.linear p T)]
    for (set, p) in giordanoSets do
      for m in [-1.0, 0.0, 0.01, 0.045, 1.0] do
        let mH2O := if m == -1.0 then p.oxd 8 / 100 else m
        let w := p.composition mH2O
        for T in [150.0, p.CT w, 873.15, 1273.15, 1473.0, 1900.0, 2600.0] do
          rows := rows ++ [[2.0, set, m, T, p.BT w, p.CT w] ++ results (.giordano p T mH2O)]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "MeltViscosity.csv") meltViscosityCSV
