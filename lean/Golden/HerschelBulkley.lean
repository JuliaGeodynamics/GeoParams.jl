import GeoParamsSpec

/-! Golden vectors of Herschel–Bulkley creep, written by
`lake env lean --run Golden/HerschelBulkley.lean <directory>`. -/

open GeoParamsSpec HerschelBulkley

/-- Parameter set 1 holds the GeoParams defaults; the others are listed in
`test/test_LeanHerschelBulkley.jl`. Set 2 has `ηT / η0` from 1e-10 to 1e10 over the temperatures
below, set 3 is a laboratory-scale fluid, sets 4 and 5 have `n = 1` and `n < 1`. -/
def sets : List (Float × Params Float) :=
  [(1.0, ⟨3.0, 1e24, 1e8, 1e20, 0.0, 1273.0⟩),
    (2.0, ⟨3.5, 1e24, 1e8, 1e20, 63772.0, 1273.0⟩),
    (3.0, ⟨2.0, 1e5, 100.0, 50.0, 1000.0, 300.0⟩),
    (4.0, ⟨1.0, 1e23, 5e7, 1e21, 2e4, 1400.0⟩),
    (5.0, ⟨0.5, 1e22, 1e7, 1e19, -1e3, 1000.0⟩)]

/-- `x` is the strain rate in units of `τ0 / (2 η0)`. -/
def herschelBulkleyCSV : String :=
  csv ["set", "eps", "T", "tau", "eta"] <| Id.run do
    let mut rows := []
    for (i, p) in sets do
      for x in [0.0, 1e-12, 1e-4, 0.03, 0.5, 1.0, 3.0, 10.0, 1e3, 1e7] do
        for T in [900.0, 1273.0, 1600.0, 2200.0] do
          let ε := x * (p.τ0 / (2.0 * p.η0))
          rows := rows ++ [[i, ε, T, τII p ε T, viscosity p ε T]]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "HerschelBulkley.csv") herschelBulkleyCSV
