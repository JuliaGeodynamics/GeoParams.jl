import GeoParamsSpec

/-! Golden vectors of the permeability laws, written by
`lake env lean --run Golden/Permeability.lean <directory>`. -/

open GeoParamsSpec Permeability

/-- Permeabilities of the laws 1 `HazenPermeability`, 2 `PowerLawPermeability` and
3 `CarmanKozenyPermeability` at the porosity `ϕ`, which `HazenPermeability` does not read. Parameter
set 1 holds the GeoParams defaults; the others are listed in `test/test_LeanPermeability.jl`. They
reach every branch of `pow_check` and `fastpow`: unit base, exponents 1 and 0, integer and other
exponents, and zero porosity. -/
def laws : List (Float × Float × (Float → Float)) :=
  [(1.0, 1.0, fun _ => hazen 1.0 1e-4),
    (1.0, 2.0, fun _ => hazen 6.5e-4 2.5e-3),
    (1.0, 3.0, fun _ => hazen 0.0 1e-4),
    (2.0, 1.0, powerLaw ⟨1.0, 1e-12, 1e-2, 3.0⟩),
    (2.0, 2.0, powerLaw ⟨2.0, 3e-11, 0.3, 2.5⟩),
    (2.0, 3.0, powerLaw ⟨0.5, 1e-10, 0.05, 1.0⟩),
    (2.0, 4.0, powerLaw ⟨2.0, 1e-13, 0.2, 0.0⟩),
    (2.0, 5.0, powerLaw ⟨0.0, 1e-12, 1e-2, 3.0⟩),
    (3.0, 1.0, carmanKozeny ⟨1.0, 1e-2, 3.0⟩),
    (3.0, 2.0, carmanKozeny ⟨2e-10, 0.3, 2.5⟩),
    (3.0, 3.0, carmanKozeny ⟨1e-13, 0.05, 1.0⟩),
    (3.0, 4.0, carmanKozeny ⟨1e-13, 0.2, 0.0⟩),
    (3.0, 5.0, carmanKozeny ⟨0.0, 0.2, 2.0⟩)]

def permeabilityCSV : String :=
  csv ["law", "set", "phi", "value"] <| laws.flatMap fun (law, set, k) =>
    [0.0, 1e-4, 1e-2, 0.05, 0.2, 0.3, 0.45, 1.0].map fun ϕ => [law, set, ϕ, k ϕ]

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "Permeability.csv") permeabilityCSV
