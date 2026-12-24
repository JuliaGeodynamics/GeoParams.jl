import GeoParamsSpec

/-! Golden vectors of radioactive and shear heating, written by
`lake env lean --run Golden/Heating.lean <directory>`. -/

open GeoParamsSpec Heating

/-- `n` numbers of magnitude 1 with both signs, which differ between seeds -/
def numbers (seed n : Nat) : Fin n → Float := fun i =>
  let k := (seed * 37 + i.val * 53 + seed * i.val * 11) % 101
  (k.toFloat - 40.0) / 32.0

def pad (l : List Float) : List Float := l ++ List.replicate (9 - l.length) 0.0

/-- Law 1 is `ExpDepthDependentRadioactiveHeat` with `H_0`, `h_r`, `z_0`, `z` in the first columns. -/
def radioactiveRows : List (List Float) := Id.run do
  let mut rows := []
  for (H0, hr, z0) in [(1e-6, 10e3, 0.0), (2.5e-6, 7.5e3, -1.5e3), (8e-7, 25e3, 5e3)] do
    for z in [-3e3, 0.0, 1.0, 5e3, 1e4, 4.2e4, 1.5e5] do
      rows := rows ++ [[1.0, 0.0, hr] ++ pad [H0, z0, z] ++ pad [] ++ pad [] ++
        [radioactive H0 hr z0 z]]
  return rows

/-- `compute_shearheating` for tuples of `n` numbers: law 2 without and law 3 with `ε_el`. -/
def shearRows (n : Nat)
    (W : (Fin n → Float) → (Fin n → Float) → Option (Fin n → Float) → Float) :
    List (List Float) := Id.run do
  let mut rows := []
  for X in [0.0, 0.7, 1.0] do
    for seed in [1, 2, 3, 4] do
      let τ := numbers seed n
      let ε := numbers (seed + 10) n
      let e := numbers (seed + 20) n
      let inputs := pad (List.ofFn τ) ++ pad (List.ofFn ε)
      rows := rows ++ [
        [2.0, n.toFloat, X] ++ inputs ++ pad [] ++ [shearHeating X (W τ ε none)],
        [3.0, n.toFloat, X] ++ inputs ++ pad (List.ofFn e) ++ [shearHeating X (W τ ε (some e))]]
  return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  let columns := fun (s : String) => (List.range 9).map fun i => s ++ toString (i + 1)
  IO.FS.writeFile (dir / "Heating.csv") <|
    csv (["law", "n", "p"] ++ columns "a" ++ columns "b" ++ columns "c" ++ ["value"])
      (radioactiveRows ++ shearRows 3 shearVoigt2 ++ shearRows 4 shearSum ++
        shearRows 6 shearVoigt3 ++ shearRows 9 shearSum)
