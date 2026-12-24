import GeoParamsSpec

/-! Golden vectors of the equations of state, written by
`lake env lean --run Golden/EquationOfState.lean <directory>`. -/

open GeoParamsSpec EquationOfState

/-- Densities of the laws 1 `IdealGas_Density`, 2 `RedlichKwong_Density`,
3 `HalbachChatterjee_Density` and 4 `Melt_DensityX` at `x = P`, `y = T` and `z = mH2O`, which only
`Melt_DensityX` reads. `z = -1` stands for the stored water content. Parameter set 1 holds the
GeoParams defaults; the others are listed in `test/test_LeanEquationOfState.jl`. -/
def laws : List (Float × Float × (Float → Float → Float → Float)) :=
  let melt o w := fun P T z => if z == -1.0 then meltDefaultWater o w P T else melt o w P T z
  let other : Oxides Float :=
    { MW := fun i => 0.05 + 0.01 * i.val.toFloat
      MV := fun i => 2e-5 + 1e-6 * i.val.toFloat
      dVdT := fun i => 1e-9 * i.val.toFloat
      dVdP := fun i => -1e-16 * i.val.toFloat
      Tref := fun i => 1500.0 + 10.0 * i.val.toFloat
      P0 := 2e5 }
  let rhyolite : Fin 9 → Float := ![62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0]
  [(1.0, 1.0, fun P T _ => idealGas 461.5 P T),
    (1.0, 2.0, fun P T _ => idealGas 188.9 P T),
    (2.0, 1.0, fun P T _ => redlichKwong (-112.528) 127.811 112.04 273.15 1.0 1e5 1e3 P T),
    (2.0, 2.0, fun P T _ => redlichKwong (-100.0) 120.0 110.0 300.0 2.0 2e5 900.0 P T),
    (3.0, 1.0, fun P T _ => halbachChatterjee 1.0 1e5 1e3 P T),
    (3.0, 2.0, fun P T _ => halbachChatterjee 1.8 101325.0 900.0 P T),
    (4.0, 1.0, melt defaultOxides defaultComposition),
    (4.0, 2.0, melt defaultOxides rhyolite),
    (4.0, 3.0, melt other rhyolite),
    (4.0, 4.0, melt defaultOxides ![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0])]

/-- Law 5 is `largest_cubic_root(c, d)` at `x = c`, `y = d`; laws 6 and 7 are its partial
derivatives with respect to `c` and `d`, where the root is simple. The coefficients cover one and
three real roots, both signs of the depressed constant term, and the triple root. -/
def cubicRows : List (List Float) := Id.run do
  let mut rows := [[5.0, 1.0, 1.0 / 3.0, 1.0 / 27.0, 0.0, largestCubicRoot (1.0 / 3.0) (1.0 / 27.0)]]
  for c in [-2.0, -0.1, 0.0, 0.1, 0.24, 0.5, 3.0] do
    for d in [-1.0, -0.01, 0.0, 0.01, 0.2, 5.0] do
      rows := rows ++ [[5.0, 1.0, c, d, 0.0, largestCubicRoot c d],
        [6.0, 1.0, c, d, 0.0, largestCubicRootD c d 1.0 0.0],
        [7.0, 1.0, c, d, 0.0, largestCubicRootD c d 0.0 1.0]]
  return rows

def equationOfStateCSV : String :=
  csv ["law", "set", "x", "y", "z", "value"] <| Id.run do
    let mut rows := cubicRows
    for (law, set, ρ) in laws do
      for P in [-1e5, 0.0, 1.0, 1e5, 1e7, 2.77e7, 2.78e7, 1e8, 4e8, 3e9] do
        let cold := if law == 3.0 then [-300.0, 0.0] else []
        for T in cold ++ [250.0, 273.15, 640.0, 673.0, 873.15, 1173.15, 1473.15, 1900.0] do
          for z in (if law == 4.0 then [-1.0, -0.05, 0.0, 0.05] else [0.0]) do
            rows := rows ++ [[law, set, P, T, z, ρ P T z]]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "EquationOfState.csv") equationOfStateCSV
