import GeoParamsSpec

/-! Golden vectors of the density mixtures, written by
`lake env lean --run Golden/Mixtures.lean <directory>`. -/

open GeoParamsSpec Mixtures

/-- Densities at `P`, `T` and the fractions `x`, `y`, which are `ϕ` for the law 4
`MeltDependent_Density` and `ϕ_gas`, `ϕ_x` for the law 7 `ThreePhase_Density`. The other laws, which
do not read `x` and `y`, are 1 `PT_Density`, 2 `Compressible_Density`, 3 `T_Density`,
5 `BubbleFlow_Density` and 6 `GasPyroclast_Density`. Parameter set 1 holds the GeoParams defaults;
the others are listed in `test/test_LeanMixtures.jl`. -/
def laws : List (Float × Float × (Float → Float → Float → Float → Float)) :=
  let const ρ : Law Float := fun _ _ => ρ
  let gas := EquationOfState.idealGas 461.5
  let rock := ptDensity 2700.0 2e-5 5e-11 300.0 1e5
  let liquid : Law Float := fun P _ => compressible 2300.0 1e-10 1e5 P
  let warm : Law Float := fun _ T => tDensity 2400.0 6e-5 1200.0 T
  [(1.0, 1.0, fun P T _ _ => ptDensity 2900.0 3e-5 1e-9 273.15 0.0 P T),
    (1.0, 2.0, fun P T _ _ => rock P T),
    (2.0, 1.0, fun P _ _ _ => compressible 2900.0 1e-9 0.0 P),
    (2.0, 2.0, fun P T _ _ => liquid P T),
    (3.0, 1.0, fun _ T _ _ => tDensity 2900.0 3e-5 273.15 T),
    (3.0, 2.0, fun P T _ _ => warm P T),
    (4.0, 1.0, fun P T ϕ _ => meltDependent (const 2900.0) (const 2200.0) P T ϕ),
    (4.0, 2.0, fun P T ϕ _ => meltDependent rock liquid P T ϕ),
    (5.0, 1.0, fun P T _ _ => bubbleFlow (const 2200.0) (const 1.0) 0.0 4.1e-6 P T),
    (5.0, 2.0, fun P T _ _ => bubbleFlow (const 2200.0) (const 1.0) 0.05 4.1e-6 P T),
    (5.0, 3.0, fun P T _ _ => bubbleFlow rock warm 0.03 6.4e-6 P T),
    (5.0, 4.0, fun P T _ _ => bubbleFlow liquid (const 20.0) 1.0 8e-5 P T),
    (5.0, 5.0, fun P T _ _ => bubbleFlow (const 2200.0) (const 1.0) 0.05 0.0 P T),
    (5.0, 6.0, fun P T _ _ => bubbleFlow (const 2200.0) (const 1.0) 0.0 0.0 P T),
    (5.0, 7.0, fun P T _ _ => bubbleFlow rock gas 0.05 4.1e-6 P T),
    -- no volatiles, with a gas density that is `NaN` at `P = 0`
    (5.0, 8.0, fun P T _ _ => bubbleFlow rock
      (EquationOfState.halbachChatterjee 1.0 1e5 1e3) 0.0 4.1e-6 P T),
    (6.0, 1.0, fun P T _ _ => gasPyroclast (const 2200.0) (const 1.0) 0.0 0.0 P T),
    (6.0, 2.0, fun P T _ _ => gasPyroclast liquid gas 0.4 0.3 P T),
    (6.0, 3.0, fun P T _ _ => gasPyroclast rock gas 0.0 1.0 P T),
    (6.0, 4.0, fun P T _ _ => gasPyroclast rock gas 1.0 0.5 P T),
    (7.0, 1.0, fun P T g x => threePhase (const 2300.0) (const 2600.0) gas P T g x),
    (7.0, 2.0, fun P T g x => threePhase liquid rock
      (EquationOfState.halbachChatterjee 1.0 1e5 1e3) P T g x)]

/-- Law 8 is `compute_density_ratio` over three phases with the sets 1 of the laws 1, 2 and 3, for
the phase ratios `x`, `y` and `1 - x - y`. Law 9 has the same phases and the ratios `x`, `y` and `y`,
whose sum is not 1. -/
def average (last : Float → Float → Float) (P T x y : Float) : Float :=
  phaseAverage [(x, ptDensity 2900.0 3e-5 1e-9 273.15 0.0 P T),
    (y, compressible 2900.0 1e-9 0.0 P), (last x y, tDensity 2900.0 3e-5 273.15 T)]

def mixturesCSV : String :=
  csv ["law", "set", "P", "T", "x", "y", "value"] <| Id.run do
    let mut rows := []
    let averages := [(8.0, 1.0, average fun x y => 1.0 - x - y), (9.0, 1.0, average fun _ y => y)]
    for (law, set, ρ) in laws ++ averages do
      let fractions :=
        if law == 4.0 then [(0.0, 0.0), (0.25, 0.0), (1.0, 0.0)]
        else if law >= 7.0 then
          [(0.0, 0.0), (0.0, 0.4), (0.1, 0.0), (0.2, 0.3), (0.3, 0.7), (1.0, 0.0)]
        else [(0.0, 0.0)]
      -- cutoffs of law 5: 2.1973e7 Pa in set 3, 1.4872e8 Pa in sets 2 and 7, 1.5625e8 Pa in set 4
      let pressures := if law == 5.0
        then [-1e5, 0.0, 1.0, 1e5, 2.197e7, 2.198e7, 1e8, 1.487e8, 1.488e8, 1.562e8, 1.563e8, 1e9]
        else [1e5, 1e8, 1e9]
      for P in pressures.filter fun P => set != 8.0 || P >= 0.0 do
        for T in [300.0, 1173.15, 1900.0] do
          for (x, y) in fractions do
            rows := rows ++ [[law, set, P, T, x, y, ρ P T x y]]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "Mixtures.csv") mixturesCSV
