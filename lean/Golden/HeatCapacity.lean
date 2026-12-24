import GeoParamsSpec

/-! Golden vectors of the heat capacities and enthalpies, written by
`lake env lean --run Golden/HeatCapacity.lean <directory>`. -/

open GeoParamsSpec HeatCapacity

/-- Parameter set 1 holds the GeoParams defaults; the others are listed in
`test/test_LeanHeatCapacity.jl`. The branch temperature of set 3 is 0 K. -/
def whittingtons : List (Whittington Float) :=
  let other : Whittington Float :=
    { a0 := 180.0, a1 := 240.0, b0 := 0.1, b1 := 0.02, c0 := 4e6, c1 := 1e5, molmass := 0.25
      Tcutoff := 700.0 }
  [whittingtonDefault, other, { other with Tcutoff := 0.0 }]

def moitras : List (Moitra Float) :=
  let other : Moitra Float :=
    { a0 := 1900.0, b0 := -0.1, c0 := 4e6, d0 := -18000.0, a1 := 1400.0, b1 := 0.2, Tg := 900.0 }
  [moitraDefault, other, { other with Tg := 0.0 }]

/-- Laws of `x = T`: 1 `T_HeatCapacity_Whittington` and 2 its enthalpy, 3 `T_HeatCapacity_Moitra` and
4 its enthalpy, 5 `T_HeatCapacity_Moitra_smoothed`. -/
def temperatureRows : List (List Float) := Id.run do
  let mut rows := []
  for T in [250.0, 298.15, 500.0, 699.0, 700.0, 846.0, 847.0, 900.0, 980.0, 1000.0, 1010.0, 1273.0,
      1800.0] do
    for (set, p) in [1.0, 2.0, 3.0].zip whittingtons do
      rows := rows ++ [[1.0, set, T, 0.0, 0.0, p.cp T], [2.0, set, T, 0.0, 0.0, p.enthalpy T]]
    for ((set, ΔTg), p) in [(1.0, 20.0), (2.0, 50.0), (3.0, 5.0)].zip moitras do
      rows := rows ++ [[3.0, set, T, 0.0, 0.0, p.cp T], [4.0, set, T, 0.0, 0.0, p.enthalpy T],
        [5.0, set, T, 0.0, 0.0, p.cpSmoothed ΔTg T]]
  return rows

/-- Law 6 is `ThreePhase_HeatCapacity` and law 7 the density of its `ThreePhase_Density` at `x = T`,
`y = ϕ_gas`, `z = ϕ_x` and `P = 1e7`. -/
def threePhaseRows : List (List Float) := Id.run do
  let mut rows := []
  let w : Whittington Float := whittingtonDefault
  let m : Moitra Float := moitraDefault
  for T in [700.0, 900.0, 1100.0] do
    for (ϕg, ϕx) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (0.1, 0.9), (0.2, 0.8), (0.0, 0.4),
        (0.3, 0.2), (0.6, 0.0), (-0.1, 0.2), (0.2, -0.1), (0.9, 0.2)] do
      let ρg := 1e7 / (461.5 * T)
      rows := rows ++ [
        [6.0, 1.0, T, ϕg, ϕx, threePhase 2300.0 2600.0 ρg (m.cp T) (w.cp T) 3880.0 ϕg ϕx],
        [6.0, 2.0, T, ϕg, ϕx, threePhase 2450.0 3100.0 150.0 (w.cp T) 950.0 2000.0 ϕg ϕx],
        [7.0, 1.0, T, ϕg, ϕx, threePhaseDensity 2300.0 2600.0 ρg ϕg ϕx],
        [7.0, 2.0, T, ϕg, ϕx, threePhaseDensity 2450.0 3100.0 150.0 ϕg ϕx]]
  return rows

/-- Law 8 is `Latent_HeatCapacity` around the default `T_HeatCapacity_Whittington` at `x = T` and
`y = dϕdT`, which is passed only if `z = 1`. Law 9 is its enthalpy. -/
def latentRows : List (List Float) := Id.run do
  let mut rows := []
  let w : Whittington Float := whittingtonDefault
  for (set, QL) in [(1.0, 400e3), (2.0, 250e3)] do
    for T in [700.0, 900.0] do
      rows := rows ++ [[8.0, set, T, 0.0, 0.0, latent QL (w.cp T) none],
        [9.0, set, T, 0.0, 0.0, latentEnthalpy (w.enthalpy T) none]]
      for d in [0.0, 1e-3, 0.02] do
        rows := rows ++ [[8.0, set, T, d, 1.0, latent QL (w.cp T) (some d)],
          [9.0, set, T, d, 1.0, latentEnthalpy (w.enthalpy T) (some d)]]
  return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "HeatCapacity.csv") <|
    csv ["law", "set", "x", "y", "z", "value"] (temperatureRows ++ threePhaseRows ++ latentRows)
