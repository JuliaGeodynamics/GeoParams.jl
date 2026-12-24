import GeoParamsSpec

/-! Golden vectors of the conductivity laws, written by
`lake env lean --run Golden/Conductivity.lean <directory>`. -/

open GeoParamsSpec Conductivity

/-- The laws 1 `T_Conductivity_Whittington`, 2 `T_Conductivity_Whittington_parameterised` and
3 `TP_Conductivity` at `P` and `T`. `TP_Conductivity` reads `P` in MPa. Parameter set 1 holds the
GeoParams defaults and set 2 of law 3 the mantle law; the others are listed in
`test/test_LeanConductivity.jl`. -/
def crust : List (Float × Float × (Float → Float → Float)) :=
  let other : Whittington Float :=
    { a0 := 210.0, a1 := 220.0, b0 := 0.09, b1 := 0.04, c0 := 4e6, c1 := 1e5, molmass := 0.25,
      Tcutoff := 700.0, rho := 2900.0, d := 6e-4, e := 5e-8, f := 8e-7, g := 2e-10 }
  [(1.0, 1.0, fun _ T => whittington whittingtonDefault T),
    (1.0, 2.0, fun _ T => whittington other T),
    (2.0, 1.0, fun _ T => parameterisedDefault T),
    (2.0, 2.0, fun _ T => parameterised (-1e-9) 5e-6 (-0.007) 4.5 280.0 T),
    (3.0, 1.0, fun P T => tp 1.18 474.0 77.0 0.0 P T),
    (3.0, 2.0, fun P T => tp 0.73 1293.0 77.0 0.00004 P T),
    (3.0, 3.0, fun P T => tp 1.0 100.0 50.0 0.0003 P T)]

/-- The laws 4 `T_Conductivity_Moitra` and 5 `T_Conductivity_Moitra_smoothed` at `T`, with the
density `u` and the heat capacity `v`. -/
def magma : List (Float × Float × (Float → Float → Float → Float)) :=
  [(4.0, 1.0, moitraDefault),
    (4.0, 2.0, moitra 5e-6 1e-10 (-5e-8) 5e-10 900.0),
    (5.0, 1.0, moitraSmoothed 5.98e-6 9.23e-11 (-6e-8) 4.57e-10 1000.0 20.0),
    (5.0, 2.0, moitraSmoothed 5e-6 1e-10 (-5e-8) 5e-10 900.0 1.0)]

def temperatures : List Float :=
  [200.0, 273.15, 500.0, 700.0, 846.0, 846.1, 900.0, 995.0, 1000.0, 1005.0, 1273.15, 1900.0]

def conductivityCSV : String :=
  csv ["law", "set", "P", "T", "u", "v", "value"] <| Id.run do
    let mut rows := []
    for (law, set, k) in crust do
      for P in (if law == 3.0 then [0.0, 100.0, 5000.0] else [0.0]) do
        for T in temperatures do
          rows := rows ++ [[law, set, P, T, 0.0, 0.0, k P T]]
    for (law, set, k) in magma do
      for (ρ, cp) in [(3000.0, 1050.0), (2500.0, 1400.0)] do
        for T in temperatures do
          rows := rows ++ [[law, set, 0.0, T, ρ, cp, k ρ cp T]]
    -- set 3 of the laws 4 and 5: the density and heat-capacity laws are the defaults too
    for T in temperatures do
      rows := rows ++ [[4.0, 3.0, 0.0, T, 0.0, 0.0, moitraLaw T],
        [5.0, 3.0, 0.0, T, 0.0, 0.0, moitraSmoothedLaw T]]
    -- law 6, `IAPWS_H2O_Conductivity` at `T` with the density `u`
    let l0 : Fin 5 → Float := ![3e-3, 1e-2, 5e-3, -2e-3, 5e-4]
    let l1 : Fin 5 → Fin 6 → Float := fun i j => 0.1 * i.val.toFloat - 0.01 * j.val.toFloat
    for ρ in [0.0, 1.0, 100.0, 322.0, 700.0, 1100.0] do
      for T in [298.15, 647.096, 873.15, 1173.15, 1473.15] do
        rows := rows ++ [[6.0, 1.0, 0.0, T, ρ, 0.0, iapwsDefault ρ T],
          [6.0, 2.0, 0.0, T, ρ, 0.0, iapws 600.0 300.0 0.002 l0 l1 ρ T]]
    -- laws 7, `GasMixture_Conductivity`, and 8, `Maxwell_Conductivity`, of two constant
    -- conductivities `u` and `v` at the fraction `P`
    for x in [-0.1, 0.0, 0.2, 0.5, 0.9, 1.0, 1.1] do
      for (u, v) in [(0.1, 0.071), (0.05, 0.6), (3.0, 3.0)] do
        rows := rows ++ [[7.0, 1.0, x, 0.0, u, v, gasMixture u v x]]
      for (u, v) in [(1.5, 0.1), (1.5, 0.0), (0.6, 2.0), (3.0, 3.0)] do
        rows := rows ++ [[8.0, 1.0, x, 0.0, u, v, maxwell u v x]]
    -- law 9, `Maxwell_Conductivity` of a Moitra matrix with constant density and heat capacity and
    -- the default gas mixture, at the gas fraction `u` and the CO₂ fraction `v`
    for P in [-1e5, 1e5, 5e7, 4e8] do
      for T in [900.0, 1200.0, 1473.15] do
        for ϕ in [0.0, 0.3, 1.0] do
          for X in [0.0, 0.4, 1.0] do
            let kw := iapwsDefault (EquationOfState.halbachChatterjee 1.0 1e5 1e3 P T) T
            rows := rows ++ [[9.0, 1.0, P, T, ϕ, X,
              maxwell (moitraDefault 3000.0 1050.0 T) (gasMixture kw 0.071 X) ϕ]]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "Conductivity.csv") conductivityCSV
