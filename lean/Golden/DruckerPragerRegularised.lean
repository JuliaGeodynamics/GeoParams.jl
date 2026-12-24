import GeoParamsSpec

/-! Golden vectors of `DruckerPrager_regularised`, read by
`test/test_LeanDruckerPragerRegularised.jl`. -/

open GeoParamsSpec DruckerPragerRegularised

def deg (x : Float) : Float := x * 3.141592653589793 / 180.0

/-- `ϕs` and `Csoft` are what the softening laws return at `EII = 1`; at `EII = 0` the cohesion does
not soften. -/
def regularisedCSV : String :=
  csv ["phi", "psi", "phis", "C", "Csoft", "eta", "pert", "EII", "P", "tauII", "Pf", "lam", "F",
      "dFdP", "dFdlam", "dQdP", "dQdtauII", "epsII"] <| Id.run do
    let mut rows := []
    for (ϕ, ψ, ϕs) in [(30.0, 0.0, 30.0), (20.0, 10.0, 5.0), (0.0, -10.0, 0.0), (45.0, 45.0, 0.0)] do
      for (C, Csoft, η) in [(1e7, 1e7, 1e20), (2e7, 5e6, 1e18), (0.0, 0.0, 0.0)] do
        for (pert, EII) in [(1.0, 0.0), (0.9, 1.0)] do
          for (P, τII, Pf, lam) in [(1e6, 2e7, 0.0, 0.0), (1e8, 9e7, 3e7, 1e-14),
              (-1e6, 0.0, 2e6, 1e-13), (3e7, 5e7, 0.0, 5e-13)] do
            let l : Law Float := ⟨Float.sin (deg ϕ), Float.cos (deg ϕ), Float.sin (deg ψ), η⟩
            let s : Softened Float := ⟨Float.sin (deg ϕs), Float.cos (deg ϕs),
              if EII == 0.0 then C else Csoft⟩
            rows := rows ++ [[ϕ, ψ, ϕs, C, Csoft, η, pert, EII, P, τII, Pf, lam,
              yieldFunction l s EII pert P τII Pf lam, dFdP l s EII, dFdlam l, dQdP l, dQdτII,
              plasticInvariant l s EII pert P Pf lam τII]]
    return rows

def main (args : List String) : IO Unit :=
  IO.FS.writeFile (System.FilePath.mk (args.headD ".") / "DruckerPragerRegularised.csv")
    regularisedCSV
