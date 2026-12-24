import GeoParamsSpec

/-! Golden vectors of the yield function and flow potential of `DruckerPragerCap`, read by
`test/test_LeanDruckerPragerCapYield.jl`. -/

open GeoParamsSpec DruckerPragerCapYield TensorAlgebra

def deg (x : Float) : Float := x * 3.141592653589793 / 180.0

/-- `ϕ`, `Ψ`, `C` and `pT` are stored in the law, and `ϕs`, `Ψs` and `Csoft` are what its softening
laws return at `EII = 1`; at `EII = 0` the cohesion does not soften. The columns `Q1` to `Q6` hold
`∂Q∂τ` of the 3D stress `t1` to `t6`, and `R1` to `R3` that of the 2D stress `(t1, t2, t6)`. -/
def capYieldCSV : String :=
  csv ["phi", "psi", "phis", "psis", "C", "pT", "Csoft", "pert", "EII", "P", "Pf", "lam", "t1",
      "t2", "t3", "t4", "t5", "t6", "tauII", "F", "Q", "dFdP", "dFdtauII", "dQdP", "dQdtauII",
      "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "R1", "R2", "R3", "epsII"] <| Id.run do
    let mut rows := []
    for (ϕ, ψ, ϕs, ψs) in [(30.0, 0.0, 30.0, 0.0), (30.0, -10.0, 20.0, -5.0),
        (20.0, 10.0, 10.0, -30.0), (45.0, 45.0, 30.0, 0.0), (0.0, -45.0, 0.0, 10.0),
        (30.0, -60.0, 15.0, 60.0)] do
      for (C, pT) in [(1e7, -1e5), (2e7, -5e6), (0.0, 0.0)] do
        for (soft, pert, EII) in [(1.0, 1.0, 0.0), (0.4, 0.9, 1.0), (0.0, 1.0, 1.0)] do
          for (P, Pf, t1, t2, t3, t4, t5, t6) in [
              (8e6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3e7),
              (-1.5e7, 1e6, 2e6, -5e6, 3e6, 1e6, -2e6, 4e6),
              (-1.5e7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
              (1e6, 5e5, -2e7, 5e6, 1.5e7, -3e6, 1e7, 2e6),
              (1.2e8, 2e7, 4e7, -4e7, 0.0, 0.0, 0.0, 6e7),
              (0.0, 5e6, 0.0, 1e6, -1e6, 0.0, 0.0, 1e5)] do
            let Csoft := soft * C
            let lam := 2e-15
            let l : Law Float := ⟨Float.sin (deg ϕ), Float.cos (deg ϕ), Float.sin (deg ψ), C, pT⟩
            let s : Softened Float := ⟨Float.sin (deg ϕs), Float.cos (deg ϕs), Float.sin (deg ψs),
              if EII == 0.0 then C else Csoft⟩
            let τII := secondInvariantVoigt3 t1 t2 t3 t4 t5 t6
            let g := dQdτ3 l s EII pert P Pf t1 t2 t3 t4 t5 t6
            let h := dQdτ2 l s EII pert P Pf t1 t2 t6
            rows := rows ++ [[ϕ, ψ, ϕs, ψs, C, pT, Csoft, pert, EII, P, Pf, lam, t1, t2, t3, t4, t5,
              t6, τII, yieldFunction l s EII pert P τII Pf, flowPotential l s EII pert P τII Pf,
              dFdP l s EII pert P τII Pf, dFdτII l s EII pert P τII Pf, dQdP l s EII pert P τII Pf,
              dQdτII l s EII pert P τII Pf, g.1, g.2.1, g.2.2.1, g.2.2.2.1, g.2.2.2.2.1,
              g.2.2.2.2.2, h.1, h.2.1, h.2.2, plasticInvariant l s EII pert P Pf lam τII]]
    return rows

def main (args : List String) : IO Unit :=
  IO.FS.writeFile (System.FilePath.mk (args.headD ".") / "DruckerPragerCapYield.csv") capYieldCSV
