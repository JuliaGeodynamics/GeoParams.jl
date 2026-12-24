import GeoParamsSpec

/-! Golden vectors of `DruckerPragerCap`, read by `test/test_LeanDruckerPragerCap.jl`. -/

open GeoParamsSpec DruckerPragerCap

def deg (x : Float) : Float := x * 3.141592653589793 / 180.0

/-- `C` and `pT` are stored in the law, `Csoft` is the cohesion that its softening law returns and
`pert` is `perturbation_C`. The columns from `c` on belong to the softened strengths `Ceff` and
`pTeff`. -/
def capCSV : String :=
  csv ["phi", "psi", "sinphi", "cosphi", "sinpsi", "C", "pT", "Csoft", "pert", "Ceff", "pTeff",
      "k", "kq", "c", "a", "b", "py", "Ry", "pd", "taud", "pq", "Rf", "pdf", "sdf",
      "normvRf"] <| Id.run do
    let mut rows := []
    for (ϕ, ψ) in [(30.0, 0.0), (20.0, 10.0), (45.0, 45.0), (5.0, 0.0), (0.0, 0.0)] do
      let (sϕ, cϕ, sψ) := (Float.sin (deg ϕ), Float.cos (deg ϕ), Float.sin (deg ψ))
      -- Tensile strength at the apex of the shear branch, which is at infinity for ϕ = 0.
      let apex := if ϕ == 0.0 then -5e7 else -1e6 * cϕ / sϕ
      for (C, pT) in [(1e7, -1e5), (2e7, -5e6), (1e7, 0.0), (1e6, apex), (0.0, 0.0)] do
        for (soft, pert) in [(1.0, 1.0), (1.0, 0.9), (0.4, 1.0), (0.25, 1.3), (0.0, 1.0),
            (1.0, 0.0)] do
          let Csoft := soft * C
          let S := softenedCapStrengths C pT Csoft pert
          let t := tensileCap sϕ cϕ sψ S.1 S.2
          rows := rows ++ [[ϕ, ψ, sϕ, cϕ, sψ, C, pT, Csoft, pert, S.1, S.2, t.k, t.kq, t.c, t.a,
            t.b, t.py, t.Ry, t.pd, t.τd, t.pq, t.Rf, t.pdf, t.sdf, t.normvRf]]
    return rows

def main (args : List String) : IO Unit :=
  IO.FS.writeFile (System.FilePath.mk (args.headD ".") / "DruckerPragerCap.csv") capCSV
