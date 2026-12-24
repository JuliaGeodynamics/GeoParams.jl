import GeoParamsSpec

/-! Golden vectors of the `NaN` ranges of suspensions, written by
`lake env lean --run Golden/DomainSuspension.lean <directory>`. -/

open GeoParamsSpec Suspension Domain.Suspension

/-- The next `Float` away from zero -/
def outward (x : Float) : Float := Float.ofBits (x.toBits + 1)

/-- The next `Float` toward zero, or zero -/
def inward (x : Float) : Float := if x == 0.0 then x else Float.ofBits (x.toBits - 1)

/-- Laws numbered as in `test/test_LeanDomainSuspension.jl` -/
def crystals : List (Float × Law Float) :=
  [(1.0, .none), (2.0, .roscoe 0.6 2.5), (3.0, .roscoe 1.0 2.5), (4.0, .vona 0.4 0.06 1.0),
    (5.0, .vona 1.0 0.06 1.0)]

def bubbles : List (Float × Law Float) :=
  [(1.0, .none), (2.0, .roscoe 0.5 2.0), (3.0, .ishiiZuber), (4.0, .mader 1e-4 0.3)]

/-- `LinearViscous(; η = 1e5Pa * s)` -/
def melt : Melt Float :=
  let η := 1e5
  ⟨fun ε => 2.0 * η * ε, fun _ => 2.0 * η, fun τ => τ / η / 2.0, fun _ => 1.0 / η / 2.0⟩

/-- `NaN` for `none`. A `some` value that is `NaN` contradicts the evaluator; -2 makes the comparison
with Julia fail. -/
def cell : Option Float → Float
  | none => 0.0 / 0.0
  | some v => if v.isNaN then -2.0 else v

/-- Relative viscosity at strain rate 1, strain rate and its derivative at stress 1e5, with fractions at
both ends of their ranges and next to them, and around the allowance for sums above 1. A column is -1
where the evaluator does not model Julia. -/
def nanRangeCSV : String :=
  csv ["crystals", "bubbles", "phi_x", "phi_gas", "eta", "rate", "drate"] <| Id.run do
    let tiny := Float.ofBits 1
    let mut rows := []
    for (i, c) in crystals do
      for (j, g) in bubbles do
        let p := rangeEnd c
        let q := rangeEnd g
        for ϕx in [-tiny, 0.0, tiny, 0.25, inward p, p, outward p, 1.0, outward 1.0] do
          let top := q * (1.0 - ϕx)
          let limit := 1.0 - ϕx + allowance
          for ϕg in [-tiny, 0.0, tiny, inward top, top, outward top, limit, outward limit, 1.5] do
            let ηUnknown := i != 1.0 && ϕx == p && (j == 4.0 || (i >= 4.0 && bubbleFraction ϕx ϕg == q))
            let e := εII? c g melt 1e5 ϕx ϕg
            let iterates := (i >= 4.0 || j == 4.0) && !(e.isNone || e == some 0.0)
            let η := ηr? c g melt 1.0 ϕx ϕg
            rows := rows ++ [[i, j, ϕx, ϕg, if ηUnknown && η.isSome then -1.0 else cell η,
              if iterates then -1.0 else cell e,
              if iterates then -1.0 else cell (dεII? c g melt 1e5 ϕx ϕg)]]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  IO.FS.writeFile (dir / "DomainSuspension.csv") nanRangeCSV
