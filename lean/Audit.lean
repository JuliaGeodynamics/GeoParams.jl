import GeoParamsSpec
import Batteries.Tactic.Lint.Basic
import Lean

/-!
`lake env lean Audit.lean`, run from `lean/`, checks every module's `entries` and writes
`registry.tsv`. Elaborating this file, also in an editor, rewrites `registry.tsv`.
-/

open Lean Meta GeoParamsSpec.Registry

def standardAxioms : List Name := [``propext, ``Classical.choice, ``Quot.sound]

/-- Files without claims about Julia code. -/
def exemptModules : List Name :=
  [`GeoParamsSpec, `GeoParamsSpec.Scalar, `GeoParamsSpec.Registry, `GeoParamsSpec.GoldenFormat]

/-- Modules whose theorems are checked for axioms but not registered. -/
def unregisteredModules : List Name := [`GeoParamsSpec.Composite]

/-- For a statement `∀ xs, h₁ → … → hₙ → C`, the proposition `∃ xs, h₁ ∧ … ∧ hₙ`; `none`
without hypotheses. Variables after the last hypothesis are omitted. -/
def satisfiable? (type : Expr) : MetaM (Option Expr) :=
  forallTelescope type fun xs _ => do
    let mut acc : Option Expr := none
    for x in xs.reverse do
      let ty ← inferType x
      if ← isProp ty then
        if let some a := acc then
          if a.containsFVar x.fvarId! then
            throwError "a later hypothesis depends on the proof of `{ty}`"
        acc := some (match acc with | none => ty | some a => mkAnd ty a)
      else if let some a := acc then
        acc := some (← mkAppM ``Exists #[← mkLambdaFVars #[x] a])
    return acc

unsafe def audit : MetaM Unit := do
  let env ← getEnv
  let mut failures : Array String := #[]
  let mut rows : Array (String × String) := #[]
  let mut ids : Std.HashSet String := {}
  for h : i in [0:env.header.moduleNames.size] do
    let m := env.header.moduleNames[i]
    unless (`GeoParamsSpec).isPrefixOf m && !exemptModules.contains m do continue
    let short := (m.replacePrefix `GeoParamsSpec .anonymous).toString
    let names := env.header.moduleData[i]!.constNames
    let mut entries : List Entry := []
    let mut found := false
    for n in names do
      if (env.find? n) matches some (.axiomInfo _) then
        failures := failures.push s!"{short}: declares axiom {n}"
      for ax in ← collectAxioms n do
        unless standardAxioms.contains ax do
          failures := failures.push s!"{short}: {n} uses axiom {ax}"
      if (privateToUserName n).componentsRev.head? == some `entries then
        let some c := env.find? n | continue
        if isPrivateName n || c.type != mkApp (mkConst ``List [0]) (mkConst ``Entry) then
          failures := failures.push s!"{short}: {n} is not a public `List Registry.Entry`"
        else if found then failures := failures.push s!"{short}: more than one `entries`"
        else
          found := true
          entries ← evalConst (List Entry) n
    let mut registered : NameSet := {}
    for e in entries do
      if ids.contains e.id then failures := failures.push s!"{e.id}: duplicate id"
      ids := ids.insert e.id
      unless !e.id.isEmpty && e.id.all fun c => c.isLower || c.isDigit || c == '-' do
        failures := failures.push s!"{e.id}: id may only use a-z, 0-9 and -"
      let witness := e.thm.appendAfter "_witness"
      registered := registered.insert e.thm |>.insert witness
      let some (.thmInfo t) := env.find? e.thm
        | failures := failures.push s!"{e.id}: {e.thm} is not a theorem"; continue
      unless env.getModuleIdxFor? e.thm == some i do
        failures := failures.push s!"{e.id}: {e.thm} is not declared in {short}"
      unless t.type.isAppOfArity ``Not 1 == (e.status == .refuted) do
        failures := failures.push s!"{e.id}: status does not match the type of {e.thm}"
      let want ← if e.status == .refuted then pure none else satisfiable? t.type
      match want, env.find? witness with
      | none, none => pure ()
      | none, some _ => failures := failures.push s!"{e.id}: {witness} is not needed"
      | some w, none =>
        failures := failures.push s!"{e.id}: missing theorem {witness} : {← ppExpr w}"
      | some w, some c => unless ← isDefEq c.type w do
          failures := failures.push s!"{e.id}: {witness} must have type {← ppExpr w}"
      let status := if e.status == .refuted then "refuted" else "proven"
      rows := rows.push (e.id, s!"{e.id}\t{short}\t{status}\t{e.thm}\n")
    if entries.isEmpty && !unregisteredModules.contains m then
      failures := failures.push s!"{short}: registers no entries"
    for n in names do
      if (env.find? n) matches some (.thmInfo _) then
        unless registered.contains n || isPrivateName n || env.isProjectionFn n
            || (← Batteries.Tactic.Lint.isAutoDecl n) do
          IO.println s!"UNREGISTERED {short} {n}"
  unless failures.isEmpty do
    for f in failures do IO.println s!"FAIL {f}"
    throwError "audit failed with {failures.size} problem(s)"
  let sorted := rows.qsort fun a b => a.1 < b.1
  IO.FS.writeFile "registry.tsv" ("id\tmodule\tstatus\ttheorem\n" ++ String.join (sorted.toList.map (·.2)))
  IO.println s!"AUDIT OK {rows.size} entries"

#eval audit
