module

public import Lean.Data.Name

/-! Registry of audited theorems. `Audit.lean` checks every module's `entries`. -/

@[expose] public section

namespace GeoParamsSpec.Registry

/-- `refuted` theorems have type `¬ P` for a documented property `P`. -/
inductive Status where
  | proven
  | refuted
  deriving Repr, BEq

structure Entry where
  /-- Theorem declared in the same file. -/
  thm : Lean.Name
  /-- `<module>-<claim>`, lowercase letters, digits and `-`. -/
  id : String
  status : Status := .proven

end GeoParamsSpec.Registry

end
