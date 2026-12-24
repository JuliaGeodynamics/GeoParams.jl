module

/-! CSV output shared by the golden-vector writers. -/

@[expose] public section

namespace GeoParamsSpec

/-- Exact IEEE-754 bits as hex; decimal printing of `Float` rounds. -/
def fmt (x : Float) : String := "0x" ++ String.ofList (Nat.toDigits 16 x.toBits.toNat)

def csv (header : List String) (rows : List (List Float)) : String :=
  String.intercalate "\n" (String.intercalate "," header :: rows.map fun r =>
    String.intercalate "," (r.map fmt)) ++ "\n"

end GeoParamsSpec

end
