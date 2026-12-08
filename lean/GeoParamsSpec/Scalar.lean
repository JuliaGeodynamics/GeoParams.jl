module

public import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
Arithmetic needed to state a material law once and use it twice: at `ℝ` for
proofs and at `Float` for the golden vectors that GeoParams is tested against.
-/

@[expose] public section

/-- Operations a material law may use. `rpow x y` is `x ^ y` with a real
exponent. The class carries no algebraic laws: `Float` is not a field, so
theorems are stated only at `ℝ`. -/
class Scalar (α : Type) extends Add α, Sub α, Mul α, Div α, Neg α, Inv α, Zero α, One α,
    NatCast α where
  exp : α → α
  rpow : α → α → α
  sqrt : α → α
  log : α → α
  sin : α → α
  cos : α → α
  /-- `iszero(x)` -/
  isZero : α → Bool
  /-- `x < y` -/
  lt : α → α → Bool
  /-- `x <= y` -/
  le : α → α → Bool

noncomputable instance instScalarReal : Scalar ℝ where
  toAdd := inferInstance
  toSub := inferInstance
  toMul := inferInstance
  toDiv := inferInstance
  toNeg := inferInstance
  toInv := inferInstance
  toZero := inferInstance
  toOne := inferInstance
  toNatCast := inferInstance
  exp := Real.exp
  rpow := (· ^ ·)
  sqrt := Real.sqrt
  log := Real.log
  sin := Real.sin
  cos := Real.cos
  isZero x := decide (x = 0)
  lt x y := decide (x < y)
  le x y := decide (x ≤ y)

namespace Scalar

/-! At `ℝ` the operations are the Mathlib functions. -/

@[simp] theorem exp_real : (exp : ℝ → ℝ) = Real.exp := rfl
@[simp] theorem rpow_real : (rpow : ℝ → ℝ → ℝ) = (· ^ ·) := rfl
@[simp] theorem sqrt_real : (sqrt : ℝ → ℝ) = Real.sqrt := rfl
@[simp] theorem sin_real : (sin : ℝ → ℝ) = Real.sin := rfl
@[simp] theorem cos_real : (cos : ℝ → ℝ) = Real.cos := rfl
@[simp] theorem log_real : (log : ℝ → ℝ) = Real.log := rfl
@[simp] theorem isZero_real (x : ℝ) : isZero x = decide (x = 0) := rfl
@[simp] theorem lt_real (x y : ℝ) : lt x y = decide (x < y) := rfl
@[simp] theorem le_real (x y : ℝ) : le x y = decide (x ≤ y) := rfl

end Scalar

instance : Scalar Float where
  toAdd := inferInstance
  toSub := inferInstance
  toMul := inferInstance
  toDiv := inferInstance
  toNeg := inferInstance
  toInv := ⟨fun x => 1.0 / x⟩
  toZero := ⟨0.0⟩
  toOne := ⟨1.0⟩
  toNatCast := ⟨Float.ofNat⟩
  exp := Float.exp
  rpow := Float.pow
  sqrt := Float.sqrt
  log := Float.log
  sin := Float.sin
  cos := Float.cos
  isZero x := x == 0.0
  lt x y := x < y
  le x y := x <= y

end
