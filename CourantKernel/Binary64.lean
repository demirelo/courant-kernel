import Mathlib.Data.Int.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Check finite binary64 multiply/add traces using integer arithmetic. Input units
are 2⁻¹⁰⁷⁴. Exact products, sums and error budgets use units of 2⁻²¹⁴⁸.
-/

namespace CourantKernel.Binary64

def scale : ℤ := 2 ^ 1074
def signBit : ℕ := 2 ^ 63
def infinity : ℕ := 2047 * 2 ^ 52

/-- Magnitude in minimum subnormal units. The extra endpoint at exponent
2047 represents the next power of two for the overflow midpoint only. -/
def magnitude (m : ℕ) : ℤ :=
  let e := m / 2 ^ 52
  let f : ℕ := m % (2 ^ 52)
  if e = 0 then f else (↑(2 ^ 52 + f : ℕ) : ℤ) * 2 ^ (e - 1)

def finite (b : ℕ) : Bool := decide (b < 2 * signBit ∧ b % signBit < infinity)

def units (b : ℕ) : ℤ :=
  let v := magnitude (b % signBit)
  if b < signBit then v else -v

/-- Accept the nearest magnitude, including either midpoint only for even
significands. The sign of an exact zero depends on the operation. -/
def rounds (x : ℤ) (negZero : Bool) (b : ℕ) : Bool :=
  let m := b % signBit
  let v := magnitude m
  let t := 2 * |x|
  let lo := (magnitude (m - 1) + v) * scale
  let hi := (v + magnitude (m + 1)) * scale
  let even := m % 2 == 0
  finite b && ((b >= signBit) == (x < 0 || (x == 0 && negZero))) &&
    (m == 0 || lo < t || (even && lo == t)) &&
    (t < hi || (even && hi == t))

/-- One term of a left-to-right dot product with two separate roundings. -/
structure Term where
  weight : ℕ
  sample : ℕ
  product : ℕ
  total : ℕ
  deriving Repr

def Term.exact (r : Term) : ℤ := units r.weight * units r.sample

def Term.check (r : Term) (acc : ℕ) : Bool :=
  finite acc && finite r.weight && finite r.sample &&
    rounds r.exact ((r.weight >= signBit) != (r.sample >= signBit)) r.product &&
    rounds ((units acc + units r.product) * scale)
      (acc >= signBit && r.product >= signBit) r.total

def check (acc : ℕ) : List Term → Bool
  | [] => finite acc
  | r :: rs => r.check acc && check r.total rs

def result (acc : ℕ) : List Term → ℕ
  | [] => acc
  | r :: rs => result r.total rs

def exactDot (rs : List Term) : ℤ := (rs.map Term.exact).sum

/-- Absolute magnitude of the two actual local rounding errors, before
cancellation. This works at subnormal values without a relative-error axiom. -/
def budget (acc : ℕ) : List Term → ℤ
  | [] => 0
  | r :: rs => |units r.product * scale - r.exact| +
      |units r.total * scale - (units acc + units r.product) * scale| + budget r.total rs

/-- Each checked finite trace ends in a finite value. -/
theorem result_finite (rs : List Term) (acc : ℕ) (h : check acc rs = true) :
    finite (result acc rs) = true := by
  induction rs generalizing acc with
  | nil => exact h
  | cons r rs ih => exact ih r.total (Bool.and_eq_true_iff.mp h).2

/-- A posteriori forward error bound for an arbitrary recorded dot product.
The triangle inequality also holds for traces from other rounding modes. -/
theorem dot_error_le (rs : List Term) (acc : ℕ) :
    |units (result acc rs) * scale - (units acc * scale + exactDot rs)| ≤ budget acc rs := by
  induction rs generalizing acc with
  | nil => simp [result, exactDot, budget]
  | cons r rs ih =>
    have e : exactDot (r :: rs) = r.exact + exactDot rs := by simp [exactDot]
    rw [e, result, budget]
    let a := units r.product * scale - r.exact
    let b := units r.total * scale - (units acc + units r.product) * scale
    let c := units (result r.total rs) * scale - (units r.total * scale + exactDot rs)
    rw [show units (result r.total rs) * scale - (units acc * scale + (r.exact + exactDot rs))
        = a + b + c by dsimp [a, b, c]; ring]
    exact (abs_add_le _ _).trans (add_le_add (abs_add_le a b) (ih r.total))

end CourantKernel.Binary64
