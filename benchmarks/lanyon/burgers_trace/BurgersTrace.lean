import Init

namespace BurgersTrace

private structure Traces where
  left : Float
  right : Float
  deriving Inhabited

private structure Fluctuations where
  minus : Float
  plus : Float
  deriving Inhabited

@[inline] private def minmod (a b : Float) : Float :=
  let lo := if a < b then a else b
  let hi := if a > b then a else b
  (if lo > 0.0 then lo else 0.0) + (if hi < 0.0 then hi else 0.0)

@[inline] private def flux (q : Float) : Float := (0.5 * q) * q

@[inline] private def splitWave (left right : Float) : Fluctuations :=
  let speed := if left.abs < right.abs then right.abs else left.abs
  let jumpFlux := flux right - flux left
  let dissipation := speed * (right - left)
  ⟨0.5 * (jumpFlux - dissipation), 0.5 * (jumpFlux + dissipation)⟩

private def euler (periodic : Bool) (scale : Float) (input : Array Float) : Array Float × Float := Id.run do
  let n := input.size
  let mut traces : Array Traces := Array.mkEmpty n
  for i in [:n] do
    let before := if i > 0 then i - 1 else if periodic then n - 1 else 0
    let after := if i + 1 < n then i + 1 else if periodic then 0 else n - 1
    let q := input[i]!
    let offset := 0.5 * minmod (q - input[before]!) (input[after]! - q)
    traces := traces.push ⟨q - offset, q + offset⟩
  let mut waves : Array Fluctuations := Array.mkEmpty n
  for i in [:n - 1] do
    waves := waves.push (splitWave traces[i]!.right traces[i + 1]!.left)
  let boundaryFlux := if periodic then 0.0 else flux traces[0]!.left - flux traces[n - 1]!.right
  waves := waves.push (if periodic then splitWave traces[n - 1]!.right traces[0]!.left else ⟨0.0, 0.0⟩)
  let mut output := Array.mkEmpty n
  for i in [:n] do
    let leftFace := if i == 0 then n - 1 else i - 1
    let inside := flux traces[i]!.right - flux traces[i]!.left
    let change := (waves[leftFace]!.plus + waves[i]!.minus) + inside
    output := output.push (input[i]! - scale * change)
  return (output, boundaryFlux)

@[inline] private def wordAt (bytes : ByteArray) (i : Nat) : UInt64 :=
  bytes[i]!.toUInt64 ||| (bytes[i + 1]!.toUInt64 <<< 8) ||| (bytes[i + 2]!.toUInt64 <<< 16) |||
  (bytes[i + 3]!.toUInt64 <<< 24) ||| (bytes[i + 4]!.toUInt64 <<< 32) ||| (bytes[i + 5]!.toUInt64 <<< 40) |||
  (bytes[i + 6]!.toUInt64 <<< 48) ||| (bytes[i + 7]!.toUInt64 <<< 56)

@[inline] private def pushWord (bytes : ByteArray) (word : UInt64) : ByteArray :=
  bytes.push word.toUInt8 |>.push (word >>> 8).toUInt8 |>.push (word >>> 16).toUInt8 |>.push (word >>> 24).toUInt8
    |>.push (word >>> 32).toUInt8 |>.push (word >>> 40).toUInt8 |>.push (word >>> 48).toUInt8 |>.push (word >>> 56).toUInt8

private def writeRecord (out : IO.FS.Handle) (step : Nat) (transfer total : Float) (field : Array Float) : IO Unit := do
  let mut bytes := pushWord (ByteArray.emptyWithCapacity (24 + 8 * field.size)) step.toUInt64
  bytes := pushWord (pushWord bytes transfer.toBits) total.toBits
  for q in field do
    bytes := pushWord bytes q.toBits
  out.write bytes

private def readField (path : System.FilePath) (n : Nat) : IO (Array Float) := do
  let bytes ← IO.FS.readBinFile path
  unless bytes.size == 8 * n do
    throw (IO.userError "input must contain exactly one binary64 word per cell")
  let mut q := Array.mkEmpty n
  for i in [:n] do
    q := q.push (Float.ofBits (wordAt bytes (8 * i)))
  return q

private def word (s label : String) : IO UInt64 := do
  match s.toNat? with
  | some x =>
    if x < 2 ^ 64 then pure x.toUInt64 else throw (IO.userError s!"invalid {label}")
  | none => throw (IO.userError s!"invalid {label}")

private def bounded (q : Array Float) (bound : Float) : Bool :=
  q.all fun x => x.isFinite && x.abs <= bound

def replay (args : List String) : IO Unit := do
  let [ns, ks, ps, ds, ss, ms, input, output] := args |
    throw (IO.userError "usage: burgers-trace N STEPS PERIODIC DT_BITS SCALE_BITS SPEED_BITS IN OUT")
  let n := (← word ns "cell count").toNat
  let steps := (← word ks "step count").toNat
  let mode ← word ps "boundary type"
  let dt := Float.ofBits (← word ds "step duration")
  let scale := Float.ofBits (← word ss "scale")
  let speed := Float.ofBits (← word ms "speed bound")
  unless n >= 3 && n <= 1048576 && steps > 0 && mode <= 1 &&
      dt.isFinite && dt > 0.0 && dt <= 1.0 &&
      scale.isFinite && scale > 0.0 && speed.isFinite && speed > 0.0 && speed <= 1.0 &&
      scale * speed <= (1.0 / 3.0 : Float) do
    throw (IO.userError "invalid replay grid or schedule")
  let periodic := mode == 1
  let mut q ← readField input n
  unless bounded q speed do throw (IO.userError "input exceeds finite speed bound")
  let out ← IO.FS.Handle.mk output .write
  let mut total := 0.0
  writeRecord out 0 0.0 total q
  for step in [1:steps + 1] do
    unless bounded q speed do throw (IO.userError s!"invalid step input at {step}")
    let (first, leftFlux) := euler periodic scale q
    unless bounded first 1e100 && leftFlux.isFinite do
      throw (IO.userError s!"invalid first Euler stage at {step}")
    let (second, rightFlux) := euler periodic scale first
    unless bounded second 1e100 && rightFlux.isFinite do
      throw (IO.userError s!"invalid second Euler stage at {step}")
    let transfer := 0.0 + dt * (0.5 * leftFlux + 0.5 * rightFlux)
    total := total + transfer
    let mut next := Array.mkEmpty n
    for i in [:n] do
      next := next.push (0.5 * q[i]! + 0.5 * second[i]!)
    unless bounded next 1e100 && transfer.isFinite && total.isFinite do
      throw (IO.userError s!"invalid SSPRK2 result at {step}")
    writeRecord out step transfer total next
    q := next

end BurgersTrace

def main (args : List String) : IO Unit := BurgersTrace.replay args
