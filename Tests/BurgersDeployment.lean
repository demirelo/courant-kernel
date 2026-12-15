import Init

namespace BurgersDeployment

private structure Traces where
  left : Float
  right : Float
  deriving Inhabited

@[inline] private def reconstruct (previous center next : Float) : Traces :=
  let a := center - previous
  let b := next - center
  let lo := if a < b then a else b
  let hi := if a > b then a else b
  let positive := if lo > 0.0 then lo else 0.0
  let negative := if hi < 0.0 then hi else 0.0
  let offset := 0.5 * (positive + negative)
  ⟨center - offset, center + offset⟩

@[inline] private def numericalFlux (left right : Float) : Float :=
  let wl := left.abs
  let wr := right.abs
  let speed := if wl < wr then wr else wl
  let central := 0.25 * (left * left + right * right)
  let penalty := 0.5 * (speed * (right - left))
  central - penalty

@[inline] private def physicalFlux (q : Float) : Float := (0.5 * q) * q

private def euler (periodic : Bool) (scale : Float) (q : Array Float) : Array Float × Float := Id.run do
  let n := q.size
  let mut traces : Array Traces := Array.mkEmpty n
  for i in [:n] do
    let before := if i > 0 then i - 1 else if periodic then n - 1 else 0
    let after := if i + 1 < n then i + 1 else if periodic then 0 else n - 1
    traces := traces.push (reconstruct q[before]! q[i]! q[after]!)
  let mut faces : Array Float := Array.mkEmpty n
  for i in [:n - 1] do
    faces := faces.push (numericalFlux traces[i]!.right traces[i + 1]!.left)
  let openIn := physicalFlux traces[0]!.left
  let openOut := physicalFlux traces[n - 1]!.right
  let seam := if periodic then numericalFlux traces[n - 1]!.right traces[0]!.left else openOut
  faces := faces.push seam
  let mut next := Array.mkEmpty n
  for i in [:n] do
    let incoming := if i > 0 then faces[i - 1]! else if periodic then seam else openIn
    next := next.push (q[i]! - scale * (faces[i]! - incoming))
  return (next, if periodic then 0.0 else openIn - openOut)

@[inline] private def wordAt (bytes : ByteArray) (i : Nat) : UInt64 :=
  bytes[i]!.toUInt64 ||| (bytes[i + 1]!.toUInt64 <<< 8) ||| (bytes[i + 2]!.toUInt64 <<< 16) |||
  (bytes[i + 3]!.toUInt64 <<< 24) ||| (bytes[i + 4]!.toUInt64 <<< 32) |||
  (bytes[i + 5]!.toUInt64 <<< 40) ||| (bytes[i + 6]!.toUInt64 <<< 48) |||
  (bytes[i + 7]!.toUInt64 <<< 56)

@[inline] private def pushWord (bytes : ByteArray) (word : UInt64) : ByteArray :=
  bytes.push word.toUInt8 |>.push (word >>> 8).toUInt8 |>.push (word >>> 16).toUInt8
    |>.push (word >>> 24).toUInt8 |>.push (word >>> 32).toUInt8 |>.push (word >>> 40).toUInt8
    |>.push (word >>> 48).toUInt8 |>.push (word >>> 56).toUInt8

private structure Frame where
  transfer : Float
  total : Float
  firstRate : Float
  secondRate : Float
  first : Array Float
  second : Array Float
  field : Array Float

private def writeFrame (out : IO.FS.Handle) (step : Nat) (frame : Frame) : IO Unit := do
  let mut bytes := pushWord (ByteArray.emptyWithCapacity (8 * (5 + 3 * frame.field.size))) step.toUInt64
  for value in #[frame.transfer, frame.total, frame.firstRate, frame.secondRate] do
    bytes := pushWord bytes value.toBits
  for field in #[frame.first, frame.second, frame.field] do
    for value in field do
      bytes := pushWord bytes value.toBits
  out.write bytes

private def word (s label : String) : IO UInt64 := do
  match s.toNat? with
  | some x =>
    if x < 2 ^ 64 then pure x.toUInt64 else throw (IO.userError s!"invalid {label}")
  | none => throw (IO.userError s!"invalid {label}")

private def bounded (q : Array Float) (bound : Float) : Bool :=
  q.all fun x => x.isFinite && x.abs <= bound

-- For positive binary64 x ≤ 1, return integers m,k with x = m / 2^k.
private def dyadic (x : Float) : Nat × Nat :=
  let bits := x.toBits
  let exponent := ((bits >>> 52) &&& 0x7ff).toNat
  let fraction := (bits &&& 0xfffffffffffff).toNat
  if exponent == 0 then (fraction, 1074) else (2 ^ 52 + fraction, 1075 - exponent)

private def safeCfl (scale speed : Float) : Bool :=
  let (m, k) := dyadic scale
  let (s, j) := dyadic speed
  decide (3 * m * s ≤ 2 ^ (k + j))

def replay (args : List String) : IO Unit := do
  let [ns, ks, ps, ds, ss, ms, input, output] := args |
    throw (IO.userError "usage: burgers-deployment N STEPS PERIODIC DT_BITS SCALE_BITS SPEED_BITS IN OUT")
  let n := (← word ns "cell count").toNat
  let steps := (← word ks "step count").toNat
  let mode ← word ps "boundary type"
  let dt := Float.ofBits (← word ds "step duration")
  let scale := Float.ofBits (← word ss "scale")
  let speed := Float.ofBits (← word ms "speed bound")
  unless n >= 3 && n <= 1048576 && steps > 0 && steps <= 1048576 && mode <= 1 &&
      dt.isFinite && dt > 0.0 && dt <= 1.0 && scale.isFinite && scale > 0.0 && scale <= 1.0 &&
      speed.isFinite && speed > 0.0 && speed <= 1.0 && safeCfl scale speed do
    throw (IO.userError "invalid replay grid or schedule")
  let bytes ← IO.FS.readBinFile ⟨input⟩
  unless bytes.size == 8 * n do
    throw (IO.userError "input must contain exactly one binary64 word per cell")
  let mut q := Array.mkEmpty n
  for i in [:n] do
    q := q.push (Float.ofBits (wordAt bytes (8 * i)))
  unless bounded q speed do throw (IO.userError "input exceeds finite speed bound")
  let out ← IO.FS.Handle.mk ⟨output⟩ .write
  let zeros := Array.replicate n 0.0
  let mut total := 0.0
  writeFrame out 0 ⟨0.0, total, 0.0, 0.0, zeros, zeros, q⟩
  for step in [1:steps + 1] do
    let (first, firstRate) := euler (mode == 1) scale q
    unless bounded first 1e100 && firstRate.isFinite do
      throw (IO.userError s!"invalid first Euler stage at {step}")
    let (second, secondRate) := euler (mode == 1) scale first
    unless bounded second 1e100 && secondRate.isFinite do
      throw (IO.userError s!"invalid second Euler stage at {step}")
    let increment := dt * (0.5 * firstRate + 0.5 * secondRate)
    let transfer := 0.0 + increment
    total := total + increment
    let mut next := Array.mkEmpty n
    for i in [:n] do
      next := next.push (0.5 * q[i]! + 0.5 * second[i]!)
    unless bounded next 1e100 && transfer.isFinite && total.isFinite do
      throw (IO.userError s!"invalid SSPRK2 result at {step}")
    writeFrame out step ⟨transfer, total, firstRate, secondRate, first, second, next⟩
    q := next

end BurgersDeployment

def main (args : List String) : IO Unit := BurgersDeployment.replay args
