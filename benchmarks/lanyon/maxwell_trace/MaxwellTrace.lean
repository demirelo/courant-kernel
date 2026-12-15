import Init

namespace MaxwellTrace

private structure State where
  ex : Float
  ey : Float
  ez : Float
  bx : Float
  byField : Float
  bz : Float
  deriving Inhabited

private inductive Axis where | x | y

private structure Traces where
  low : State
  high : State
  deriving Inhabited

private structure Fluctuations where
  minus : State
  plus : State
  deriving Inhabited

@[inline] private def zip (f : Float → Float → Float) (a b : State) : State :=
  ⟨f a.ex b.ex, f a.ey b.ey, f a.ez b.ez, f a.bx b.bx, f a.byField b.byField, f a.bz b.bz⟩

@[inline] private def map (f : Float → Float) (a : State) : State :=
  ⟨f a.ex, f a.ey, f a.ez, f a.bx, f a.byField, f a.bz⟩

-- Components in the longitudinal nullspace have zero traces for this update.
@[inline] private def project (axis : Axis) (q : State) : State :=
  match axis with
  | .x => ⟨0.0, q.ey + q.bz, q.ez - q.byField, 0.0, q.ez + q.byField, q.ey - q.bz⟩
  | .y => ⟨q.ex - q.bz, 0.0, q.ez + q.bx, q.ez - q.bx, 0.0, q.ex + q.bz⟩

@[inline] private def decode (axis : Axis) (z : State) : State :=
  match axis with
  | .x => ⟨0.0, 0.5 * (z.ey + z.bz), 0.5 * (z.ez + z.byField), 0.0,
           0.5 * (z.byField - z.ez), 0.5 * (z.ey - z.bz)⟩
  | .y => ⟨0.5 * (z.ex + z.bz), 0.0, 0.5 * (z.ez + z.bx), 0.5 * (z.ez - z.bx),
           0.0, 0.5 * (z.bz - z.ex)⟩

@[inline] private def flux (axis : Axis) (q : State) : State :=
  match axis with
  | .x => ⟨0.0, q.bz, -q.byField, 0.0, -q.ez, q.ey⟩
  | .y => ⟨-q.bz, 0.0, q.bx, q.ez, 0.0, -q.ex⟩

/-- Ordered minmod on the finite inputs used by the replay. -/
@[inline] private def minmod (a b : Float) : Float :=
  if a > 0.0 && b > 0.0 then (if a < b then a else b)
  else if a < 0.0 && b < 0.0 then (if a > b then a else b)
  else 0.0

@[inline] private def traces (axis : Axis) (before center after : State) : Traces :=
  let backward := zip (· - ·) center before
  let forward := zip (· - ·) after center
  let slope := map (fun z => 0.5 * z) (zip minmod backward forward)
  ⟨decode axis (zip (· - ·) center slope), decode axis (zip (· + ·) center slope)⟩

@[inline] private def split (axis : Axis) (low high : State) : Fluctuations :=
  let jump := zip (· - ·) high low
  let fluxJump := flux axis jump
  ⟨zip (fun d f => (-0.5) * (d - f)) jump fluxJump,
   zip (fun d f => 0.5 * (d + f)) jump fluxJump⟩

private structure Neighbors where
  previous : Nat
  next : Nat
  deriving Inhabited

private def neighbors (n : Nat) (axis : Axis) : Array Neighbors := Id.run do
  let mut result := Array.mkEmpty (n * n)
  for y in [:n] do
    for x in [:n] do
      let beforeX := if x == 0 then n - 1 else x - 1
      let afterX := if x + 1 == n then 0 else x + 1
      let beforeY := if y == 0 then n - 1 else y - 1
      let afterY := if y + 1 == n then 0 else y + 1
      let row := n * y
      result := result.push (match axis with
        | .x => ⟨row + beforeX, row + afterX⟩
        | .y => ⟨n * beforeY + x, n * afterY + x⟩)
  return result

private def sweep (axis : Axis) (adjacent : Array Neighbors) (scale : Float)
    (input accumulated : Array State) : Array State := Id.run do
  let characteristic := input.map (project axis)
  let mut reconstructed := Array.mkEmpty input.size
  for i in [:input.size] do
    let a := adjacent[i]!
    reconstructed := reconstructed.push
      (traces axis characteristic[a.previous]! characteristic[i]! characteristic[a.next]!)
  let mut face := Array.mkEmpty input.size
  for i in [:input.size] do
    let next := adjacent[i]!.next
    face := face.push (split axis reconstructed[i]!.high reconstructed[next]!.low)
  let mut result := Array.mkEmpty input.size
  for i in [:input.size] do
    let localTrace := reconstructed[i]!
    let volume := zip (· - ·) (flux axis localTrace.high) (flux axis localTrace.low)
    let change := zip (· + ·) (zip (· + ·) face[adjacent[i]!.previous]!.plus face[i]!.minus) volume
    result := result.push (zip (fun base delta => base - scale * delta) accumulated[i]! change)
  return result

-- This bound gives ample room for every intermediate: projection and slope
-- differences grow by at most four, and the entire Euler evaluation by less
-- than a factor of one hundred when 0 < scale ≤ 0.2. Recheck each stage input.
private def bounded (a : Float) : Bool := a.isFinite && a.abs ≤ 1e300

private def requireBound (input : Array State) : IO Unit :=
  for q in input do
    unless bounded q.ex && bounded q.ey && bounded q.ez && bounded q.bx && bounded q.byField && bounded q.bz do
      throw (IO.userError "nonfinite or out-of-range replay state")

private def euler (nx ny : Array Neighbors) (scale : Float) (input : Array State) : Array State :=
  let xUpdated := sweep .x nx scale input input
  sweep .y ny scale input xUpdated

@[inline] private def wordAt (bytes : ByteArray) (i : Nat) : UInt64 :=
  bytes[i]!.toUInt64 ||| (bytes[i + 1]!.toUInt64 <<< 8) ||| (bytes[i + 2]!.toUInt64 <<< 16) |||
  (bytes[i + 3]!.toUInt64 <<< 24) ||| (bytes[i + 4]!.toUInt64 <<< 32) |||
  (bytes[i + 5]!.toUInt64 <<< 40) ||| (bytes[i + 6]!.toUInt64 <<< 48) ||| (bytes[i + 7]!.toUInt64 <<< 56)

@[inline] private def pushWord (bytes : ByteArray) (word : UInt64) : ByteArray :=
  bytes.push word.toUInt8 |>.push (word >>> 8).toUInt8 |>.push (word >>> 16).toUInt8
    |>.push (word >>> 24).toUInt8 |>.push (word >>> 32).toUInt8 |>.push (word >>> 40).toUInt8
    |>.push (word >>> 48).toUInt8 |>.push (word >>> 56).toUInt8

private def readField (path : System.FilePath) (cells : Nat) : IO (Array State) := do
  let bytes ← IO.FS.readBinFile path
  unless bytes.size == 48 * cells do
    throw (IO.userError "input must contain exactly six binary64 words per cell")
  let mut input := Array.mkEmpty cells
  for i in [:cells] do
    let offset := 48 * i
    input := input.push ⟨Float.ofBits (wordAt bytes offset), Float.ofBits (wordAt bytes (offset + 8)),
      Float.ofBits (wordAt bytes (offset + 16)), Float.ofBits (wordAt bytes (offset + 24)),
      Float.ofBits (wordAt bytes (offset + 32)), Float.ofBits (wordAt bytes (offset + 40))⟩
  return input

private def writeRecord (out : IO.FS.Handle) (step : Nat) (field : Array State) : IO Unit := do
  let mut bytes := pushWord (ByteArray.emptyWithCapacity (8 + field.size * 48)) step.toUInt64
  for q in field do
    bytes := pushWord bytes q.ex.toBits
    bytes := pushWord bytes q.ey.toBits
    bytes := pushWord bytes q.ez.toBits
    bytes := pushWord bytes q.bx.toBits
    bytes := pushWord bytes q.byField.toBits
    bytes := pushWord bytes q.bz.toBits
  out.write bytes

private def parseNat (name data : String) : IO Nat :=
  match data.toNat? with
  | some n => pure n
  | none => throw (IO.userError s!"{name} must be an unsigned decimal integer")

/-- Replay one field and stream its completed SSPRK2 steps, including step zero. -/
def replay (args : List String) : IO Unit := do
  let [nArg, stepsArg, bitsArg, inputPath, outputPath] := args
    | throw (IO.userError "usage: maxwell-trace N STEPS SCALE_BITS IN OUT")
  let n ← parseNat "N" nArg
  let steps ← parseNat "STEPS" stepsArg
  let bits ← parseNat "SCALE_BITS" bitsArg
  unless n ≥ 3 && 48 * n * n < USize.size && steps > 0 && steps < 2 ^ 64 && bits < 2 ^ 64 do
    throw (IO.userError "invalid grid, step count or scale bits")
  let scale := Float.ofBits bits.toUInt64
  unless scale.isFinite && scale > 0.0 && scale ≤ 0.2 do
    throw (IO.userError "scale must be finite and in (0, 0.2]")
  let initial ← readField inputPath (n * n)
  requireBound initial
  let nx := neighbors n .x
  let ny := neighbors n .y
  IO.FS.withFile outputPath .write fun out => do
    writeRecord out 0 initial
    let mut current := initial
    for step in [:steps] do
      let stage := euler nx ny scale current
      requireBound stage
      let endStage := euler nx ny scale stage
      let mut next := Array.mkEmpty current.size
      for i in [:current.size] do
        next := next.push (zip (fun a b => 0.5 * a + 0.5 * b) current[i]! endStage[i]!)
      requireBound next
      writeRecord out (step + 1) next
      current := next

end MaxwellTrace

def main (args : List String) : IO Unit := MaxwellTrace.replay args
