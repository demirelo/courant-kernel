import Init

namespace MatrixWaveDeployment

-- Each block comes directly from the supplied signed partial permutation.
-- A pair stores the lower component first, regardless of the coupling sign.
private inductive Block
  | single (i : Nat) (speed : Int)
  | pair (i j : Nat) (sign : Int)

private def blocks (n : Nat) (a : Array Int) : IO (Array Block) := do
  let mut result := #[]
  for i in [:n] do
    let mut entries : Array (Nat × Int) := #[]
    for j in [:n] do
      let entry := a[i * n + j]!
      if entry != a[j * n + i]! then throw (IO.userError "matrix must be symmetric")
      if entry != 0 then entries := entries.push (j, entry)
    match entries.toList with
    | [] => result := result.push (.single i 0)
    | [(j, sign)] =>
      if i == j then result := result.push (.single i sign)
      else if i < j then result := result.push (.pair i j sign)
    | _ => throw (IO.userError "matrix must have at most one nonzero entry per row")
  return result

@[inline] private def signed (sign : Int) (f : Float) : Float :=
  if sign == -1 then -f else f

@[inline] private def minmod (a b : Float) : Float :=
  if a > 0.0 && b > 0.0 then
    if a <= b then a else b
  else if a < 0.0 && b < 0.0 then
    if a >= b then a else b
  else 0.0

@[inline] private def traces (before center after : Float) : Float × Float :=
  let offset := 0.5 * minmod (center - before) (after - center)
  (center - offset, center + offset)

@[inline] private def encode (sign : Int) (a b : Float) : Float × Float :=
  let v := signed sign b
  (0.5 * (a + v), 0.5 * (a - v))

@[inline] private def decode (sign : Int) (h l : Float) : Float × Float :=
  (h + l, signed sign (h - l))

private structure Grid where
  nx : Nat
  ny : Nat
  components : Nat
  steps : Nat
  scaleX : Float
  scaleY : Float
  x : Array Block
  y : Option (Array Block)

@[inline] private def previous (g : Grid) (y : Bool) (i : Nat) : Nat :=
  if y then
    if i < g.nx then i + (g.ny - 1) * g.nx else i - g.nx
  else
    if i % g.nx == 0 then i + g.nx - 1 else i - 1

@[inline] private def following (g : Grid) (y : Bool) (i : Nat) : Nat :=
  if y then
    if i + g.nx >= g.nx * g.ny then i % g.nx else i + g.nx
  else
    if (i + 1) % g.nx == 0 then i + 1 - g.nx else i + 1

private def direction (g : Grid) (y : Bool) (modes : Array Block) (q : Array Float) :
    Array Float := Id.run do
  let cells := g.nx * g.ny
  let mut left := Array.replicate q.size 0.0
  let mut right := Array.replicate q.size 0.0
  for cell in [:cells] do
    let b := previous g y cell * g.components
    let c := cell * g.components
    let a := following g y cell * g.components
    for mode in modes do
      match mode with
      | .single i _ =>
        let (lo, hi) := traces q[b+i]! q[c+i]! q[a+i]!
        left := left.set! (c+i) lo
        right := right.set! (c+i) hi
      | .pair i j s =>
        let (bh, bl) := encode s q[b+i]! q[b+j]!
        let (ch, cl) := encode s q[c+i]! q[c+j]!
        let (ah, al) := encode s q[a+i]! q[a+j]!
        let (loH, hiH) := traces bh ch ah
        let (loL, hiL) := traces bl cl al
        let (loI, loJ) := decode s loH loL
        let (hiI, hiJ) := decode s hiH hiL
        left := (left.set! (c+i) loI).set! (c+j) loJ
        right := (right.set! (c+i) hiI).set! (c+j) hiJ
  let mut minus := Array.replicate q.size 0.0
  let mut plus := Array.replicate q.size 0.0
  for cell in [:cells] do
    let c := cell * g.components
    let a := following g y cell * g.components
    for mode in modes do
      match mode with
      | .single i speed =>
        let jump := left[a+i]! - right[c+i]!
        if speed == -1 then minus := minus.set! (c+i) (-jump)
        else if speed == 1 then plus := plus.set! (c+i) jump
      | .pair i j s =>
        let (h, l) := encode s (left[a+i]! - right[c+i]!) (left[a+j]! - right[c+j]!)
        minus := (minus.set! (c+i) (-l)).set! (c+j) (signed s l)
        plus := (plus.set! (c+i) h).set! (c+j) (signed s h)
  let mut change := Array.replicate q.size 0.0
  for cell in [:cells] do
    let b := previous g y cell * g.components
    let c := cell * g.components
    for mode in modes do
      match mode with
      | .single i speed =>
        let jump := right[c+i]! - left[c+i]!
        let volume := if speed == 0 then 0.0 else signed speed jump
        let value := (plus[b+i]! + volume) + minus[c+i]!
        change := change.set! (c+i) value
      | .pair i j s =>
        let vi := signed s (right[c+j]! - left[c+j]!)
        let vj := signed s (right[c+i]! - left[c+i]!)
        change := (change.set! (c+i) ((plus[b+i]! + vi) + minus[c+i]!))
          |>.set! (c+j) ((plus[b+j]! + vj) + minus[c+j]!)
  return change

private def euler (g : Grid) (q : Array Float) : Array Float := Id.run do
  let x := direction g false g.x q
  let mut result := Array.mkEmpty q.size
  match g.y with
  | none =>
    for i in [:q.size] do
      result := result.push (q[i]! - g.scaleX * x[i]!)
  | some modes =>
    let y := direction g true modes q
    for i in [:q.size] do
      result := result.push (q[i]! - (g.scaleX * x[i]! + g.scaleY * y[i]!))
  return result

@[inline] private def wordAt (bytes : ByteArray) (i : Nat) : UInt64 :=
  bytes[i]!.toUInt64 ||| (bytes[i + 1]!.toUInt64 <<< 8) ||| (bytes[i + 2]!.toUInt64 <<< 16) |||
  (bytes[i + 3]!.toUInt64 <<< 24) ||| (bytes[i + 4]!.toUInt64 <<< 32) |||
  (bytes[i + 5]!.toUInt64 <<< 40) ||| (bytes[i + 6]!.toUInt64 <<< 48) |||
  (bytes[i + 7]!.toUInt64 <<< 56)

@[inline] private def pushWord (bytes : ByteArray) (word : UInt64) : ByteArray :=
  bytes.push word.toUInt8 |>.push (word >>> 8).toUInt8 |>.push (word >>> 16).toUInt8
    |>.push (word >>> 24).toUInt8 |>.push (word >>> 32).toUInt8 |>.push (word >>> 40).toUInt8
    |>.push (word >>> 48).toUInt8 |>.push (word >>> 56).toUInt8

private def readMatrix (input : ByteArray) (k n : Nat) : IO (Array Block) := do
  let mut entries := Array.mkEmpty (n * n)
  for i in [:n * n] do
    let w := wordAt input (8 * (k + i))
    let value : Int ←
      if w == 0 then pure 0 else if w == 1 then pure 1
      else if w == 0xffffffffffffffff then pure (-1)
      else throw (IO.userError "invalid signed matrix entry")
    entries := entries.push value
  blocks n entries

-- Express a nonnegative finite Float in units of the least positive subnormal.
-- The finite and sign checks in decodeInput precede this computation.
private def scaleUnits (value : Float) : Nat :=
  let bits := value.toBits
  let fraction := (bits &&& 0xfffffffffffff).toNat
  let exponent := ((bits >>> 52) &&& 0x7ff).toNat
  if exponent == 0 then fraction else (2 ^ 52 + fraction) * 2 ^ (exponent - 1)

private def decodeInput (bytes : ByteArray) : IO (Grid × Array Float) := do
  unless bytes.size >= 56 do throw (IO.userError "missing replay header")
  let d := (wordAt bytes 0).toNat
  let nx := (wordAt bytes 8).toNat
  let ny := (wordAt bytes 16).toNat
  let n := (wordAt bytes 24).toNat
  let steps := (wordAt bytes 32).toNat
  let sx := Float.ofBits (wordAt bytes 40)
  let sy := Float.ofBits (wordAt bytes 48)
  let count := nx * ny * n
  let offset := 7 + d * n * n
  unless (d == 1 || d == 2) && n > 0 && n <= 6 && nx > 0 && ny > 0 &&
      (d == 2 || (ny == 1 && sy == 0.0)) &&
      count * (1 + 3 * steps) <= 2 ^ 24 &&
      sx.isFinite && sy.isFinite && sx >= 0.0 && sy >= 0.0 &&
      decide (scaleUnits sx + scaleUnits sy ≤ 2 ^ 1073) do
    throw (IO.userError "invalid replay grid or scale")
  unless bytes.size == 8 * (offset + count) do throw (IO.userError "invalid replay input length")
  let x ← readMatrix bytes 7 n
  let y ← if d == 2 then some <$> readMatrix bytes (7 + n*n) n else pure none
  let mut q := Array.mkEmpty count
  for i in [:count] do
    let value := Float.ofBits (wordAt bytes (8 * (offset + i)))
    unless value.isFinite do throw (IO.userError "nonfinite initial state")
    q := q.push value
  return (⟨nx, ny, n, steps, sx, sy, x, y⟩, q)

private def writeFrame (out : IO.FS.Handle) (step phase : Nat) (field : Array Float) : IO Unit := do
  unless field.all Float.isFinite do
    throw (IO.userError s!"nonfinite computed state at step {step}, phase {phase}")
  let mut bytes := ByteArray.emptyWithCapacity (8 * (field.size + 2))
  bytes := pushWord (pushWord bytes step.toUInt64) phase.toUInt64
  for v in field do bytes := pushWord bytes v.toBits
  out.write bytes

def replay (args : List String) : IO Unit := do
  let [input, output] := args |
    throw (IO.userError "usage: matrix-wave-deployment INPUT OUTPUT")
  let (g, initial) ← decodeInput (← IO.FS.readBinFile ⟨input⟩)
  let out ← IO.FS.Handle.mk ⟨output⟩ .write
  writeFrame out 0 0 initial
  let mut q := initial
  for step in [1:g.steps + 1] do
    let first := euler g q
    writeFrame out step 1 first
    let second := euler g first
    writeFrame out step 2 second
    let mut next := Array.mkEmpty q.size
    for i in [:q.size] do next := next.push (0.5 * (q[i]! + second[i]!))
    writeFrame out step 3 next
    q := next

end MatrixWaveDeployment

def main (args : List String) : IO Unit := MatrixWaveDeployment.replay args
