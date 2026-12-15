import Init

namespace EulerWavesDeployment

private abbrev State := Array Float

private structure Face where
  conserved : State
  flux : State
  speed : Float
  deriving Inhabited

private def zero : State := #[0.0, 0.0, 0.0, 0.0]

private def components (f : Nat → Float) : State := #[f 0, f 1, f 2, f 3]

-- Strict Apple Clang's measured finite-zero convention preserves -0 in
-- fmin if either equal zero is negative and in fmax if both are negative.
@[inline] private def fpMin (a b : Float) : Float :=
  if a == 0.0 && b == 0.0 then Float.ofBits (a.toBits ||| b.toBits)
  else if a < b then a else b

@[inline] private def fpMax (a b : Float) : Float :=
  if a == 0.0 && b == 0.0 then Float.ofBits (a.toBits &&& b.toBits)
  else if a > b then a else b

@[inline] private def pressure (u : State) : Float :=
  let momentumSq := u[1]! * u[1]! + u[2]! * u[2]!
  (1.4 - 1.0) * (u[3]! - (0.5 * momentumSq) / u[0]!)

@[inline] private def admissible (u : State) (p : Float) : Bool :=
  u[0]! > 0.0 && u[0]!.isFinite && p > 0.0 && p.isFinite

@[inline] private def minmod (left right : Float) : Float :=
  fpMax 0.0 (fpMin left right) + fpMin 0.0 (fpMax left right)

private def reconstruct (before middle after : State) : State × State :=
  let delta := components fun m => 0.5 * minmod (middle[m]! - before[m]!) (after[m]! - middle[m]!)
  (components fun m => middle[m]! - delta[m]!, components fun m => middle[m]! + delta[m]!)

private def physical (axis : Nat) (u : State) (p : Float) : Face :=
  let normal := axis + 1
  let v := u[normal]! / u[0]!
  let sound := Float.sqrt (1.4 * p / u[0]!)
  let flux := components fun m =>
    if m == 0 then u[normal]!
    else if m == 3 then v * (u[3]! + p)
    else if m == normal then v * u[m]! + p
    else v * u[m]!
  ⟨u, flux, v.abs + sound⟩

private def guarded (axis : Nat) (before middle after : State) : Face × Face × Bool :=
  let (lo, hi) := reconstruct before middle after
  let pl := pressure lo
  let ph := pressure hi
  if admissible lo pl && admissible hi ph then
    (physical axis lo pl, physical axis hi ph, false)
  else
    let face := physical axis middle (pressure middle)
    (face, face, true)

private structure SignedWaves where
  minus : State
  plus : State
  speed : Float

private def faceWaves (left right : Face) : SignedWaves :=
  let speed := fpMax left.speed right.speed
  let jump := components fun m => right.flux[m]! - left.flux[m]!
  let dissipation := components fun m => speed * (right.conserved[m]! - left.conserved[m]!)
  ⟨components fun m => 0.5 * (jump[m]! - dissipation[m]!),
   components fun m => 0.5 * (jump[m]! + dissipation[m]!), speed⟩

private def carry (incoming : State) (lo hi : Face) : State :=
  components fun m => incoming[m]! + (hi.flux[m]! - lo.flux[m]!)

private def rate (n : Nat) (incoming outgoing : State) : State :=
  components fun m => (0.0 - Float.ofNat n) * (incoming[m]! + outgoing[m]!)

private def componentProbe (axis : Nat) (before middle after : State) : Array Float :=
  let pl := pressure before
  let pm := pressure middle
  let pr := pressure after
  let valid := fun x => if x then (1.0 : Float) else 0.0
  let (lo, hi) := reconstruct before middle after
  let pLo := pressure lo
  let pHi := pressure hi
  let (minus, plus, flat) := guarded axis before middle after
  let left := physical axis before pl
  let right := physical axis after pr
  let physicalWaves := faceWaves left right
  let traceWaves := faceWaves minus plus
  #[pl, pm, pr, valid (admissible before pl), valid (admissible middle pm), valid (admissible after pr)] ++
    lo ++ hi ++ #[pLo, pHi, valid (admissible lo pLo), valid (admissible hi pHi), valid flat] ++
    minus.conserved ++ minus.flux ++ #[minus.speed] ++ plus.conserved ++ plus.flux ++ #[plus.speed] ++
    left.flux ++ #[left.speed] ++ right.flux ++ #[right.speed] ++
    physicalWaves.minus ++ physicalWaves.plus ++ #[physicalWaves.speed] ++
    traceWaves.minus ++ traceWaves.plus ++ #[traceWaves.speed]

private def newSpeed (old candidate : Float) : Float := if candidate > old then candidate else old

private def sweeps (nx ny : Nat) (q : Array State) : Array Float := Id.run do
  let mut xRates := Array.mkEmpty (nx * ny)
  let mut xSpeed := 0.0
  let mut xCount := 0
  let mut xBoundary := zero
  for y in [:ny] do
    let row := y * nx
    let first := physical 0 q[row]! (pressure q[row]!)
    let mut incoming := zero
    let mut upwind := first
    xSpeed := fpMax xSpeed first.speed
    for x in [1:nx] do
      let right := if x + 1 < nx then x + 1 else x
      let (minus, plus, flat) := guarded 0 q[row + x - 1]! q[row + x]! q[row + right]!
      let face := faceWaves upwind minus
      xRates := xRates.push (rate nx incoming face.minus)
      xCount := xCount + (if flat then 1 else 0)
      xSpeed := newSpeed xSpeed face.speed
      incoming := carry face.plus minus plus
      upwind := plus
    xRates := xRates.push (rate nx incoming zero)
    xBoundary := components fun m => xBoundary[m]! + (first.flux[m]! - upwind.flux[m]!)
    xSpeed := fpMax xSpeed upwind.speed
  let mut allRates := xRates
  let mut ySpeed := 0.0
  let mut yCount := 0
  let mut yBoundary := zero
  let mut upwind := Array.mkEmpty nx
  let mut incoming := Array.mkEmpty nx
  for x in [:nx] do
    let first := physical 1 q[x]! (pressure q[x]!)
    upwind := upwind.push first
    incoming := incoming.push zero
    yBoundary := components fun m => yBoundary[m]! + first.flux[m]!
    ySpeed := fpMax ySpeed first.speed
  for y in [1:ny] do
    let row := y * nx
    let nextRow := if y + 1 < ny then row + nx else row
    for x in [:nx] do
      let i := row - nx + x
      let (minus, plus, flat) := guarded 1 q[i]! q[row + x]! q[nextRow + x]!
      let face := faceWaves upwind[x]! minus
      let yRate := rate ny incoming[x]! face.minus
      allRates := allRates.set! i (components fun m => allRates[i]![m]! + yRate[m]!)
      upwind := upwind.set! x plus
      incoming := incoming.set! x (carry face.plus minus plus)
      yCount := yCount + (if flat then 1 else 0)
      ySpeed := newSpeed ySpeed face.speed
  for x in [:nx] do
    let i := (ny - 1) * nx + x
    let top := upwind[x]!
    let yRate := rate ny incoming[x]! zero
    allRates := allRates.set! i (components fun m => allRates[i]![m]! + yRate[m]!)
    yBoundary := components fun m => yBoundary[m]! - top.flux[m]!
    ySpeed := fpMax ySpeed top.speed
  return xRates.flatten ++ allRates.flatten ++
    #[xSpeed, ySpeed, Float.ofNat xCount, Float.ofNat (xCount + yCount)] ++ xBoundary ++ yBoundary

@[inline] private def wordAt (bytes : ByteArray) (i : Nat) : UInt64 :=
  bytes[i]!.toUInt64 ||| (bytes[i + 1]!.toUInt64 <<< 8) ||| (bytes[i + 2]!.toUInt64 <<< 16) |||
  (bytes[i + 3]!.toUInt64 <<< 24) ||| (bytes[i + 4]!.toUInt64 <<< 32) |||
  (bytes[i + 5]!.toUInt64 <<< 40) ||| (bytes[i + 6]!.toUInt64 <<< 48) |||
  (bytes[i + 7]!.toUInt64 <<< 56)

@[inline] private def pushWord (bytes : ByteArray) (word : UInt64) : ByteArray :=
  bytes.push word.toUInt8 |>.push (word >>> 8).toUInt8 |>.push (word >>> 16).toUInt8
    |>.push (word >>> 24).toUInt8 |>.push (word >>> 32).toUInt8 |>.push (word >>> 40).toUInt8
    |>.push (word >>> 48).toUInt8 |>.push (word >>> 56).toUInt8

private def readInput (path : String) : IO (Array Float) := do
  let bytes ← IO.FS.readBinFile ⟨path⟩
  unless bytes.size > 0 && bytes.size % 8 == 0 && bytes.size <= 2 ^ 24 do
    throw (IO.userError "invalid binary64 input length")
  let result := (Array.range (bytes.size / 8)).map fun i => Float.ofBits (wordAt bytes (8 * i))
  unless result.all Float.isFinite do throw (IO.userError "nonfinite input")
  return result

private def writeOutput (path : String) (result : Array Float) : IO Unit := do
  unless result.all Float.isFinite do throw (IO.userError "nonfinite result")
  let bytes := result.foldl (fun b q => pushWord b q.toBits) (ByteArray.emptyWithCapacity (8 * result.size))
  IO.FS.writeBinFile ⟨path⟩ bytes

private def states (values : Array Float) : Array State :=
  (Array.range (values.size / 4)).map fun i => components fun m => values[4 * i + m]!

private def nat (text label : String) : IO Nat :=
  match text.toNat? with
  | some value => pure value
  | none => throw (IO.userError s!"invalid {label}")

def replay (args : List String) : IO Unit := do
  match args with
  | ["minmax", input, output] =>
      let values ← readInput input
      unless values.size % 2 == 0 do throw (IO.userError "invalid min/max pair count")
      let pairs := (Array.range (values.size / 2)).map fun i =>
        let a := values[2 * i]!
        let b := values[2 * i + 1]!
        #[fpMin a b, fpMax a b, minmod a b]
      writeOutput output pairs.flatten
  | ["components", axisText, input, output] =>
      let axis ← nat axisText "axis"
      unless axis <= 1 do throw (IO.userError "unknown axis")
      let values ← readInput input
      let q := states values
      unless values.size % 12 == 0 && q.all (fun u => admissible u (pressure u)) do
        throw (IO.userError "invalid component input")
      let probes := (Array.range (q.size / 3)).map fun i => componentProbe axis q[3*i]! q[3*i + 1]! q[3*i + 2]!
      writeOutput output probes.flatten
  | ["sweeps", xs, ys, input, output] =>
      let nx ← nat xs "x cell count"
      let ny ← nat ys "y cell count"
      let values ← readInput input
      let q := states values
      unless nx > 0 && ny > 0 && 4 * nx * ny == values.size && q.all (fun u => admissible u (pressure u)) do
        throw (IO.userError "invalid grid or state")
      writeOutput output (sweeps nx ny q)
  | _ => throw (IO.userError "usage: euler-waves-deployment minmax|components|sweeps [axis|NX NY] IN OUT")

end EulerWavesDeployment

def main (args : List String) : IO Unit := EulerWavesDeployment.replay args
