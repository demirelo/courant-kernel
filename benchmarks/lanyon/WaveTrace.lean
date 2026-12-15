/- Binary64 replay of solver/fv1_spatial.h and its SSPRK2 driver.
   Compare this executable with C. Real-arithmetic results live in WaveFV. -/
namespace WaveTrace

def slopes (factor : Float) (q : Array Float) (i : Nat) : Float × Float :=
  let u := q[i]!
  let a := u - q[(i+q.size-1)%q.size]!
  let b := q[(i+1)%q.size]! - u
  let lo := if a < b then a else b
  let hi := if a > b then a else b
  let h := (0.5 * factor) * ((if lo > 0 then lo else 0) + (if hi < 0 then hi else 0))
  (u-h,u+h)

def stage (factor a d dt dx : Float) (q : Array Float) : Array Float :=
  let pos := if a > 0 then a else 0
  let neg := if a < 0 then a else 0
  let flux := fun (u v : Float) => if d == 0 then 0 else d*((v-u)/dx)
  (Array.range q.size).map fun i =>
    let prev := (i+q.size-1)%q.size
    let next := (i+1)%q.size
    let (l,r) := slopes factor q i
    let change := pos*(l-(slopes factor q prev).2) + neg*((slopes factor q next).1-r) + a*(r-l)
    q[i]! - (dt/dx) * (change - (flux q[i]! q[next]! - flux q[prev]! q[i]!))

def advance (a d dt dx : Float) (q : Array Float) : Array Float :=
  let f := stage 1 a d dt dx
  let v := f (f q)
  (Array.range q.size).map fun i => 0.5*q[i]! + 0.5*v[i]!

def parse (s : String) : Float := Float.ofBits (UInt64.ofNat s.toNat!)

end WaveTrace

def main (args : List String) : IO Unit := do
  let method :: args := args | throw (IO.userError "missing method")
  let count :: args := args | throw (IO.userError "missing step count")
  let a :: d :: dt :: dx :: xs := args.map WaveTrace.parse
    | throw (IO.userError "missing plan")
  let mut q := xs.toArray
  for _ in [:count.toNat!] do
    q := if method == "wave" then
      WaveTrace.stage (1 - a.abs * (dt/dx)) a 0 dt dx q
    else WaveTrace.advance a d dt dx q
    IO.println (String.intercalate " " (q.toList.map (fun x => toString x.toBits)))
