import CourantKernel.TensorFlux

/- Enumerate the two ordered contributions of each off-diagonal product.
   The test also consumes all zero coefficients. -/
open CourantKernel.TensorFlux

def main : IO Unit := do
  for degree in [1, 2] do
    let d := degree + 1
    let x := fun i : Nat => legendre (Fin.ofNat 3 (i % d))
    let y := fun i : Nat => legendre (Fin.ofNat 3 (i / d))
    for axis in [0, 1] do
      for k in [:d*d] do
        let u := if axis == 0 then grad (x k) else x k
        let v := if axis == 1 then grad (y k) else y k
        for i in [:d*d] do
          for j in [i:d*d] do
            let w := pair u v (x i) (y i) (x j) (y j)
            let z := merged i j w (pair u v (x j) (y j) (x i) (y i))
            IO.println s!"{degree} {axis} {k} {i} {j} {z.num} {z.den}"
