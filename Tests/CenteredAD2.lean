import CourantKernel.CenteredAD2

namespace CourantKernel.CenteredAD2.Test

abbrev Grid := Fin 5 × Fin 4
def x : Grid := (1,0)
def y : Grid := (0,1)
def pulse (i : Grid) : ℚ := if i = 0 then 1 else 0

-- At Pe = 2 the east coefficient vanishes and the pulse moves to the east.
example : update x y (1/8) (fun _ => 1/8) (fun _ => 0) pulse x = 1/4 := by decide +kernel
example : update x y (1/8) (fun _ => 1/8) (fun _ => 0) pulse (-x) = 0 := by decide +kernel
example : update x y (1/8) (fun _ => 0) (fun _ => -1/8) pulse (-y) = 1/4 := by decide +kernel
-- Beyond the face bound, a nonnegative pulse can acquire a negative entry.
example : update x y (1/8) (fun _ => 1/4) (fun _ => 0) pulse (-x) < 0 := by decide +kernel
-- A single nonzero flux creates divergence. Constants then change locally.
example : update x y (1/8) (fun i => pulse i / 16) (fun _ => 0)
    (fun _ => 1) 0 = 7/8 := by decide +kernel

end CourantKernel.CenteredAD2.Test
