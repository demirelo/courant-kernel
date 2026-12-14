import CourantKernel.Transport

open CourantKernel.Stencil CourantKernel.Transport

private def state2D (i : Fin 3 × Fin 4) : ℚ :=
  (10 * i.1.val + i.2.val : ℕ)

private def state3D (i : Fin 3 × Fin 4 × Fin 5) : ℚ :=
  (100 * i.1.val + 10 * i.2.1.val + i.2.2.val : ℕ)

-- Opposite signs select opposite neighbors on each axis, including at a periodic seam.
#guard step (upwind2D 3 4 (1 / 3) (-(1 / 6))) state2D (0, 3) == 55 / 6
#guard step (upwind2D 3 4 (-(1 / 3)) (1 / 6)) state2D (2, 0) == 83 / 6

-- The CFL equality makes the center tap zero. All three sampled cells wrap.
example : Valid (upwind3D 3 4 5 (-(1 / 6)) (1 / 3) (-(1 / 2))) := by decide +kernel
#guard step (upwind3D 3 4 5 (-(1 / 6)) (1 / 3) (-(1 / 2))) state3D (2, 0, 4) == 536 / 3

example :
    (∑ i, step (upwind3D 3 4 5 (-(1 / 6)) (1 / 3) (-(1 / 2))) state3D i) = ∑ i, state3D i :=
  upwind3D_mass 3 4 5 _ _ _ (by decide +kernel) state3D

-- Each directional magnitude is below one, but their sum exceeds one.
example : ¬ Valid (upwind2D 3 4 (3 / 4) (-(1 / 2))) := by decide +kernel
example : ¬ Valid (upwind3D 3 4 5 (1 / 2) (-(1 / 3)) (1 / 4)) := by decide +kernel

-- The failed CFL condition can produce a negative value from nonnegative data.
#guard step (upwind2D 3 4 (3 / 4) (-(1 / 2))) (fun i => if i = 0 then 1 else 0) 0 == -(1 / 4)
#guard step (upwind3D 3 4 5 (1 / 2) (-(1 / 3)) (1 / 4))
  (fun i => if i = 0 then 1 else 0) 0 == -(1 / 12)

-- The same criterion applies with unequal physical cell widths.
example : Valid (upwind3D 3 4 5 (2 * (1 / 2) / 3) (-1 * (1 / 2) / 2) (1 * (1 / 2) / 3)) :=
  (upwind3D_physical_valid_iff 3 4 5 2 (-1) 1 (1 / 2) 3 2 3
    (by decide +kernel) (by decide) (by decide) (by decide)).mpr (by decide +kernel)
