import CourantKernel.Stencil

namespace CourantKernel.Stencil

private abbrev Cell2D := Fin 3 × Fin 4

-- Advection samples a positive offset along x and a negative offset along y.
private def advection2D : List (ℚ × Cell2D) :=
  [(1 / 2, (0, 0)), (1 / 3, (1, 0)), (1 / 6, (0, -1))]

private def state2D (i : Cell2D) : ℚ :=
  (10 * i.1.val + i.2.val : ℕ)

private theorem advection2D_valid : Valid advection2D := by decide +kernel

example : step advection2D state2D (0, 0) = 23 / 6 := by decide +kernel
example : step advection2D state2D (2, 3) = 97 / 6 := by decide +kernel
example : (∑ i, step advection2D state2D i) = ∑ i, state2D i :=
  step_mass advection2D_valid state2D

private def index2D : Cell2D ≃ Fin 12 := rowMajor2D 3 4

private def values2D : Vector ℚ 12 :=
  Vector.ofFn fun i => state2D (index2D.symm i)

#guard values2D.toArray == #[0, 1, 2, 3, 10, 11, 12, 13, 20, 21, 22, 23]

-- This also executes the materialized update through the compiled evaluator.
#guard (run index2D advection2D 2 values2D).get (index2D (0, 0)) == 68 / 9
example : (run index2D advection2D 0 values2D).get (index2D (2, 3)) = 23 := by decide

private abbrev Cell3D := Fin 3 × Fin 4 × Fin 5

-- Diffusion uses different weights on each axis. The extra x-minus weight adds advection.
private def advectionDiffusion3D : List (ℚ × Cell3D) :=
  [(7 / 16, (0, 0, 0)),
   (1 / 4, (-1, 0, 0)), (1 / 8, (1, 0, 0)),
   (1 / 16, (0, -1, 0)), (1 / 16, (0, 1, 0)),
   (1 / 32, (0, 0, -1)), (1 / 32, (0, 0, 1))]

private def state3D (i : Cell3D) : ℚ :=
  (100 * i.1.val + 10 * i.2.1.val + i.2.2.val : ℕ)

private theorem advectionDiffusion3D_valid : Valid advectionDiffusion3D := by decide +kernel

example : step advectionDiffusion3D state3D (0, 0, 0) = 2085 / 32 := by decide +kernel
example : step advectionDiffusion3D state3D (2, 3, 4) = 5803 / 32 := by decide +kernel
example : (∑ i, step advectionDiffusion3D state3D i) = ∑ i, state3D i :=
  step_mass advectionDiffusion3D_valid state3D

private def index3D : Cell3D ≃ Fin 60 := rowMajor3D 3 4 5

private def values3D : Vector ℚ 60 :=
  Vector.ofFn fun i => state3D (index3D.symm i)

#guard (#[4, 5, 19, 20, 59] : Array (Fin 60)).map values3D.get == #[4, 10, 34, 100, 234]
#guard (run index3D advectionDiffusion3D 1 values3D).get (index3D (2, 3, 4)) == 5803 / 32

example : ¬ Valid ([] : List (ℚ × Cell2D)) := by decide
example : ¬ Valid ([(1 / 2, (0, 0))] : List (ℚ × Cell2D)) := by decide +kernel
example : ¬ Valid ([(2, (0, 0)), (-1, (1, 0))] : List (ℚ × Cell2D)) := by decide
example : Valid ([(1 / 2, (0, 0)), (1 / 2, (0, 0)), (0, (1, 0))] :
    List (ℚ × Cell2D)) := by decide +kernel

end CourantKernel.Stencil
