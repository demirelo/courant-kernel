# Third-order PEC cavity test plan

## Discretization

Use the existing eight-field vacuum PHM flux matrices and PEC parity in the square
`[-1,1]^2`. Set the light and cleaning speeds to one and use zero damping. Use two
layers of reflected cell averages at each wall. At a face between cells `i` and
`i+1`, reconstruct the left state as `(-q[i-1] + 5 q[i] + 2 q[i+1])/6` and
the right state as `(2 q[i] + 5 q[i+1] - q[i+2])/6`. Apply
`F = (A(qL + qR) - (qR - qL))/2` in physical variables. The directional
matrices are linear with eigenvalues of magnitude one, so reconstruction and
characteristic projection commute. Normal fluxes on cell averages suffice for
this constant-coefficient system.

Take the unsplit sum of the two flux differences and advance with SSPRK(3,3).
Divide each requested output time into equal steps using the original time
schedule with a summed Courant ceiling of 0.4. Use binary64 with contraction and
fast math disabled. The C checks must independently verify both layers and both
walls of the one-dimensional stencil on each axis, including the minimum
supported grid size of two. Compare a complete SSPRK step with an independently
assembled operator. Require a maximum absolute gap of `2e-14` for the independent
operator and full-step comparisons. Require exact PEC matrix relations, exact
preservation of a wall-compatible constant, and exact repeat and in-place
solutions. Check that invalid and nonfinite inputs return the expected status
and leave the output field intact.

## Frozen numerical checks

- Use the original Gaussian cell averages and the original independent PEC modal
  cell-average reference. Use grids with 50, 100, and 200 cells per axis and
  output times 0.4 and 1.5. Preserve the original thresholds for the modal
  reference, Gaussian symmetry, inactive fields, completed-step energy increase,
  and even-wall negative control. Both consecutive Gaussian `Ez` mean absolute
  error orders at each output time must exceed 1.5, and each of the six errors
  must be lower than the archived original Courant Kernel value.
- For Gaussian mean absolute `ψ` and centered magnetic divergence, each
  refinement must reduce the value unless **both** values are below `1e-12`.
  Record the original diagnostic even when the floor applies.
- Retain the original 64² manufactured mixed-mode check at time 0.47, including
  activation of all eight fields and both divergence waves. Also run 100² and
  200² with analytic initial and exact final cell averages from the same
  manufactured reference. The 100²-to-200² mean absolute error order must
  exceed 2.5 in **all eight components**. Use the original energy gate on all
  three grids.
- Read the original archived results as the comparator. Record results, input
  and source identities, and the gate outcomes in `results-m4-max.json` in this
  directory. Paired timing and pin checks apply to the original PEC tier only.
