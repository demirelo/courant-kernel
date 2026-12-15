# What the Maxwell proof covers

A plane wave can travel in either direction. CK first separates the two
directions. It limits each wave independently so that a steep change in one
wave does not set the slope of its counterpart.

## Follow a pair of fields

For a wave along x, take the electric field Ez and the magnetic field By.
The variables Ez − By and Ez + By travel with speeds +1 and −1 in the
normalized model. The remaining transverse pair uses the opposite sign
convention. CK repeats the construction along y with a different pairing.

| Direction | Electric field | Magnetic field | Positive wave | Negative wave |
| --- | --- | --- | --- | --- |
| x | Ey | Bz | Ey + Bz | Ey − Bz |
| x | Ez | By | Ez − By | Ez + By |
| y | Ex | Bz | Ex − Bz | Ex + Bz |
| y | Ez | Bx | Ez + Bx | Ez − Bx |

The [line proof](../CourantKernel/MaxwellLine.lean) starts from the physical
update. It reconstructs the left and right fields from limited wave slopes,
splits the jump across each interface, and includes the flux change inside
each cell. Lean proves the projection gives exactly the scalar minmod Euler
update. A second theorem extends that result to the two-stage Runge–Kutta
step. With positive spacing, nonnegative time step and a directional
Courant number at most 2/3, the sum of absolute jumps in each wave cannot
increase. Each transverse component keeps its sum over a periodic line.
The two fields along the direction of propagation keep their values in
every cell.

## What survives in two dimensions

The [plane proof](../CourantKernel/MaxwellPlane.lean) covers the unsplit
update on a periodic square grid. At each stage the solver computes both
directional changes from the same input. It subtracts the x contribution
first and the y contribution second. Each electric and magnetic component
keeps its sum over the grid at every stage, through the final blend and
after any number of steps. Conservation of these sums does not imply
conservation of energy.

If a field starts uniform in y, both stages preserve that property and the
full update equals the x line update on each row. The same holds with x
and y interchanged. For these fields the characteristic variation bound
therefore applies to repeated two-dimensional steps. The scale lemma uses
the real inequality 0 ≤ 2 Δt/Δx ≤ 2/5. The native binary64 planner and
its rounding are separate from this theorem.

## A test that separates line evolution from two-dimensional evolution

Use a periodic 4×4 grid and one time step of 1/32. Set
Ez = By = f and Bx = −f. The other three components vanish.
At cell (i,j) use entry (i+j) modulo four of the list [0, 1, 0, −1].
The centered magnetic divergence vanishes because the two differences
cancel. The electric divergence also vanishes.

At the start, Ez − By is zero everywhere. After the full step, the row
at j = 0 is [75, −29, −75, 29] divided by 512. Each other row is a cyclic
shift. The variation of that characteristic along x increases from zero
to **75/128**. The y derivative of Bx contributes to the change in Ez.
This coupling is part of the Maxwell equations. The line theorem does
not constrain this two-dimensional change.

The [regression test](../tools/test_maxwell_line.py) calculates these
values with rational arithmetic and compares all 96 output components
with the C solver. A second input uses f(i) independent of j and Bx = 0.
It leaves Ez − By exactly zero.

```sh
lake build --wfail Tests.R23Signatures Tests.R23AxiomAudit
python3 tools/test_maxwell_line.py
```

## Compare C and Lean on finite inputs

The [execution report](../benchmarks/lanyon/maxwell_trace/README.md)
compares the C solver with a separate Lean Float implementation. It checks
every component in each initial field and after every full step. All
6,441,708 binary64 words in 317 frames from 13 cases matched, including
signed zeros. The original diagonal wave accounts for 70 frames on a
100×100 grid. The remaining cases exercise both wave directions,
polarizations, periodic seams, mixed fields, dense data and signed zeros.
The variable longitudinal fields test the stationary part of the discrete
operator. They need not satisfy the source-free divergence constraints.

The numerical replay checks a finite set of executions. Neither the real
theorems nor this bit comparison verify an arbitrary compiled program.
The [replay instructions](REPLAY.md) include the commands for both checks.
