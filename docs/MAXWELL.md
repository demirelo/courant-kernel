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
