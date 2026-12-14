# Euler reproduction plan

## Inputs

Use binary64 on the unit square with ideal-gas $\gamma=1.4$. Copy the
nearest conserved cell into each outflow ghost cell. The Lanyon note gives
the data below in the order pressure, density, x velocity, y velocity.
The jumps are at $x=y=0.8$. Run to $t=0.8$. The note gives no boundary
or time-step rule for this run, so outflow and the time rule below are
reconstruction choices. [Lanyon Euler research note](https://lanyon.ai/research/euler-equations/#2d-riemann-problem)

| Quadrant | Pressure | Density | x velocity | y velocity |
|---|---:|---:|---:|---:|
| Top left | 0.3 | 0.5323 | 1.206 | 0 |
| Top right | 1.5 | 1.5 | 0 | 0 |
| Bottom left | 0.029 | 0.138 | 1.206 | 1.206 |
| Bottom right | 0.3 | 0.5323 | 0 | 1.206 |

Run both published thin-grid problems along both axes on 100, 200 and 400
cells in the direction of motion. The states below use density, normal
velocity and pressure. Set tangential velocity to zero. Run the sonic Sod
problem from $(1,0.75,1)$ and $(0.125,0,0.1)$ with a jump at 0.3 and end time
0.2. Run the double rarefaction from $(1,-2,0.4)$ and $(1,2,0.4)$ with a jump
at 0.5 and end time 0.15. Lanyon identifies the 0.5 location in its preceding
analytic example. [Lanyon 1D simulation examples](https://lanyon.ai/research/euler-equations/#1d-riemann-problems)

## Discretization

- Reconstruct conserved density, both momenta and energy separately with
  two-argument minmod in each direction. Place the two traces at half-cell
  offsets. If a trace has nonfinite data or nonpositive density or internal
  energy, use zero slope for that cell and direction and count the event.
- Use the local Lax–Friedrichs fluctuations with speed $a=\max(|u_n|+c)$ over
  the two traces. Add the difference of physical fluxes across each
  reconstructed cell to the incoming fluctuations. Evaluate the equivalent
  conservative face-flux difference so that both cells share each interface
  flux. Check the flux/fluctuation identity independently.
- Advance both directions with unsplit SSPRK(2,2). Choose each trial step
  from the first stage's maximum face speeds and the remaining time. Target
  $\Delta t\,(a_x/\Delta x+a_y/\Delta y)\le 0.40$ and enforce 0.45 at the
  second stage. Halve and retry if the second-stage CFL or stage positivity
  fails. Stop if retrying cannot make progress. Retain counts for returned
  steps and retries. Never change a cell average to enforce positivity.
- Integrate the boundary flux with the two stage weights $1/2,1/2$. Check
  density, both momenta and energy against this integral. Measure every
  accepted stage's minimum density and pressure.

## Checks and deliverables

- Require constant-state preservation and a 90° rotation check on smaller
  grids with maximum absolute conserved-state errors below $2\times10^{-10}$.
- Compute both 1D references independently with a bracketed exact ideal-gas
  Riemann solve. Integrate conserved values separately between exact wave
  fronts, then recover pressure from the averaged conserved state. Require
  mean absolute density and pressure errors below 0.06 at 100 cells and at
  least a 10% reduction on each grid doubling, separately for each axis.
- Run the quadrant at 100², 200², 400² and 800². Require decreasing mean
  absolute density and pressure differences after conservative restriction
  of the next finer grid. At 800² require diagonal symmetry of density and
  pressure within $5\times10^{-7}$ in maximum absolute difference and
  cumulative mass, momentum and energy balance residuals below $10^{-9}$ in
  absolute domain-integrated units. There is no analytic 2D field reference.
- Save the final 800² density and pressure figures and machine-readable
  diagnostics. Save the raw conserved field once in the workspace `work`
  directory. Include minimums, step and retry counts, and the chosen boundary
  condition. Report native runtime without projection, plotting or I/O.

## Upstream comparison gate

Pin `lanyonai/CompressibleEuler` at `a736aa5f8b17efd225c4692404e2442361d06729`.
Verify the SHA-256 digest of `compressible_euler_2d.c` is
`57c04f1aedeb877363c1814a1d79aa792cd6423fc3e95b9393b179c0333393a6`.
Probe both generated fluxes, minmod traces, speeds and fluctuations on
nontrivial positive states before running the adapter. Gate the full path
on roundoff agreement of components and accepted step counts. If only a
subset matches, use the subset for scoped component checks. Report the
native case without a comparative speed claim. [Pinned upstream C](https://github.com/lanyonai/CompressibleEuler/blob/a736aa5f8b17efd225c4692404e2442361d06729/implementations/compressible_euler_2d.c)

Use one binary with `-O3 -flto -ffp-contract=off -fno-fast-math` when timing
equivalent paths. Both use the same solver driver, memory layout, buffers,
thread count, outputs and machine. Time both run orders. If the direct
component gate fails, report equivalent subset checks without comparing
them with the hosted simulation. Coordinate sustained timed runs with the
other local benchmarks.
