# Inviscid Burgers modal DG

Both degrees passed all 318 checks across 26 grid, time, and limiter
configurations on an Apple M4 Max. The pre-shock mean absolute cell-average
error converged at orders 2.881 and 2.946 for degree 1, and 3.710 and 3.940 for
degree 2. These are observed orders for cell averages on the two tested
refinements. [Frozen checks](../../../docs/BURGERS-DG-PRD.md) · [Numerical record](results-m4-max.json)

## Solver and reference

The solver uses unnormalized Legendre modes on the uniform mesh of `[0,1]`.
It initializes the sine by 16-point Gaussian L2 projection and projects the
pulse by exact integration. Its weak residual uses degree-exact two- or
three-point Gauss volume quadrature and local Lax–Friedrichs face fluxes.
SSPRK3 uses a CFL limit of 0.1. It checks the absolute polynomial maximum at
the two endpoints and at each interior vertex. The driver halves the time step
when an SSPRK stage exceeds the limit, up to 12 halvings. It returns the last
accepted field on a nonfinite stage or when it reaches a step or retry limit.
The net outward flux uses stage weights `1/6`, `1/6`, `2/3`. The largest
mass balance residual over any completed step was `8.61e−16`.

The sine uses periodic boundaries. The pulse uses a zero exterior state at
the left boundary and the interior trace as the exterior state on the right,
which assumes outflow there. The analytic pulse stays strictly inside the
domain at both output times. The first limited stage assumes bounded initial
nodes. On both tested grids the pulse edges coincide with cell faces, so the
projected initial nodes are exactly zero or one. The verifier uses the finite-volume report's
entropy characteristic branch and analytic pulse averages. It checks the
sine reference against 8- and 16-point quadrature split at the shock.
[Finite-volume cases and inputs](../burgers/README.md)

For limited pulse runs, the solver applies the limiter after each SSPRK stage.
It applies three-argument minmod to each edge deviation and the two neighboring
mean jumps. At the left wall the ghost mean is zero. At the right wall the ghost
mean equals the interior mean. If either deviation changes, the solver sets the
quadratic mode to zero and replaces the coefficient of `P1(ξ)=ξ` with the
minmod of that coefficient and the two mean jumps. It then multiplies both
higher modes by the largest factor in `[0,1]` allowed by the range at the two
edges and midpoint. This scaling leaves the cell mean intact. The verifier
measures the full polynomial extrema, including interior extrema away from
the three limiter nodes.

## Shocked cases at 256 cells

| Case and time | Degree | Limiter | Cell-average mean absolute error | Shock error in cells | Polynomial range | Total variation of means |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| Sine, 0.30 | 1 | Off | 1.9890e−4 | 0 | [−1.3224, 1.3224] | 3.8453 |
| Sine, 0.30 | 2 | Off | 1.2770e−4 | 0 | [−1.1464, 1.1464] | 3.8454 |
| Pulse, 0.25 | 1 | Off | 1.2038e−3 | 0 | [−0.0657, 1.3279] | 2.0478 |
| Pulse, 0.25 | 1 | On | 2.0495e−3 | 0 | [0, 1] | 2.0000 |
| Pulse, 0.25 | 2 | Off | 4.7294e−4 | 0 | [−0.0092, 1.1890] | 2.0313 |
| Pulse, 0.25 | 2 | On | 2.0109e−3 | 0 | [0, 1] | 2.0000 |
| Pulse, 0.75 | 1 | Off | 8.4992e−4 | 0.233 | [−0.0611, 1.1935] | 1.6943 |
| Pulse, 0.75 | 1 | On | 9.7391e−4 | 0.233 | [0, 0.8062] | 1.6123 |
| Pulse, 0.75 | 2 | Off | 3.0773e−4 | 0.233 | [−0.3235, 0.9322] | 1.6373 |
| Pulse, 0.75 | 2 | On | 9.3436e−4 | 0.233 | [0, 0.8063] | 1.6125 |

The limiter reduced the worst polynomial range violation at every tested pulse
size and time. Each limited pulse error decreased from 128 to 256 cells. The
largest limited shock-position error was 0.384 cells. In the limited runs the
maximum accepted `dt/dx` was 0.12536. All initial nodes were in `[0,1]`.
The largest exact post-limiter node comparison outside that range was
`2.96e−34`, with zero exceptions above `1e−10`. The largest stage-mean
violation was `1.64e−69`. The range and variation measurements apply to these
tests.

## Pinned components

The raw fluxes and face traces matched the independent probes. Nonzero-speed
face fluctuations agreed within `1.12e−16`, weak volume integrals within
`1.12e−15`, and assembled residuals within `2.28e−13`. Both pinned files
produced nonfinite fluctuations at zero/zero. The adapter uses the analytic
zero flux at that face. Native and adapted outputs agreed within `1.96e−13`
in the largest modal difference over the shared-driver tests. These
comparisons use the local boundary, time step and limiter choices. The
experiment reports accuracy and component agreement. [Pin and adapter details](ADAPTER.md)

## Reproduce

Use Python 3.10 or newer with NumPy, and a C11 Clang compiler. The verifier
downloads and checks both pinned source files. Supply `--source-dir` to use
local copies of their `implementations` directory. The JSON records the
compiler commands, with `$BUILD` standing for a fresh temporary directory.

```sh
python3 benchmarks/lanyon/burgers_dg/verify.py --output /tmp/burgers-dg.json
```
