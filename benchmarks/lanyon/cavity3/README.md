# Third-order PEC Maxwell cavity

The higher-order Courant Kernel method passed all 62 checks on an Apple M4 Max.
It reduced the mean absolute Gaussian `Ez` error by 4.41 to 28.89 times across
the six original grid and time combinations. The eight manufactured fields
converged at orders of 2.984 to 3.159 on the `100²` to `200²` refinement.
[Frozen plan](PLAN.md) · [Numerical record](results-m4-max.json)

## Method

The test advances the eight-field vacuum perfectly hyperbolic Maxwell system
in `[-1,1]²` with unit light and cleaning speeds and perfectly conducting
walls. It uses the original [metal-box benchmark](../pec/README.md) initial
data, PEC parity, independent modal cell averages, and fixed time schedule.
At each face, the solver applies a third-order linear upwind stencil to cell
averages. It reflects two layers of averages at each wall. The normal flux
matrix `A` has speeds `−1` and `+1`, so the unit-speed characteristic upwind
flux equals `(A(qL + qR) − (qR − qL))/2`. The solver sums both directional
flux differences and uses SSPRK(3,3) at a summed Courant number of at most 0.4.

The C check compares both wall layers and the complete time step against an
independent characteristic stencil. It tests both coordinate directions,
including the smallest supported grid, `2²`. It also checks the wall algebra,
preservation of a compatible constant, and repeat and in-place solves.

## Gaussian pulse

| Time | Cells per axis | Original `Ez` error | Third-order `Ez` error | Third-order energy loss |
| ---: | ---: | ---: | ---: | ---: |
| 0.4 | 50 | 4.8763e−3 | 9.6689e−4 | 1.470% |
| 0.4 | 100 | 1.5487e−3 | 1.2978e−4 | 0.198% |
| 0.4 | 200 | 4.7305e−4 | 1.6375e−5 | 0.025% |
| 1.5 | 50 | 1.7686e−2 | 4.0125e−3 | 4.969% |
| 1.5 | 100 | 6.4573e−3 | 6.0015e−4 | 0.729% |
| 1.5 | 200 | 2.2089e−3 | 7.7415e−5 | 0.094% |

The `Ez` refinement orders were 2.897 and 2.987 at `t=0.4`, and 2.741 and
2.955 at `t=1.5`. The maximum symmetry error was `1.083e−15`. The four
inactive fields stayed exactly zero. Mean absolute centered magnetic
divergence decreased on both refinements at both times. Every mean absolute
`ψ` value was below `1.35e−17`, within the frozen `1e−12` floor. At `t=1.5`,
the even-wall reference gave errors 227 and 1,760 times the PEC reference
errors on the `100²` and `200²` grids. [Original numerical record](../pec/results-m4-max.json)

## Manufactured mixed modes

The manufactured solution activated all eight fields and both divergence waves
at `t=0.47`. The largest component mean absolute error dropped from `9.05e−5`
on `64²` to `2.40e−5` on `100²` and `3.03e−6` on `200²`. The third-order gate
used the one frozen pair `100²` to `200²`. The verifier observed zero positive
energy increments across all completed steps in the nine Gaussian and
manufactured runs.

The results cover the smooth cavity tests for Courant Kernel. Public component
agreement and paired timing apply to the original characteristic-limiter tier.

## Reproduce

Use Python 3.10 or newer with NumPy and a C11 Clang compiler. The verifier builds
and runs the C test before the numerical checks.

```sh
python3 benchmarks/lanyon/cavity3/verify.py --output /tmp/cavity3-results.json
```
