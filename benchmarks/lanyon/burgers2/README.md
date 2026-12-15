# Two-dimensional inviscid Burgers DG

Courant Kernel solves $u_t+(u^2/2)_x+(u^2/2)_y=0$ on the periodic unit square with modal discontinuous Galerkin methods of degrees 1 and 2. Both volume paths passed the independent residual and convergence checks. The generated volume and the exact Gauss volume agreed within $7.86\times10^{-16}$ in maximum absolute modal coefficient difference across all 18 complete solves.

## Reproduce

From the repository root, run the commands below with Python 3, NumPy, and Clang. The script uses the Apple M4 target by default on Apple Silicon. Use `--target=` to omit the CPU flag.

```sh
python3 tools/synthesize_burgers2.py --check
python3 benchmarks/lanyon/burgers2/verify.py --output burgers2-replay.json
```

The [Apple M4 Max archive](results-m4-max.json) records the compiler, flags, source and initial-state digests, residual errors, accuracy, and stage counts. Check the [experiment requirements](../../../docs/BURGERS2-PRD.md) for acceptance thresholds.

## Spatial and time discretization

Store each cell in row-major order with the x index varying fastest. Within each cell, store the coefficient of $P_i(\xi) P_j(\eta)$ at $i+(p+1)j$. The [generator](../../../tools/synthesize_burgers2.py) integrates Legendre products by exact rational convolution. It combines symmetric input pairs before it rounds coefficients to binary64. The [generated code](../../../solver/burgers2_volume_generated.h) evaluates the two directional weak volumes. The [tensor flux formalization](../../../CourantKernel/TensorFlux.lean) and [coefficient test](../../../tools/test_tensor_flux.py) cover the exact real formulas and emitted coefficient positions. The numerical checks below cover the floating-point implementation.

The Gauss path uses precomputed nodes, half-weight products, basis values, and derivatives. It rounds each exact half-weight product once to binary64. Both kernels use disjoint modal input and volume output buffers. It shares a sum-factorized evaluation of $u^2/2$ at $2\times2$ points for degree 1 and $4\times4$ points for degree 2, then tests the flux against both directional bases. The driver integrates local Lax–Friedrichs flux at four transverse nodes on each periodic east or north face. Both neighboring cells use the same face moments. It applies $2/\Delta x$ and $2/\Delta y$ to the directional residuals, then multiplies their sum by the inverse tensor Legendre mass.

The time integrator uses unsplit SSPRK3 and $N=\lceil (T/0.08)(n_x+n_y)\rceil$, with $\Delta t=T/N$. This binary64 order of operations gives 30, 60 and 120 steps for $T=0.1$ on the three square grids. The code checks that every coefficient is finite and that the sum of absolute modal coefficients in each cell stays at or below one at initialization and after every stage. It records maximum absolute drift of the integral of $u$. The solver has no limiter or retries. Its test cases end before shock formation.

## Residual and API checks

| Degree | Single basis inputs | Pair sums | Signed random inputs | Largest scaled volume error, either path | Largest scaled stencil difference, either path |
|---|---:|---:|---:|---:|---:|
| 1 | 4 | 6 | 256 | $1.40\times10^{-15}$ | $8.89\times10^{-16}$ |
| 2 | 9 | 36 | 256 | $3.07\times10^{-15}$ | $6.11\times10^{-15}$ |

The independent volume oracle uses $8\times8$ Gauss quadrature. It scales each mode's absolute difference by the larger of one and the sum of absolute input-pair contributions. All errors meet the $10^{-12}$ threshold. Both paths pass the $10^{-11}$ threshold for signed $5\times3$ stencils, independent SSPRK3 steps, constant states, axis exchange, both one-dimensional reductions, and the $1\times1$ periodic grid.

The public CK solve supports in-place and partially overlapping buffers through its internal copy. The internal residual requires disjoint buffers and checks for overlap. The API test verifies output preservation after invalid input, nonfinite input, and bound violations. For the two-cell bound test, the initial modal sums equal one. The independent first-stage sums reach 1.012 for degree 1 and 1.042 for degree 2. Both solves stop after that stage and leave output untouched.

## Smooth pre-shock solves

The test initializes by $8\times8$ Gauss projection. It obtains the reference at $T=0.1$ by bisection on $u-u_0(x-Tu,y-Tu)=0$. The directional derivative bounds give contraction constants at most 0.377 for the single mode, 0.220 for the mixed wave, and zero for the stationary wave. The largest computed characteristic residual is $7.78\times10^{-16}$.

The script evaluates the full modal polynomial error with $8\times8$ and $12\times12$ Gauss quadrature. Its reference gap is the larger of the change in this measured $L^2$ error and the $L^2$ difference between the two modal reference projections. The largest reference gap is $1.96\times10^{-7}$ of the computed field error, below the 1% gate. The archived mean errors use the cell means of the order-12 projection.

| Initial field | Degree | Full-field $L^2$ at $48^2$ | Cell-mean $L^1$ at $48^2$ | $L^2$ rate $12^2\to24^2$ | $L^2$ rate $24^2\to48^2$ |
|---|---:|---:|---:|---:|---:|
| $0.35+0.2\sin(2\pi(x+2y))$ | 1 | $7.605\times10^{-4}$ | $6.836\times10^{-5}$ | 1.808 | 1.898 |
| $0.35+0.2\sin(2\pi(x+2y))$ | 2 | $2.966\times10^{-5}$ | $9.427\times10^{-7}$ | 2.780 | 2.888 |
| $0.2\sin(2\pi x)+0.15\cos(2\pi y)$ | 1 | $1.761\times10^{-4}$ | $5.627\times10^{-6}$ | 1.849 | 1.906 |
| $0.2\sin(2\pi x)+0.15\cos(2\pi y)$ | 2 | $2.081\times10^{-6}$ | $5.963\times10^{-8}$ | 2.815 | 2.959 |
| $0.2\sin(2\pi(x-y))$ | 1 | $2.062\times10^{-4}$ | $9.493\times10^{-7}$ | 1.804 | 1.920 |
| $0.2\sin(2\pi(x-y))$ | 2 | $2.213\times10^{-6}$ | $8.493\times10^{-8}$ | 2.758 | 2.900 |

The table shows the generated path. Both paths pass the rate floors of 1.7 for degree 1 and 2.5 for degree 2 on both refinements. Both reach the prescribed time with the same number of residual and face-node evaluations. The largest observed modal bound is 0.702 and the largest absolute mass drift is $8.83\times10^{-15}$. These results cover the local CK solver and its smooth tests. The [public component probes](../burgers2_probe/) and [complete-solve timing protocol](../burgers2_time/) define the separate comparison scope.
