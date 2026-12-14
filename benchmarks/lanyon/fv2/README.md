# Periodic 2D finite volumes

Courant Kernel and the local Lanyon component adapter use the same cell-average initialization, uniform periodic mesh, spatial traversal, and SSPRK2 time integrator. Each stage computes every oriented face flux once. For rotation, minmod limits two normal differences and the face speed selects the upwind reconstruction. For Y-only diffusion, the Y flux uses a centered normal gradient. The shared step count rounds up to the next multiple that lands on all output times. Both paths compile with LTO. [Native C implementation](../../../solver/fv2.c) · [Pinned Lanyon components](https://github.com/lanyonai/AdvectionDiffusion/tree/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations)

## Rigid rotation

The primary cosine hump uses radius 0.2, initial center (0.25, 0.5), angular velocity 1, and the unit square. It follows Hakim’s written prescription. The alternative radius 0.15 matches the approximate support in Lanyon’s lineout and the radius in Hakim’s linked input. Both cases run to 2π, with checkpoints every quarter turn. The local scalar boundary is periodic. The velocity’s normal component agrees at opposite faces and its tangential component jumps across the seam. The analytic hump remains inside the square. Input and reference cell averages use tensor Gauss–Legendre quadrature of the exact rotated hump. The order-40 and order-72 initializations agreed within the stated quadrature tolerance near the edge of the hump. [Hakim prescription](https://ammar-hakim.org/sj/je/je12/je12-poisson-bracket.html#rigid-body-rotating-flow) · [Lanyon rotation figures](https://lanyon.ai/research/advection-diffusion/#2d-advection-diffusion)

| Grid | Radius 0.20 mean absolute error | Radius 0.20 peak | Radius 0.15 mean absolute error | Radius 0.15 peak |
| ---: | ---: | ---: | ---: | ---: |
| 32² | 0.011981 | 0.22156 | 0.009989 | 0.14231 |
| 64² | 0.004748 | 0.35441 | 0.004998 | 0.27179 |
| 128² | 0.001565 | 0.43534 | 0.001744 | 0.39129 |

The primary error orders are 1.34 and 1.60. The radius 0.15 case gives orders 1.00 and 1.52. The local 128² radius-0.15 result still has a lower peak than the published numerical lineout, which reaches about 0.45. The hosted FV grid, timestep and boundary driver are unspecified. The native and adapted component paths agree within `7.22e-16` across all 2D rotation snapshots.

## Y-only diffusion

The initial condition is a centered periodized Gaussian with unit image amplitude and standard deviation 0.06 in X and Y. The analytic Y width varies as `sqrt(sigma² + 2*Dyy*t)`. Each exact field integrates the periodized images using the error function. The published lineouts give times 0, 0.05, 0.2, 0.6 and 1.2. The initial width and subsequent peak decay are consistent with sigma 0.06 and `Dyy=0.01`, which are local inferred settings. The source gives a periodic boundary and zero advection. [Lanyon Gaussian lineouts](https://lanyon.ai/research/advection-diffusion/#2d-advection-diffusion)

| Grid | Final mean absolute error | Final maximum absolute error |
| ---: | ---: | ---: |
| 32² | 0.00008153 | 0.00134300 |
| 64² | 0.00002013 | 0.00034742 |
| 128² | 0.00000498 | 0.00008686 |

Refinement gives error orders 2.02 and 2.02. Snapshot checks found mass drift below `7e-18` and X-marginal drift below `1.7e-16`. Energy decreased at each checked time. Native and adapted outputs were numerically equal at all checked snapshots. The pinned full-tensor validator rejects `Dxx=0`. The adapted comparison checks the generated Y-flux arithmetic, for which the transverse diffusivity is zero and only the two normal cell values affect the flux. [Pinned full-tensor C file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_full_2d.c)

## Local timings

Each 32² case uses 20 paired blocks per allocation condition, with six solves alternating two inputs in each block. Reuse uses a separate warm-up field. The runner checks both output fields after each block and balances condition and method order. The same Apple M4 Max, Apple clang 21.0.0 and flags apply to both paths. [Raw samples and snapshot checks](m4-max.json)

| Case | CK fresh | Adapted fresh | CK reused | Adapted reused | Paired ratio fresh | Paired ratio reused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rotation | 1.443 ms | 3.640 ms | 1.483 ms | 3.770 ms | 2.57× | 2.56× |
| Y-only diffusion arithmetic | 48.83 µs | 122.50 µs | 48.50 µs | 122.17 µs | 2.51× | 2.52× |

Run from the repository root with NumPy installed. Add `--verify-only` to omit timing.

```sh
python3 benchmarks/lanyon/fv2/run.py --out /tmp/ck-fv2-results.json
```
