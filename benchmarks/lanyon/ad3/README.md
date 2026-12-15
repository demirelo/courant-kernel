# 3D advection–diffusion verification

The 14 pinned AdvectionDiffusion files passed the scalar face checks, including the 12 lower-dimensional variants. The native direct stencil, FFT, raw public-face assembly and public-derived CK stencil passed the numerical checks. The archive checks all three timing providers on the 16 frozen inputs and records their output digests. [Protocol](../../../docs/AD3-PRD.md) · [Accuracy archive](accuracy.json)

## Face and row checks

The audit made 11,808 face calls, including 1,458 periodic seam calls. Each face input supplies two normal cell-center states and four states per transverse axis, in the public function’s declared order. Relative coordinates keep the center distance equal to one cell width across the seam. The audit checks each returned gradient component, both physical advective fluxes and the diffusive flux. The worst absolute face-component error was \(2.23\times10^{-16}\).

The raw 3D callback evaluates one shared public face flux per cell and axis. It adds the diffusive flux minus the centered advective flux to the left residual and subtracts it from the right residual. An independent centered-difference row checks the assembled result for a seam impulse, signed dense data and a mixed mode. The largest error in the step-scaled row output was \(5.56\times10^{-17}\).

The public-derived path repeats setup on every solve. It probes all 27 offsets with six public face calls per response. It checks that corner responses vanish, constants have zero residual within roundoff, and cross terms have the required signs and symmetry. It passes the recovered row to the same optimized loop and SSPRK3 stepper as the CK direct path. Untimed counted solves confirmed 27 setup impulses each. The largest discrepancy between the recovered step-scaled coefficients and the independent formula was \(5.56\times10^{-17}\).

## Numerical results

The fixed-time convergence case uses exact cell averages for a unit sine with mode \((1,-1,1)\) at \(T=1/8\). The second case sets velocity to zero and uses mode \((1,1,1)\). Both use grids of \(8^3\), \(16^3\) and \(32^3\) cells. The independent continuous mode sets the L2 error. A separate discrete mode checks the prescribed SSPRK3 update.

| Tensor and case | L2, \(8^3\) | L2, \(16^3\) | L2, \(32^3\) | Refinement orders |
| --- | ---: | ---: | ---: | --- |
| Isotropic, advection–diffusion | 0.032125 | 0.008625 | 0.002195 | 1.897, 1.974 |
| Full, advection–diffusion | 0.033999 | 0.009208 | 0.002349 | 1.885, 1.971 |
| Isotropic, diffusion only | 0.009700 | 0.002590 | 0.000658 | 1.905, 1.977 |
| Full, diffusion only | 0.013542 | 0.003654 | 0.000931 | 1.890, 1.973 |

The largest final discrepancy from the matching discrete reference was \(5.56\times10^{-15}\). The largest mean drift was \(4.45\times10^{-16}\). Tests also cover constants, dense and high-frequency inputs, tensor transpose and skew invariance, partially overlapping buffers, invalid tensors and time steps, size and work caps, and `DBL_MAX`. An injected allocation failure exercised the automatic fallback and the forced FFT failure. In the instrumented build, the repeated paths requested 24 bytes per cell on the heap and FFT requested 16. The fixed FFT tables and scratch columns use 24 KiB of stack data at the compiled maximum dimension.

The timing-input section binds the solver, fixture, adapter and pin bytes to the input and output digests. It records the expected modal field and the executed path counts for every frozen case. The proof inputs and numerical fixtures use one supplied grid, step size and step count.

## Replay

From the repository root, use Clang and the offline pin cache. Use Python 3.12.12 to reproduce the archived input and reference digests. Other supported Python versions can change low bits in the harmonic sums. The workspace cache is the default. Pass `--cache` for another cache with the manifest layout and `--results` for a different archive path.

```sh
python3 -B benchmarks/lanyon/ad3/verify.py --timing-fixtures
```
