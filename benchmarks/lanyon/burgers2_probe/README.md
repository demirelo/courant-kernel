# Pinned Burgers DG component checks

The checks compile the two C pins for 2D inviscid Burgers and compare individual outputs with the tensor Legendre weak form. The guarded public face adapter passes for both degrees. One of eight p1 volume rows and ten of eighteen p2 volume rows fail the weak form. Full-solve comparisons can use the guarded public faces with the same Courant Kernel volume. [Protocol](../../../docs/BURGERS2-PRD.md) · [Probe ledger](results.json)

## Basis and scale

Each cell stores coefficients for \(P_i(\xi)P_j(\eta)\) at index \(i+(p+1)j\). The reference interval is \([-1,1]\), with \(P_0=1\), \(P_1(t)=t\) and \(P_2(t)=(3t^2-1)/2\). The x and y face functions in both pins use this ordering. The pin volume outputs are raw reference integrals of the flux against a differentiated basis function. The solver applies the inverse reference mass \((2i+1)(2j+1)/4\) and the axis factor \(2/\Delta x\) or \(2/\Delta y\) after subtracting the face term.

GL8 in each direction supplies the independent weak integral. Exact rational polynomial moments verify the GL8 values on every input. GL2 is exact for p1. At p2 the highest integrand degree is five along the derivative and six across it. Nominal GL3 integrates through degree five. Three points along the derivative and four across integrate the p2 weak form.

| Check | p1 | p2 |
| --- | ---: | ---: |
| Modal inputs | 268 | 303 |
| Random signed modal inputs | 256 | 256 |
| Trace checks per face | 1,876 | 2,121 |
| Guarded scalar flux checks | 534 | 534 |
| Composed trace and flux checks | 2,144 | 2,424 |
| Volume rows that differ from the weak form | 1 of 8 | 10 of 18 |

Each input set includes every basis mode, every distinct pair sum, zero and a negative constant. The ledger reports the error for each output row. The threshold is \(10^{-12}\max(1,\sum |t_k|)\) for the independent quadrature terms \(t_k\). The largest scaled trace-and-flux differences were \(4.66\times10^{-16}\) for p1 and \(1.56\times10^{-16}\) for p2.

## Pinned volume and point results

- Both point evaluators interpret the array as \(j+(p+1)i\). With unit mode 1 at \((\xi,\eta)=(1/4,-1/2)\), both return \(-1/2\). The face and volume convention gives \(1/4\). Exchanging the point evaluator arguments reproduces x-fast point values on all checked samples.
- The p1 y volume for mode \((1,1)\) equals the pin’s x row over the probe set. With \(u=1+\xi\), the y result is zero and the weak integral is \(4/3\).
- The p2 x mode \((2,0)\) gives \(20/3\) for \(u=1+\xi\), and both exact and nominal Gauss give 4. Several p2 rows scale the nominal GL3 result by \(5/3\) or \(25/9\). The raw volume weights contain reciprocal node factors in the normal quadratic derivative and tangential linear tests. The ledger records factors by row.
- The p2 x mode \((1,2)\) gives \(-1/25\) for \(u=P_2(\eta)\), in agreement with nominal GL3. The exact integral is \(4/35\). The y mode \((2,1)\) has the same alias after exchanging axes.
- The p2 y mode \((2,2)\) evaluates one term at \((-\sqrt{3/5},0)\) in place of \((0,-\sqrt{3/5})\). With \(u=\xi\), the pin gives \((2/9)\sqrt{5/3}\), about 0.286888, and both weak references give zero. A reference that adds the single-node difference to the scaled GL3 row agrees with all 303 raw outputs.
- Every row with zero derivative degree gives zero. All tested constants preserve their weak residual to \(5.56\times10^{-17}\).

For a future p1 volume adapter, axis exchange through the x routine would repair the y-row error. A p2 adapter would also need new tangential integration and corrections for the scaling and wrong node. The current face adapter leaves both pinned volume APIs outside matched work.

## Guarded face adapter

The pin returns signed fluctuations \(D^-\) and \(D^+\) with speed \(\max(|u_L|,|u_R|)\). The adapter uses \(F(u_L)+D^-\) for the common numerical flux. The probes check both fluctuations, both signed speeds, both waves and both physical fluxes. They also compose the public lower and upper traces with the guarded adapter at all four GL4 nodes. When both traces are zero, the raw C waves and fluctuations return NaN on both axes. The adapter returns the continuous LLF value zero at this input.

`public_adapter.c` compiles once for each degree with `CK_BURGERS2_PUBLIC_ORDER` and the verified source path in `CK_BURGERS2_PIN`. Its `trace` callback takes axis 0 for x or 1 for y and side \(-1\) or \(+1\) on the cell. Its `face_flux` callback uses the same axis and left-to-right state order. [Adapter header](public_adapter.h)

## Replay

From the repository root, run the probes with Python 3.10 or later and Clang. The workspace cache is the default. Use `--cache` to specify another offline cache with the manifest layout.

```sh
python3 -B benchmarks/lanyon/burgers2_probe/run.py
python3 -B -m unittest discover -s benchmarks/lanyon/burgers2_probe -v
```
