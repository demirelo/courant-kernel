# Public Burgers DG component scope

The public [Burgers note](https://lanyon.ai/research/burgers-equation/) describes
finite-volume simulation examples and links generated DG components. The two
pinned C files expose component functions and a driver stub. This test uses
the finite-volume report's inputs, times, and entropy references with a local
DG driver.

| Degree | Git blob at `dd9b081228ea598daa1a097726a84246f94c075d` | SHA-256 of C bytes |
| --- | --- | --- |
| [1](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_1d_dg_p1.c) | `279604850f6d7e444c7b10b743bce3b75002f4a7` | `ada159f761b6531957894e86e308a40b2fd1f71ea9b5560c3e57aec8f39a3804` |
| [2](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_1d_dg_p2.c) | `54e5c3d86c55a4b9cba68797a4b1e1d84ae3c09d` | `60be5f61dcf3556dd4d169220592e8cd19d6b4097e1d165c357cf35ca9614067` |

Both files use the unnormalized Legendre basis `1, ξ, (3ξ² − 1)/2` on
`[-1,1]`. Their volume outputs are the reference-cell integrals of
`(u²/2) P'_m(ξ)` before inverse mass scaling. Their two- and three-point
Gauss rules integrate the degree-1 and degree-2 cases exactly. The shared
driver multiplies the weak residual by `(2m+1)/h` after adding the two signed
surface flux terms. The endpoint reconstruction functions evaluate the
physical trace at `ξ = −1` or `+1`. Each probe checks raw physical flux,
reconstructed traces and both signed face fluctuations, and all volume modes
against independent arithmetic or quadrature.

The public speed pair is `−a,+a`, with `a = max(|uL|, |uR|)`. For
`a > 0`, the generated left fluctuation equals the difference between the
local Lax–Friedrichs flux and the left physical flux. The right fluctuation
equals the right physical flux minus that numerical flux. Both raw files
divide by `a` inside their wave functions, so the probe checks the raw
zero/zero face separately for nonfinite output. A shared-driver adapter uses
an explicit zero/zero face value of zero and uses the pinned left fluctuation
and physical flux on other interfaces. The adapter also uses the pinned
trace and volume functions.

The shared driver owns the boundary states, time integration and limiter.
Both component paths use the same scheme and independent reference. The
component experiment has no performance comparison.

The [volume-only timing study](../dg_synthesis/README.md) compares the generated expressions with the two Gauss implementations separately.
