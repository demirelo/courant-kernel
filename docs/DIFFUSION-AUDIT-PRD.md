# Diffusive components in the scalar PDE families

## Purpose

Check the diffusion terms in the public AdvectionDiffusion and BurgersEquation pins. Cover all 28 variants with an interface gradient, including the DG variants, for a total of 48 directional checks per function family. This study checks local functions only. It does not measure solver speed, accuracy over time or hosted performance.

## Scope and sign

Count the files in the [pinned manifest](../benchmarks/lanyon/upstream.json). Each family has 1D and 2D base, p1 and p2 files, plus 3D base only.

| Pinned family | Files | Directions |
|---|---:|---:|
| advection_diffusion_iso | 7 | 3 + 6 + 3 |
| advection_diffusion_full | 7 | 3 + 6 + 3 |
| viscous_burgers_isotropic | 7 | 3 + 6 + 3 |
| viscous_burgers_full | 7 | 3 + 6 + 3 |
| Total | 28 | 48 |

Check only the scalar-state functions named centered_diffusion_*_interface_gradient and *_diffusive_flux. Even in files with DG routines the former takes scalar center values. The [advection p2 signature and formula](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_full_2d_dg_p2.c#L1162-L1194) and [Burgers p1 formula](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_full_2d_dg_p1.c#L988-L991) show that stencil. This does not test modal diffusion, jumps, penalties or a DG update. Both the [advection pin](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_full_2d_dg_p2.c#L188-L207) and [Burgers pin](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_full_2d_dg_p1.c#L174-L191) return the positive diffusive term in u_t + div F = div(D grad u). A total conservative flux would subtract it.

## Inputs and checks

- Verify each C Git blob against the manifest before compiling it. Use C11, Clang, double precision, no contraction and no fast math. Record provenance. Reject missing, repeated or unexpected variants and axes.
- Check each public diffusive flux for prescribed gradients and again for gradients from the public interface function. Compare each available interface gradient component independently. Use one normal difference between adjacent cell centers. For a transverse derivative use the average of the centered differences on the two sides. Compute exact expectations from the binary64 inputs with rational arithmetic. Use D times the gradient, with D scalar times identity or the supplied matrix. Test the row convention using nonsymmetric matrices with positive definite symmetric part as well as symmetric positive definite tensors. Use positive scalars. Check public parameter validation separately. Record rejected inputs.
- Use distinct spacing by axis, equal spacing as a control, and a nonzero origin. Test constants, signed affine fields, quadratic and mixed terms, single-site stencil impulses and at least 32 seeded random signed stencils per axis. Include basis-vector gradients and mixed signs. Keep coordinates and states dyadic. A full tensor must expose off-diagonal errors. For isotropic variants check only outputs that the API defines.
- Require finite output and absolute error at most 1e−12 times the sum of absolute reference contributions. For gradients use the absolute difference quotient or the mean of the two absolute quotients. For prescribed gradients use the sum of absolute row products with that gradient. For fluxes composed with the public gradient, multiply each absolute matrix entry by the corresponding gradient scale and sum over the row. This accounts for cancellation in the transverse derivative. Test that cancellation explicitly. A zero scale requires exact zero. Report failed samples and worst errors by component. Require the tests to detect wrong sign, row swap or transpose where distinguishable, missing input, wrong spacing and missing evidence. A mismatch stays visible and excludes that component from matched solves.

- The harness must reject nonfinite data, nonpositive spacings, scalar diffusion ≤0 or tensors without a positive definite symmetric part before numerical use. Accept a finite nonsymmetric tensor if its symmetric part passes this test. Check zero, negative, nonfinite and indefinite counterexamples separately. Record any difference from a public parameter validator without using a rejected input in a solve. Report count deficits. Require every valid sample to pass for component eligibility.
