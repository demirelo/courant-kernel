# A longitudinal flux check

On 15 December 2026 we compared the public [3+1 Maxwell research note](https://lanyon.ai/research/gr-maxwell/) with the pinned [directional flux checks](../benchmarks/lanyon/flux_audit/README.md). The note lists x-direction eigenvalues for the perfectly hyperbolic extension immediately before its discussion of a future research note. In our notation the displayed speeds are ±α − βˣ and those speeds times either γ or χ. This comparison uses the Jacobian of the [pinned x flux](https://github.com/lanyonai/GeneralRelativisticMaxwell/blob/b13da44d9e93e9f3c8dbdab48590fc2e08a8bff3/implementations/gr_hyperbolic_maxwell_3d.c#L108), with a frozen spatial geometry and a unit light speed.

Set the lapse α to 1/4, the shift to zero, and c, γ and χ to one. The displayed speeds all have magnitude 1/4. On this slice of state space, take a perturbation with Dₓ = 1 and φ = 1/2. All other field perturbations vanish. Hold geometry fixed in both the base and perturbed states.

The public x flux on this two-component subspace has the form

```text
F(Dₓ, φ) = (φ, α Dₓ)
F(1, 1/2) = (1/2, 1/4) = (1/2) (1, 1/2)
```

The map is linear in the fields at fixed geometry. An eigenvalue of 1/2 for this raw flux disagrees with the displayed spectrum. The cause remains undetermined. The public example has no complete evolution driver, so we cannot infer the effective speeds of a hosted calculation with metric factors, source terms or additional transformations.

[Lean arithmetic checks](../Tests/GRBlock.lean) verify the rational vector equalities and inequalities. They assume the displayed local block. The separate compiled probe checks both perturbed outputs and all remaining components. A match to this implementation's formula does not validate a physical cleaning law.
