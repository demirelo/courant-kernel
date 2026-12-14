# Certify a periodic numerical update

Courant Kernel checks explicit periodic update rules in one, two or three
dimensions. Use a Courant vector for unsplit 2D or 3D transport, a list of weights for
a custom stencil or a stack of layers for a learned model. Supply an input
field to check an execution. Omit the field to check properties for every
rational input on the specified grid.

## Run a first check

Use Lean 4.31.0, Python 3.10 or later and the pinned Lake manifest.
The binary64 option also needs a C11 compiler named `cc` with GCC or Clang
flags and the default round-to-nearest mode. Run from the repository root.

```sh
lake exe cache get
python3 tools/certify.py examples/transport.json --binary64 --out .lake/transport
python3 tools/certify.py --verify .lake/transport
```

Choose a new directory for each run. The command writes a certificate only
after Lean checks the generated proof with warnings treated as errors.
It returns a nonzero status if a check fails.

| File | How to use it |
|---|---|
| `input.json` | Inspect the original specification and optional data. |
| `Certificate.lean` | Inspect the concrete model, theorem statements, proofs and axiom checks. |
| `report.json` | Read the exact output, scope of the mass guarantee, optional binary64 results and SHA-256 digests. |
| `trace.txt` | Inspect the binary64 operands, rounded product and running total in hexadecimal. |
| `trace64.c` and `build.json` | Inspect the source, compiler, target, flags and executable digest recorded at run time. |

Only binary64 runs include the last three files. Replay regenerates proof
source from the input and trace. It compares the bytes of the certificate
and report before checking the regenerated proof. It does not execute any
archived code. Replay ignores unrelated files in the directory. The digests check consistency. They do not authenticate an
author or prove that a particular executable produced the trace. Use the
same framework revision and pinned dependencies to replay a certificate.

## Specify the grid

`shape` lists one to three positive cell counts. The last index varies fastest.
The optional `input` holds one value per cell in this order. All boundaries
are periodic. Offsets wrap modulo each axis. Repeated neighbors retain all
their weights, even on a one-cell axis.

Use JSON integers or strings such as `"-3/8"`. Decimal JSON numbers are
invalid. For binary64 runs, every starting value and weight must have an
exact finite binary64 representation. For example, use the rational mode
for a weight of `"1/3"`. The tool never rounds a submitted coefficient to
make the weight sum pass.

### Transport

```json
{"shape": [32, 48, 64], "courant": ["1/4", "-1/2", "1/8"]}
```

Each component is a signed Courant number, velocity times time step divided
by cell width on that axis. The center weight is one minus the sum of their
absolute values. Each other weight is the absolute component on that axis.
Positive flow samples the preceding cell. Negative flow samples the next
cell. All samples come from the same time level.

Lean checks that the generated taps equal the 2D or 3D upwind definition.
The transport theorems prove the flux formula and show that the weights
are convex exactly when the sum of absolute Courant numbers is at most one.
See [the 3D example](../examples/transport3d.json).

### Custom stencils

```json
{
  "shape": [4],
  "layers": [{
    "activation": "identity",
    "taps": [
      {"offset": [0], "weight": "1/2"},
      {"offset": [-1], "weight": "1/4"},
      {"offset": [1], "weight": "1/4"}
    ]
  }],
  "input": [4, 0, 0, 0]
}
```

The exact output is `[2, 1, 0, 1]`. For each tap the rule adds its offset
to the output cell, samples the field there and multiplies by the weight.
Each layer must have nonnegative weights with sum exactly one. List several
layers in execution order to specify multiple updates. The
[3D diffusion example](../examples/diffusion.json) uses seven taps.

### Learned models

```sh
python3 examples/fit.py > .lake/fitted.json
python3 tools/certify.py .lake/fitted.json --binary64 --out .lake/model
```

The training example searches 289 pairs of dyadic parameters against two
synthetic snapshots. It fits a two-layer circular convolution with ReLU
after the first layer. The [saved model](../examples/learned.json) includes
a separate test input. Replace its taps with your own frozen coefficients
to check another model of this form.

Each layer has one channel, no bias, shared weights and either `identity`
or `relu` activation. The exact model cannot increase the largest absolute
input difference. Linear stacks preserve mass and every input interval.
ReLU stacks preserve mass for nonnegative inputs and preserve intervals
with a nonnegative upper endpoint. They can change mass for signed inputs.
The rollout theorem needs a separate bound on the model's error per step.
The checks do not establish training quality or accuracy on unseen data.

## Read the numerical evidence

- **Exact execution** uses rational values. Lean checks the materialized
  output vector and proves its cellwise equality to the functional model.
  `Stencil.run` stores a complete state between steps.
- **Binary64 execution** uses the C loop for each layer. Each dot product
  starts at positive zero. The compiler must keep multiplication and addition
  separate. Python applies ReLU after each layer that requests it, including the last. Lean checks the
  operand sequence, each rounded operation, the stored bits, activation and
  maximum absolute difference from the final rational vector.
- **Rounding** uses the exact finite bit encoding. The checker handles signed
  zero, subnormals and halfway ties. It rejects nonfinite operands or outputs.
  Exceptional flags, fused operations, arbitrary C programs, compiler
  correctness and processor conformance lie outside this result.

Rational inputs identify positive and negative zero. The driver starts exact
zero inputs at positive zero. Binary64 operations distinguish the two signs.
The nearest-value theorem compares against every finite candidate. The trace
error theorem adds the actual local absolute defects. It also applies to
other rounding modes by the triangle inequality. A separate theorem checks
that each recorded operation actually rounded to nearest.

## Practical limits

Use small input fields for proof replay. The parser allows 32 layers, 256 taps
per layer, axis lengths up to 65,536 and at most 65,536 supplied values.
Binary64 traces have a limit of 1,024 products in total. Lean can reach
resource limits before these bounds. For large grids, omit the input and
check the universal properties. The certificate verifies the discrete
update. A new PDE, boundary condition, convergence rate or executable requires
its own argument.
