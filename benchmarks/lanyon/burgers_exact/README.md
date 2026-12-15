# Exhaustive small-grid check for Burgers flow

Both implementations passed the same absolute error limit of 10⁻¹²
on 15,500 solves each. We compared every final output cell and the
cumulative boundary mass transfer against exact fractions. Two fresh
builds produced identical [reports](results-m4-max.json).

| Steps | Cell width | Step duration | Solves per method | CK maximum error | Public adapter maximum error |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | ¼ | 7,750 | 0 | 6.94 × 10⁻¹⁸ |
| 2 | 2 | ½ | 7,750 | 8.54 × 10⁻¹⁷ | 8.64 × 10⁻¹⁷ |

The test enumerates every vector with entries in {−1, −½, 0, ½, 1}
on grids of three, four and five cells with both periodic and copied
endpoints. The second sweep checks the factor of cell width in physical
mass, the accumulation of boundary transfer and the buffer swap.
The comparator rejected all 48 deliberate field and transfer changes.
These dyadic inputs favor exact binary arithmetic in the division-free
formula for one step. The small differences give no general accuracy
ranking.

The [reference program](run.py) checks two expressions for each
stage. One uses the incremental coefficients in the
[Lean proof](../../../CourantKernel/BurgersLine.lean). The other uses
shared conservative fluxes. It checks the range, total variation
and mass at each stage and after the blend. In 11,008 open-boundary steps the
two stage transfers differ. These cases can expose an incorrect
single-stage boundary formula.

Both implementations use the same compiled driver, plan reuse, flags,
initial states and in-place output. The [adapter](../burgers/adapter.c)
calls the [pinned public functions](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_1d.c)
for reconstruction, physical flux and fluctuations. When both traces
are zero it supplies zero fluctuations to avoid division by zero.
The sweep encounters 3,253 such faces. This local test has no timing
result. See the [original study](../burgers/README.md) for the separate
timing protocol and larger problems.

## Reproduce

Use Python 3.11 or later with NumPy and Clang. From the repository root run

```sh
mkdir -p .lake
out=$(mktemp -d .lake/burgers-exact.XXXXXXXX)
python3 benchmarks/lanyon/inventory.py --cache .lake/public-pde --out "$out/inventory.json"
python3 benchmarks/lanyon/burgers_exact/run.py --cache .lake/public-pde --out "$out/exact.json"
```

The inventory downloads the pinned sources on first use. The test checks
the public SHA-256 and Git blob identifier before compilation.
