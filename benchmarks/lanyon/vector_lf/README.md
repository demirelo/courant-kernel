# Check vector waves and choose the smallest safe endpoint speed

CK found a finite binary64 speed that bounded both endpoint spectra on
all 4,080 tested faces. It checked that no smaller nonnegative binary64
value worked. The [Lean proof](../../../CourantKernel/FastWave.lean)
justifies the real inequalities used to test the supplied fast
magnetosonic formula. CK used the same public physical flux values as
the raw path. The experiment measured correctness only.

## What the comparison covers

We used the unmodified Lax–Friedrichs routines from 29 public C files
in the [pinned corpus](../COVERAGE.md). We ran 40 ordered pairs per
direction and one or more eight-cell periodic lines. The 2D compressible
Euler file uses a different interface. The [Euler supplement](../euler_waves/README.md)
checks both directions separately.
The [scalar audit](../lf_audit/README.md) covers another 72 directions.

| System | Directions | Pairs | Speed equal | Speed low | Speed high | Nonfinite splits | Raw steps passed | CK steps passed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Euler including isothermal | 10 | 400 | 400 | 0 | 0 | 0 | 10/10 | 10/10 |
| Vlasov with prescribed electric field | 24 | 960 | 960 | 0 | 0 | 72 | 48/72 | 72/72 |
| Maxwell | 12 | 480 | 456 | 24 | 0 | 0 | 24/24 | 24/24 |
| GR Maxwell, local convention | 12 | 480 | 456 | 24 | 0 | 0 | 24/24 | 24/24 |
| Ideal MHD | 12 | 480 | 48 | 237 | 195 | 0 | 30/30 | 30/30 |
| Total | 70 | 2,800 | 2,320 | 285 | 195 | 72 | 136/160 | 160/160 |

The speed columns compare the raw magnitude with the larger endpoint
radius. The equality band is 10⁻¹³ relative. A high speed still bounds
the two endpoints. All 2,800 raw physical flux pairs passed. All 2,728
finite raw splits agreed with the returned speeds and summed to the
physical flux jump. All 2,800 CK splits passed. The inputs deliberately
include edge cases. The counts do not estimate failure rates in use.

Each line test compares the computed update with an independent
conservative flux using **that path's speed**. Thus a step can pass
even when a wave travels faster than the selected speed. This happened
on 42 raw lines. Of the 40 gas lines, all retained positive density and
pressure. We withheld positivity credit from 18 raw MHD lines because
their speed fell below the independent bound on at least one face.
All 40 CK gas lines passed both checks. All 160 CK steps conserved
each field within the [predefined limits](../../../docs/VECTOR-LF-PRD.md).

## Three ways the checks differ

- **Vlasov** returned zero speed correctly. Division by zero in the
  wave calculation gave nonfinite fluctuations. A separate guard
  passed all 72 stationary pairs and 24 stationary lines. It requires
  vanishing speed and equal physical fluxes. The CK split handles
  this case directly.
- **Maxwell** with divergence cleaning admits a longitudinal mode of
  speed 3 when c = 2 and a cleaning coefficient is 3/2. The public
  routine returns 2. In GR the local matrix gives 1/2 for lapse 1/4,
  c = 1, zero shift and unit cleaning coefficient. The routine returns
  1/4. The [matrix checks](field.py) use exact characteristic
  polynomials and electric and magnetic eigenvectors. The GR tests use
  normal-aligned shift and fixed geometry. The [published convention](../../../docs/GR-FLUX-CHECK.md)
  remains unresolved.
- **MHD** gave both low and high speeds on every tested axis. CK
  includes the field orientation in the fast root. When cleaning
  applies, it also checks the cleaning speed. On 3,816 positive
  selections across all systems, the exact test rejected the next
  smaller binary64 value. The remaining 264 selections were zero.

## How to reproduce the checks

The [search](synthesis.py) uses exact fractions and binary search over
finite nonnegative binary64 values. It forms both fluctuations from
the shared physical flux jump and the signed speed times the state
jump. It never divides by the selected speed. This is a reference
implementation. We have no timing comparison for this search.

The [summary](results.json) and [records](samples.json.gz) keep the
raw, guarded and CK results separate. The records include every input,
speed certificate and step, including failures. Run from the repository
root with Python 3.11 or newer. The first two commands work offline.

```sh
set -e
folder=benchmarks/lanyon/vector_lf
python3 -B "$folder/replay.py"
python3 -B -m unittest discover -s "$folder" -v
lake build --wfail CourantKernel Tests
mkdir -p .lake
out=$(mktemp -d .lake/vector.XXXXXXXX)
python3 benchmarks/lanyon/inventory.py --cache .lake/public-pde --out "$out/inventory.json"
python3 -B "$folder/vector_run.py" --cache .lake/public-pde --out "$out/new"
python3 -B "$folder/replay.py" "$out/new"
```

Fresh execution requires Clang and the pinned sources. Replay checks
the calculations from saved raw outputs. A fresh build also checks the
public routines. The [synthesis plan](../../../docs/VECTOR-SYNTHESIS.md)
defines the exact tests. The Lean result concerns real arithmetic.
The experiment does not establish a bound inside an arbitrary Riemann
fan, stability over multiple steps, compiler correctness, or parity
with Lanyon's hosted workflow.
