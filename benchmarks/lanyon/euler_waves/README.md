# Check the separate 2D Euler wave interface

Both the public functions and CK passed 80 ordered pairs and two
eight-cell periodic steps. We tested each axis separately. The
[plan](../../../docs/EULER-WAVES-PRD.md) and [records](samples.json.gz)
keep these functions separate from the [70 standard directions](../vector_lf/README.md).

| Direction | Ordered pairs | Nonzero transverse flux jumps with both fluxes nonzero | Step and conservation | Gas positivity |
|---|---:|---:|---|---|
| x | 40 | 25 | Pass | Pass |
| y | 40 | 26 | Pass | Pass |

The [adapter](adapter.py) checks the original revision, source hashes,
predicates, function signatures and calls. A temporary copy changes
only the classification to enable code generation. All calls still
use the original wave propagation functions. Both fresh compilations
must give identical details. Offline replay uses the allowlisted
manifest entry, the source digest from the inventory, the expected
adapter digest and the recorded raw outputs.

Each raw speed agreed with the larger endpoint magnitude within the
specified band. The two signed fluctuations agreed with the local
Lax–Friedrichs split on these inputs. CK used the same public physical
fluxes and checked its selected speeds with exact fractions. The
[results](results.json) cover these fixtures. They establish neither
universal equivalence nor timing. See the [full Euler study](../euler/README.md)
for the separate time-dependent simulations.

Run from the project root with Python 3.11 or later. The first command
works offline. The remaining checks need Clang and the pinned C files.

```sh
set -e
folder=benchmarks/lanyon/euler_waves
python3 -B "$folder/euler_audit.py"
mkdir -p .lake
out=$(mktemp -d .lake/euler-wave.XXXXXXXX)
export CK_PDE_CACHE=.lake/public-pde
python3 benchmarks/lanyon/inventory.py --cache "$CK_PDE_CACHE" --out "$out/inventory.json"
python3 -B "$folder/euler_audit.py" --cache "$CK_PDE_CACHE" --out "$out/new"
python3 -B -m unittest discover -s "$folder" -v
```
