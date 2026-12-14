# Pinned Lanyon source corpus

The inventory verified 144 public Git blobs across seven repositories. Each pair contains a C implementation and a Lean source file. The verifier hashes the original bytes with the Git blob header and records SHA-256 for each file. The report includes the source URLs, expected and observed Git hashes, and per-file results. [Pinned manifest](upstream.json) · [Verification report](inventory-check.json)

| Repository | C files | Lean files | C syntax accepted |
| --- | ---: | ---: | ---: |
| [AdvectionDiffusion](https://github.com/lanyonai/AdvectionDiffusion/tree/71d2724e9d5bee03913a5a0fd151255f0478feed) | 21 | 21 | 21 |
| [BurgersEquation](https://github.com/lanyonai/BurgersEquation/tree/dd9b081228ea598daa1a097726a84246f94c075d) | 21 | 21 | 21 |
| [CompressibleEuler](https://github.com/lanyonai/CompressibleEuler/tree/a736aa5f8b17efd225c4692404e2442361d06729) | 6 | 6 | 6 |
| [ElectrostaticVlasov](https://github.com/lanyonai/ElectrostaticVlasov/tree/f43676e2eb1c39917747ef373b8402aa60867016) | 6 | 6 | 6 |
| [GeneralRelativisticMaxwell](https://github.com/lanyonai/GeneralRelativisticMaxwell/tree/b13da44d9e93e9f3c8dbdab48590fc2e08a8bff3) | 6 | 6 | 6 |
| [IdealMHD](https://github.com/lanyonai/IdealMHD/tree/beeff1a31d5b738edb877b08d8a32ce390509cb2) | 6 | 6 | 6 |
| [MaxwellEquations](https://github.com/lanyonai/MaxwellEquations/tree/801558f7f5e5f47398f9be0b6365c0193dcb2691) | 6 | 6 | 6 |
| **Total** | **72** | **72** | **72** |

Apple clang 21.0.0 accepted all 72 C files in C11 syntax-only mode with pedantic diagnostics enabled. Every file warned about a declaration without a prototype. Seven files also warned about GNU empty structures. All 72 use the standard headers `math.h`, `stdbool.h` and `stdlib.h`, and all contain a simulation-driver placeholder. The check stops at parsing and semantic diagnostics, before linking or execution.

All 72 Lean source files declare `import Mathlib`. The Lean checks cover source identity and declared imports. Numerical evidence appears in the individual benchmark reports.

From the repository root, run the command below. Pass `--offline` to recheck an existing cache. The cache holds downloaded files outside the repository.

```sh
python3 benchmarks/lanyon/inventory.py --check-c --out /tmp/lanyon-corpus-check.json
```
