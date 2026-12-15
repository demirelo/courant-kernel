# Public C flux audit

This audit checks the physical convective axis functions from 72 pinned C components. It covers every returned field and every spatial or phase-space axis in the manifest. The evidence applies to the functions and inputs listed in the ledger. Diffusion, wave speeds, limiters, DG volume terms, time integration, generation and hosted behavior are outside the audit. [Audit specification](../../../docs/FLUX-AUDIT-PRD.md)

## Results

| Family | C pins | Axis rows | Row result |
| --- | ---: | ---: | --- |
| Advection–diffusion | 21 | 36 | 36 pass |
| Burgers | 21 | 36 | 36 pass |
| Compressible Euler | 6 | 12 | 12 pass |
| Electrostatic Vlasov | 6 | 24 | 24 pass |
| General relativistic Maxwell | 6 | 12 | 12 convention matches |
| Ideal MHD | 6 | 12 | 12 pass |
| Maxwell | 6 | 12 | 12 pass |

Each axis row received 40 credited inputs. The ledger records the source digest, denominator obligations, exact coefficient differences, compiled errors, sign coverage and validator exclusions. GR rows match the recorded local arithmetic convention. The ledger binds the compiler and header record by SHA-256. [Axis ledger](results.json) · [Compiler record](compiler-provenance.json)

## Method

1. Verify each cached byte stream against the manifest Git blob SHA-1. Check each argument and type, local field load and output assignment. Accept only binary64 field loads, exactly representable double literals and the four arithmetic operators. Allow division by nonzero constants, positive density or mass, and products of these factors. Check each divisor before algebraic cancellation.
2. Compare exact sparse Laurent coefficients against independent indexed or vector formulas. Formula tests use hand-worked fluxes, including cyclic Maxwell signs and asymmetric Euler, MHD and Vlasov states.
3. Preprocess each pin in its own C translation unit with its adapter and the recorded compiler flags. Require the audited declarations and expressions to retain their tokens. Compile the checked translation unit. The adapter calls the pin’s validators and axis functions by name under binary64 round-to-nearest with contraction and fast math disabled.
4. Generate bounded exact dyadic inputs with a SHA-256-based sequence. Vary the magnitudes across every sample and exercise both signs on sign-indefinite outputs. Independent checks cover positive density, pressure and mass, positive diffusion parameters where present, and admissible lapse and shift. The upstream state and parameter validators must accept every credited sample.
5. Compare each binary64 result with the exact rational formula evaluated on the binary inputs. Require absolute error at most \(10^{-12}\sum_k |t_k|\), where \(t_k\) is an evaluated term in the collected Laurent polynomial. A structurally zero output must return exactly zero. Each ledger row records its worst absolute and term-scaled errors as fractions.

## Flux conventions

- Advection uses the axis velocity times the scalar. Burgers uses the square of the scalar divided by two along each active axis.
- Euler uses conservative mass and momentum fluxes, with ideal-gas energy flux or isothermal pressure \(\rho v_t^2\).
- Ideal MHD uses magnetic permeability one. GLM adds \(\psi\) to the normal magnetic flux and \(\chi^2 B_n\) to the scalar flux. Its energy contains gas, kinetic and magnetic terms.
- Maxwell uses \(-c^2 n\times B\) and \(n\times E\). Cleaning adds \(c^2\chi\phi\) and \(\gamma\psi\) to the respective normal fluxes and uses \(\chi E_n\) and \(c^2\gamma B_n\) for its scalar fluxes.
- GR Maxwell supplies lapse \(\alpha\) and shift \(\beta\) as data. It uses the Euclidean constitutive fields \(E=\alpha D+\beta\times B\) and \(H=\alpha B-\beta\times D\), with the pin’s \(c^2\) prefactor. The cleaned pins use effective \(E_n\) and \(H_n\) in the scalar fluxes. Separate symbolic differences compare those scalar fluxes with the same prefactors applied directly to \(D_n\) and \(B_n\).
- Vlasov uses velocity for spatial transport and \(qE/m\) for velocity-space transport. The prescribed electric field has zero returned flux.

## GR longitudinal check

The compiled 3D cleaned x function at \(\alpha=1/4\), zero shift and \(c=\chi=\gamma=1\) sends the input pair \((D_x,\phi)=(1,1/2)\) to the flux pair \((1/2,1/4)\) after subtraction of the stationary base. Every other component of the flux difference is zero. This pair has eigenvalue \(1/2\). It differs from the displayed auxiliary spectrum, which gives magnitude \(1/4\) at those data. The cause of the discrepancy is open. This check concerns the pinned C function and the published expression. [Displayed GR Maxwell spectrum](https://lanyon.ai/research/gr-maxwell/)

## Local replay

Use Python 3.10 or later and Clang. To populate the offline cache from the pinned public repositories, run the following command from the repository root.

```sh
python3 benchmarks/lanyon/inventory.py --cache /path/to/public-pde --out /tmp/ck-inventory.json
```

The next command replaces the two archived audit files. To preserve them, use the alternative below.

```sh
python3 -B benchmarks/lanyon/flux_audit/run.py --cache /path/to/public-pde
python3 -B -m unittest discover -s benchmarks/lanyon/flux_audit -v
```

Use the optional output paths to retain the archived files during a replay.

```sh
python3 -B benchmarks/lanyon/flux_audit/run.py --cache /path/to/public-pde \
  --results /tmp/ck-flux-results.json --provenance /tmp/ck-flux-compiler.json
```

The tests run without the corpus. The native negative control requires Clang. Other controls cover changed pin bytes, missing or repeated assignments, wrong bindings, coefficient and axis errors, illegal canceled divisors and preprocessor substitutions.
