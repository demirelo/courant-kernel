# CN-07 release and reproduction scope v1

CN-07 packages the completed CN-00--CN-06 evidence. It does not change a Lean definition,
statement, proof, or protected acceptance oracle unless a release audit finds a concrete defect.

## Frozen outputs

1. `experiments/reproduce.py` executes the reconstructed periodic schemes independently of Lean.
   It emits deterministic CSV/JSON traces and small SVG figures using only the Python standard
   library.
2. `experiments/analyze_telemetry.py` validates the two frozen telemetry schemas, resolves
   supersession chains, and emits the descriptive denominators prescribed by
   `specs/PRODUCTION-PROTOCOL.md`.
3. `experiments/test_reproductions.py` checks numerical invariants and byte-for-byte agreement
   between fresh output and the committed evidence.
4. `docs/INSTRUMENTED-CASE-STUDY.md` reports the resulting single-project observations with all
   denominators and missing-data limitations.
5. `docs/REAL-VS-FLOAT.md` states exactly which claims are machine-checked over real arithmetic,
   which reproduction calculations are exact rationals, and which are illustrative binary64
   executions.
6. `audits/CN07-RELEASE.md` aggregates, but does not re-own, the theorem evidence from CN-01
   through CN-06 and records the final release checks.

## Scenario matrix

| Scenario family | Executor | Purpose | Exact reference |
|---|---|---|---|
| periodic sine, signed upwind | binary64 | smooth advection reproduction | analytic translated sine |
| periodic sine, minmod | binary64 | smooth R5 reproduction | analytic translated sine |
| flat top, minmod | exact rational | discontinuous-profile TV/extrema/mass check | exact integer-cell translation |
| nonnegative pulse, minmod | exact rational | positivity and conservation check | exact integer-cell translation |
| upwind CFL violation | exact rational | instability control outside the R2 sufficient bound | exact translated grid state when applicable |
| minmod CFL endpoint and violation | exact rational | reproduce the R5 four-cell boundary family | closed-form one-step values |
| diffusion-only flat top | exact rational | exact R3 conservation/TV/range reproduction | no continuous reference declared |
| combined flat top | exact rational | exact R3 combined conservation/TV/range reproduction | no continuous reference declared |
| diffusion-only sine | binary64 | R3 diffusion reproduction | analytic heat-equation sine mode |
| combined sine | binary64 | R3 advection--diffusion reproduction | analytic translated and decayed sine mode |

Every scenario reports initial/final periodic total variation, extrema, and mass error. A max-norm
error is reported exactly when the scenario declares a reference state. The exact-rational runner
serializes reduced fractions; the sine runner serializes finite binary64 values with 12 significant
digits. These executions are evidence about definitions and expected behavior, not Lean proofs and
not C/IEEE-754 correspondence certificates.

## Release gates

- The committed reproduction outputs match a fresh run byte for byte.
- Exact-rational certified-region cases preserve mass exactly and satisfy the theorem-predicted
  TV/extrema/positivity checks; the named controls display the documented boundary behavior.
- Telemetry chains and per-ID defect mappings validate before any denominator is reported.
- The case study uses the frozen formulas, keeps primary review and process observations separate,
  and withholds inferential ratios when their denominator is below five.
- Placeholder scans, public/protected axiom reports, theorem inventory, source map, all 30 Lean
  acceptance modules, and the warning-fatal build are complete.
- A fresh independent release reviewer approves the exact candidate snapshot before publication.

The public frame is: **an engineering artifact with an instrumented production protocol**. CN-07
makes no mathematical-novelty, broad LLM-reliability, generated-driver, C, or floating-point
equivalence claim.
