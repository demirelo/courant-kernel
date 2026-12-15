# Methodology and evidence controls

Courant Kernel is an engineering artifact with an instrumented production protocol. It
formalizes known exact-real numerical-analysis arguments and records enough public evidence for a
reader to check what was intended, what was sourced, and what was actually verified. The protocol
does not turn a successful proof search into a claim about an upstream solver or about floating
point execution.

## Claim boundary

The frozen upstream repository supplies mathematical components: flux expressions, wave and
fluctuation definitions, reconstructions, and generated C kernels. It does not supply the complete
periodic-grid, interface-flux, time-integrator, and driver combination certified here. A local
scheme is therefore described as **reconstructed from published components** whenever those
project choices are assembled explicitly. The source map is the authoritative conformance matrix:
[`specs/SOURCE-MAP.md`](../specs/SOURCE-MAP.md).

R6 and R7 give per-grid estimates for signed upwind. R10 proves convergence
of the exact-real sup error along admissible grid sequences. R8 through R10
assume a relative rounding model for their arithmetic results. The proofs do
not establish generated-solver equivalence, C or IEEE-754 correspondence,
higher-order accuracy, a sharp global constant or new numerical-analysis results.

R11 adds executable rational kernels and a separate finite binary64 trace
checker. See the [framework guide](FRAMEWORK.md) for its evidence boundary.

R12 adds an [exact rational centered update](AD2.md). The native solver
has separate tests and [timing measurements](../benchmarks/ad2/README.md).
The measurements compare implementations of a specific periodic scheme.

R13 proves an exact change of algorithm. The [native implementation](SYNTHESIS.md)
has separate numerical checks. The [matched trial](../benchmarks/synthesis/README.md)
uses the same two algorithms with each source of coefficients.

## Six controlled gate categories

Every release claim records the following six gates. A gate is complete only when its evidence is
present and its relevant command has passed on the frozen tree.

1. **Statement sign-off** — the declaration, quantifiers, hypotheses, and conclusion match the
   signed statement bundle. The bundle is immutable by its SHA-256 digest; an amendment creates a
   new version and digest.
2. **Source conformance** — each reused component points to a commit-pinned upstream path or is
   marked as a project reconstruction/extension in the source map. Empty upstream drivers are
   recorded as unavailable rather than silently inferred.
3. **Lean elaboration** — `lake build --wfail CourantKernel Tests` checks all library and
   acceptance modules with the pinned toolchain and manifest.
4. **Axiom and placeholder audit** — the public declarations are checked against the allowed axiom
   set; `sorryAx` and unexpected axioms fail the audit. The audit manifest has an explicit count
   guard, and `tools/check_axiom_manifest.py` compares it with anchored source-level theorem
   declarations so a newly added public theorem cannot silently escape the manifest.
5. **Numerical reproduction** — independent rational/binary64 experiments reproduce the mapped
   definitions and check the stated invariants. These experiments are evidence for the numerical
   examples only, not for Lean theorem soundness or source conformance.
6. **Release hygiene** — frozen digests, public paths, documentation links, and repository checks
   pass; the release tree contains no credentials, private paths, provider transcripts, or internal
   planning logs.

CI checks the digests of all 22 bundles from R0 through R21. Lean checks
the public signatures. The manifest checker compares the theorem names in
the source with the names in the axiom audit.

## Evidence and status vocabulary

The source map uses a small vocabulary so that status prose is not mistaken for a stronger claim:

- **Reused/transcribed** means a named published component is followed locally.
- **Reconstructed** means published components are combined with an explicit project choice that
  the upstream repository does not provide as a complete driver.
- **Project extension** means an intentional local addition beyond the frozen component set.
- **Unavailable** means the public source does not supply the requested artifact; no equivalence
  claim is made.

The machine-readable audit record in [`methodology-events.jsonl`](methodology-events.jsonl) is
de-identified. It records gate category, result, evidence class, and a public artifact reference;
it never records model/provider names, credentials, local paths, correspondence, or private run
identifiers.

## Frozen-bundle procedure

At statement freeze, compute SHA-256 over each UTF-8 statement bundle and record the digest in the
contract checker and source map. CI recomputes every digest on a clean checkout. A changed bundle,
missing bundle, or changed source-map boundary is a release failure until a new version is signed
and the affected theorem inventory is updated.

## Audit-event schema

Each JSONL event has the following fields:

| Field | Type | Meaning |
|---|---|---|
| `schema` | string | Schema identifier, currently `courant-kernel.audit.v1` |
| `event` | string | Stable event kind such as `gate` or `release` |
| `gate` | enum | One of the six gate-category names above |
| `result` | enum | `pass`, `fail`, or `not_applicable` |
| `artifact` | string | Repository-relative public path or declaration group |
| `evidence` | array[string] | Public commands, tests, or documents supporting the result |
| `claim_boundary` | string | Short statement of what the evidence does not establish |
| `recorded_at` | string | Date-only UTC value; no machine identity or private timestamp |

The schema is intentionally append-only and de-identified. `tools/check_methodology_events.py`
validates the JSONL shape, date format, allowed vocabulary, and one-event-per-gate coverage in CI.
This checker validates the process record; it is not an independent oracle for the Lean proofs or
the numerical experiments. A failing event is retained as process evidence and is followed by a
new event after repair; it is never rewritten into a false pass.

## Hypothesis policy across rungs

The frozen statement bundles preserve the domain chosen at each rung. R2 and R5 keep their
physical-step hypotheses around the reconstructed numerical scheme, while the R3 zero-parameter
identities are totalized algebraic reductions that explicitly cover zero velocity, zero time, and
zero diffusivity. The independent reproduction matrix mirrors this policy with zero-Courant
identity cases (`a = 0` and `dt = 0`) rather than silently changing an already signed theorem.
