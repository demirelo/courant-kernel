# Real arithmetic, executable reproductions, and the floating-point boundary

## Evidence by layer

| Layer | Semantics | What is checked | What is not established |
|---|---|---|---|
| Lean certificates | exact `Real` arithmetic on finite periodic grids | theorem statements elaborate; proofs use the audited Lean/mathlib axioms; protected examples match the frozen definitions | executable code generation, roundoff, overflow, compiler behavior, or upstream driver equivalence |
| exact reproductions | Python `fractions.Fraction` | the independently transcribed rational recurrence preserves/checks stated invariants exactly on named finite scenarios | correspondence to Lean definitions by extraction or proof; performance; C behavior |
| smooth reproductions | Python binary64 plus `sin`/`exp` | finite deterministic smoke tests, analytic-reference errors, and tolerance-bounded mass/TV observations | IEEE-754 error bounds, bitwise portability across all platforms, or a refinement proof from Lean to Python/C |
| R8–R10 rounding model | Real arithmetic under an assumed relative rounding contract | Lean checks one step, accumulated rounding and total error against the sampled solution for positive velocity | hardware or generated code correspondence, negative velocity, exceptional values, fixed-precision convergence |

## R11 checks concrete floating-point traces

The [trace checker](../CourantKernel/Trace.lean) uses integer multiples of
2⁻¹⁰⁷⁴ for finite binary64 values and 2⁻²¹⁴⁸ for exact products. It checks
the two adjacent midpoints, the parity of ties, the sign of zero and the
finite range. At the largest finite magnitude the next power of two supplies
the upper midpoint. The nearest-value theorem covers every finite candidate.

Each generated binary64 certificate binds the taps and shifted input values
to the recorded operands. It checks separate multiplication and addition,
the handoff between layers and the exact maximum error against the final
rational output. A bound on a particular trace does not establish exact
mass conservation in floating point or a general hardware guarantee.
See the [replay instructions](FRAMEWORK.md).

## What Lean proves

The R1--R5 certificates quantify over real-valued grid states. Under their explicit hypotheses they
prove properties such as range preservation, positivity, mass conservation, sup-norm
nonexpansiveness, and total-variation nonincrease. R5 proves the sufficient minmod condition

\[
3 |a|\,dt/dx \le 2
\]

and an exact four-cell family showing equality at the uniform Courant boundary `2/3` and TV growth
above it for this particular reconstructed forward-Euler update.

Lean's kernel checks the proof terms relative to the declarations and reported axiom dependencies.
It does not check that those declarations capture an unstated physical intention, nor that an
external program implements them.

## What R8 adds: a conditional floating-point bound

R8 is the first machine-checked result that mentions floating-point execution, and its honesty
turns on one word: *conditional*. R8 does **not** reason about Lean's native `Float`, Mathlib's
`FP.Float`, or IEEE-754 bit patterns — none of which has a usable rounding-error theory in this
toolchain. Instead R8 assumes the standard Higham relative-error model as a hypothesis over `ℝ`:

> each elementary operation returns `fl(x ∘ y) = (x ∘ y)(1 + δ)` with `|δ| ≤ u`,

carried by a `RoundingModel` structure whose `round_spec` field is an **assumption, not a theorem**.
Under that assumption, R8 proves that one signed-upwind step (`a > 0`, `ν = courant a dt dx`)
evaluated as two rounded multiplications then one rounded addition differs from the certified
exact-real `SignedUpwind.update` by at most `γ₂(u)·‖v‖∞ = ‖v‖∞ / (2⁵² − 1)` for `u = 2⁻⁵³`; a `γ₃`
variant covers a runtime-rounded `1 − ν`.

What this does and does not establish:

- It **is** a genuine, axiom-clean Lean theorem (only `propext`, `Classical.choice`, `Quot.sound`).
  The identity oracle witnesses that the hypothesis set is inhabited, so it is not vacuous.
- It is **conditional** on the abstract model. It does not prove that any concrete float type —
  Lean `Float`, Mathlib `FP.Float`, generated C, or hardware — satisfies the `(1+δ)` contract.
  Bridging that would require a formal binary64 semantics this toolchain does not have.
- It covers **one step, one cell, `a > 0`**. R9 (below) removes the single-step restriction; the
  rest still stands — it says nothing about overflow, underflow, subnormals, NaN/Inf, how the
  coefficient `ν` is itself computed, or the algebraically equivalent flux-form evaluation.

So R8 moves the repository from "exact reals only" to "exact reals, plus a conditional one-step
roundoff bound under the standard rounding model" — a real but deliberately narrow first step
across the gap, not a verified solver.

## What R9 adds: multi-step accumulation under the same model

R9 (`CourantKernel/FloatBridgeMultiStep.lean`) iterates the R8 one-step bound to `n` steps by
composing it with the R2 stability results (sup-norm nonexpansiveness and range preservation). Under
the *same* assumed `(1+δ)` model, the fully-computed trajectory `(flUpdate R ν)^[n] v₀` differs from
the exact-real trajectory `(update a Δt Δx)^[n] v₀` by at most

`‖(flUpdate R ν)^[n] v₀ − (update a Δt Δx)^[n] v₀‖∞ ≤ ((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞ ≈ n·γ₂(u)·‖v₀‖∞`,

so accumulated roundoff grows linearly in `n` to first order (`(1+γ₂)ⁿ − 1 ≈ nγ₂` while `nγ₂ ≪ 1`;
the exact envelope is geometric, not linear, for unrestricted `n`). R9 compares the modeled run with the exact-real scheme for positive velocity.

## R10 compares the modeled run with the sampled solution

`FloatBridge.flUpdate_solution_error_le` adds the R9 term, the initial sup error
and the exact discretization error bound. It assumes positive velocity,
exact stencil weights and the same relative rounding model with `2u < 1`.
The R10 test uses an oracle that multiplies each input by `1 + 2⁻⁵³`.
This witnesses the hypotheses. It does not model a particular processor.

At fixed precision the R9 term can grow as the grid gets finer and the number
of steps increases. Only the [exact-real theorem](../specs/R10-refinement.md)
proves convergence.

## What the rational executor adds

The exact-rational cases independently transcribe the signed-upwind, centered-diffusion, combined,
and minmod recurrence formulas. `Fraction` eliminates rounding in those runs, so values such as
the minmod endpoint TV `4`, above-bound TV `9/2`, and exact zero mass error are executable arithmetic
facts about that transcription.

This is useful non-vacuity and regression evidence. It is not a formal refinement theorem between
the Python program and Lean. A transcription error could in principle be shared by tests or escape
the selected scenarios; the source map and adversarial review reduce that risk without proving it
away.

## Why the sine runs are different

Sampling a sine wave and evaluating analytic heat/advection--diffusion references require
transcendental functions. The runner therefore uses the host Python implementation of binary64
`sin` and `exp`. It rejects non-finite values, checks conservation drift against a fixed `2e-13`
tolerance, canonicalizes finite values within that tolerance to textual zero, serializes all other
values with 12 significant digits, and compares committed output byte for byte on the tested
environments. The zero canonicalization prevents platform `libm` differences far below the declared
tolerance from changing the evidence files.

Those controls make the runs reproducible enough for a repository case study. They do not provide
directed-rounding enclosures or certified error bounds. The binary64 mass residuals are reported as
tolerance-zero, not exact arithmetic facts and not failures of the exact Lean conservation theorems.

## Upstream C boundary

The frozen Lanyon repository publishes flux, wave, diffusive-flux, reconstruction, and generated-C
components. Its public C `main` functions retain placeholder simulation-driver locations. This
project therefore certifies a **mathematical scheme reconstructed from published components**. It
does not claim:

- that the upstream repository publishes the same complete fully discrete update;
- that the local recurrence is generated by, extracted from, or observationally equivalent to the
  upstream C components;
- that C evaluation respects the real-number hypotheses or conclusions;
- absence of overflow, underflow, cancellation, exceptional values, undefined behavior, or
  compiler-induced differences.

Closing that gap would require a separately scoped refinement chain: a fixed executable program,
formal floating-point semantics, input/range preconditions, local roundoff bounds, accumulated
error analysis, and a proof connecting executable states to the real-valued scheme. R8 supplies the
*local roundoff bound for a single step* and R9 the *accumulated error analysis over `n` steps* —
but both only under an **assumed** `(1+δ)` model rather than a formal binary64 semantics. The
remaining links (formal float semantics, a concrete program satisfying the model, and the
executable-state connection) are still out of scope, and numerical agreement on the committed
scenarios is not a substitute.

## Safe public wording

Use:

> Lean proves exact-real properties of a finite periodic mathematical update reconstructed from
> published components. For positive velocity, Lean also bounds the error
> against the sampled advection solution under an assumed relative rounding
> model. The model gives no guarantee for any particular hardware or compiler.

Do not shorten this to “the generated solver is verified,” “the C implementation is TVD,” or “the
floating-point simulation inherits the Lean proof.” For R8 specifically, do not drop the
qualifiers: it is “under an assumed model, for one step,” never “the floating-point step is
verified” or “IEEE-754 error is bounded.”
