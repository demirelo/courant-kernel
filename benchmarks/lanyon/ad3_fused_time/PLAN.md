# Fused 3D timing and held-out step counts

Use the reviewed 3D timing and replay programs through a separate entry
point. Replace the direct solver translation unit with generated C in the
temporary build directory. Both CK and public-derived direct use the
generated stage loops. The FFT code, public adapter, driver, clock and
order code keep their existing source bytes and build flags.

Check both source freezes. Bind the two specifications, both pinned C
files, the generator, its input, the generated C digest, the parity ledger,
the fused entry point and the selection script. Recompute the generated C
digest before use. Require the original and generated builds to agree on
input and reference digests, complete work counts and all final field
digests in both schedules. The original accuracy archive provides the
previously frozen digests for the training solves.

Training uses 1, 4, 16 and 64 steps with seeds 42131 and 85703. Holdout uses
2, 8 and 32 steps with seeds 51787 and 93427. Keep distinct preflight and
timing archives. Each complete timing pair has 24 comparisons, balanced
provider orders and reversed problem and link orders.

Before holdout timing or replay, require the selection file to equal the
frozen selector output for the training archive on the same fused freeze.
Check-only holdout runs validate fields and work without using a selection.
Publish all comparison outcomes and retain each attempt.
