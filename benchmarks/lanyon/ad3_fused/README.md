# AD3 fused build parity

The original and fused builds passed the untimed audit on 16 training and 12 held-out fixtures. Each case uses the same initial field and reference as the frozen AD3 verifier. Each provider uses its original-build output as the parity reference. The audit compares SHA-256 digests of the full output bytes for CK direct, CK Fourier and public-derived direct. It checks both builds in forward and reversed object link order. All 16 training cases also match the prior [v1 accuracy archive](../ad3/accuracy.json).

Across the 28 fixtures, the maximum final error against the analytic discrete reference was `3.45e-15` and the maximum absolute mean drift was `4.45e-16`, rounded up. The audit applied the original error, mean drift and workspace gates. The direct routes reported `3K` right-hand-side evaluations, the public-derived route reported 27 fresh setup probes, and the Fourier route reported one forward transform, one inverse transform and `n³` powered modes.

The native driver adds 154 comparisons per build and link order. It covers all eight mixed-term masks on widths 4, 5, 8 and 9, seeded signed data, periodic seam impulses, signed zeros, subnormals, exact and partial output aliases, FFT policy thresholds, injected allocation failures and rejected inputs. Rejected calls must leave the output untouched. The [archive](accuracy.json) records output and input digests, source and generator digests, the compiler flags, the actual object link order and work counters for each build.

## Replay

Run from the repository root on Apple M4 Max with Python 3.12.12, Apple Clang 21, and the local public pin cache. The Python version preserves the frozen fixture bytes. Set `--cache` if the cache is in a different location.

```sh
python3 -B benchmarks/lanyon/ad3_fused/run.py --cache .lake/public-pde --results .lake/ad3-fused-replay.json
```

The script stages four copies of the frozen verifier and the files it builds in temporary directories. Two copies use the original translation unit and two use the generated replacement. The compiler shim records object order and reverses it for the reverse-order builds. The replay writes `accuracy.json` only after all checks pass. Use `--results PATH` to write a separate replay archive.
