# Replay the scientific checks

Run the commands from the repository root in one Bash session. Install
[Lean via elan](https://lean-lang.org/install/), Clang, Python 3.11 or later
and NumPy. The first build needs the pinned Lean toolchain and Mathlib.
The source inventory needs network access on the first run. Use a new
output directory each time to keep earlier results.

## Replay the four archived wave studies

This check needs Python 3.12 and NumPy. It reads the local evidence
and recomputes timing decisions. It does not build Lean, compile C,
solve the equations or start a timing run.

```sh
python3 -B tools/check_wave_benchmarks.py --output wave-report
```

The [replay plan](WAVE-BENCHMARK-REPLAY.md) describes output files and
exit codes. Each study has separate instructions for live checks.

* [Periodic advection](../benchmarks/lanyon/pulse/README.md)
* [Maxwell waves](../benchmarks/lanyon/mx_generated/README.md)
* [Inviscid Burgers](../benchmarks/lanyon/bw_generated/README.md)
* [Two-dimensional Euler](../benchmarks/lanyon/ew_generated/README.md)

## Check the proofs and generated expressions

```sh
set -e
export CC=clang
lake exe cache get
lake build --wfail CourantKernel Tests
python3 -m venv .lake/replay-env
source .lake/replay-env/bin/activate
python3 -m pip install 'numpy>=1.26,<3'
out=$(mktemp -d .lake/replay.XXXXXXXX)
python3 tools/check_repo_contracts.py
python3 tools/check_axiom_manifest.py
python3 tools/check_methodology_events.py
python3 tools/test_burgers_records.py
python3 benchmarks/lanyon/burgers_trace/run.py --output "$out/burgers-trace.json"
python3 tools/test_maxwell_line.py
python3 tools/test_maxwell_records.py
python3 benchmarks/lanyon/maxwell_trace/run.py --output "$out/maxwell-trace.json"
python3 -m unittest -v tools/test_burgers_volume.py tools/test_tensor_flux.py
```

The [theorem inventory](THEOREM-INVENTORY.md) lists the guarantees.
The generated terms use exact integrals. The tests check source literals
and positions. They do not bound the rounding error of a complete solve.

## Compute a tracer field

```sh
python3 tools/chebyshev.py --demo --verify --out "$out/shear.npy"
python3 tools/ad3.py --demo 32 --steps 64 --verify --out "$out/tracer3.npy"
python3 -m unittest -v tools/test_ad3.py tools/test_ad3_impulse.py
```

The [variable-flow study](../benchmarks/chebyshev/README.md) explains the
residual bound and fallback. For a constant flow, try the
[Fourier solver](SYNTHESIS.md).

## Check the public sources and fluxes

```sh
cache=.lake/public-pde
suite=benchmarks/lanyon
python3 "$suite/inventory.py" --cache "$cache" --check-c --out "$out/inventory.json"
python3 "$suite/flux_audit/run.py" --cache "$cache" --results "$out/flux.json" --provenance "$out/compiler.json"
python3 "$suite/diffusion_audit/run.py" --cache "$cache" --results "$out/diffusion.json"
python3 -B "$suite/lf_audit/run.py" --cache "$cache" --out "$out/scalar-waves"
CK_PDE_CACHE="$cache" python3 -B -m unittest discover -s "$suite/lf_audit" -v
python3 "$suite/test_coverage.py"
python3 -m unittest discover -s "$suite/flux_audit" -v
```

Add `--offline` to the inventory command when the cache holds all 144 files.
Check the [component table](../benchmarks/lanyon/COVERAGE.md) for the
scope of each result. An accepted C file can still fail a numerical test.

## Recompute the numerical checks

```sh
burgers="$cache/BurgersEquation/dd9b081228ea598daa1a097726a84246f94c075d/implementations"
vlasov="$cache/ElectrostaticVlasov/f43676e2eb1c39917747ef373b8402aa60867016/implementations"
mhd="$cache/IdealMHD/beeff1a31d5b738edb877b08d8a32ce390509cb2/implementations"
python3 "$suite/ad3/verify.py" --cache "$cache" --timing-fixtures --results "$out/ad3.json"
advection="$cache/AdvectionDiffusion/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_3d.c"
python3 tools/generate_transport_cube.py --flux burgers --check
python3 tools/generate_transport_cube.py --flux advection --check
python3 tools/synthesize_advection_cube.py --pin "$advection" --output "$out/transport-symbolic.json"
cmp "$out/transport-symbolic.json" "$suite/advection_cube/synthesis.json"
python3 "$suite/advection_cube/verify.py" --source "$advection" --output "$out/advection-cube.json"
python3 -B -m unittest discover -s "$suite/advection_cube"
python3 tools/test_advection_cube_records.py
python3 -m pip install 'python-flint==0.9.0'
python3 tools/generate_viscous_line.py --check
python3 tools/synthesize_viscous_line.py --source-dir "$burgers" --output "$out/viscous-symbolic.json"
cmp "$out/viscous-symbolic.json" "$suite/viscous_line/synthesis.json"
python3 "$suite/viscous_line/verify.py" --source "$burgers" --output "$out/viscous-line.json" --preflight "$out/viscous-shifts.json"
python3 -B -m unittest discover -s "$suite/viscous_line"
python3 tools/test_viscous_line_records.py
python3 tools/generate_burgers_plane.py --check
python3 tools/synthesize_burgers_plane.py --pin "$burgers/inviscid_burgers_2d.c" --output "$out/plane-symbolic.json"
cmp "$out/plane-symbolic.json" "$suite/burgers_plane/synthesis.json"
python3 "$suite/burgers_plane/verify.py" --source "$burgers/inviscid_burgers_2d.c" --output "$out/plane.json"
python3 tools/test_burgers_plane_records.py
python3 "$suite/burgers_exact/run.py" --cache "$cache" --out "$out/burgers-exact.json"
python3 "$suite/burgers_dg/verify.py" --source-dir "$burgers" --output "$out/dg.json"
python3 "$suite/dg_synthesis/verify.py" --source-dir "$burgers" --output "$out/generated.json"
python3 "$suite/burgers2/verify.py" --output "$out/burgers2.json"
python3 "$suite/burgers2_probe/run.py" --cache "$cache" --results "$out/face-probes.json"
python3 "$suite/vlasov/run.py" --source-dir "$vlasov" --output "$out/vlasov.json"
python3 "$suite/vlasov/failure_test.py" --source-dir "$vlasov" --output "$out/failures.json"
python3 "$suite/cavity3/verify.py" --output "$out/cavity.json"
python3 "$suite/mhd1/run.py" --quick --source "$mhd/ideal_mhd_1d.c" --output "$out/brio.json"
python3 "$suite/mhd2/audit.py" --output "$out/vortex.json"
```

Some programs record disagreements as data. Read each report before
interpreting a successful exit. The [comparison index](../benchmarks/lanyon/README.md)
lists failed controls and the differences from the public examples.

## Check viscous Burgers flow on periodic squares and cubes

Use the same pinned Burgers directory and Python environment as the
line study. The [grid study](../benchmarks/lanyon/viscous_grids/README.md)
describes the clock and the machine code checks.

```sh
grid="$suite/viscous_grids"
python3 -B tools/generate_viscous_grids.py --check
CK_VISCOUS_GRIDS_SOURCE_DIR="$burgers" python3 -B tools/test_synthesize_viscous_grids.py
python3 -B tools/synthesize_viscous_grids.py --source-dir "$burgers" --output "$out/grid-proof.json"
cmp "$out/grid-proof.json" "$grid/synthesis.json"
python3 -B -m unittest discover -s "$grid" -v
python3 -B "$grid/verify.py" --source "$burgers" --output "$out/grid-checks.json" --preflight "$out/grid-shifts.json"
python3 -B tools/test_viscous_grids_records.py
```

## Recalculate the timing decisions

These commands check archived observations. They do not repeat the timings.

```sh
dg="$suite/dg_synthesis"
python3 "$dg/highres/compare.py" "$dg"/timing-m4-max-{1,2}.json \
  "$dg"/highres/timing-m4-max-{1,2}.json --output "$out/volume-comparison.json"
cmp "$dg/highres/four-run-m4-max.json" "$out/volume-comparison.json"
python3 tools/test_dg_step_records.py
python3 tools/test_tensor_records.py
python3 -m unittest -v tools/test_select_ad3.py tools/test_fuse_ad3.py tools/test_ad3_records.py
steps="$suite/dg_steps"
python3 "$steps/review.py" "$steps"/timing-m4-max-{1,2}.json --output "$out/step-comparison.json"
cmp "$steps/paired-m4-max.json" "$out/step-comparison.json"
```

The [one-dimensional study](../benchmarks/lanyon/dg_steps/README.md)
keeps the original step rule. A smaller target missed nine accuracy checks.

## Check the vortex initial conditions and acceptance rules

Use Python 3.12 for this study. The fast tests include a small native
calculation, changes of one representable value, damaged records,
and incomplete time histories.

```sh
python3 -m pip install 'python-flint==0.9.0'
python3 -B -m unittest discover -s benchmarks/lanyon/mhd_rounding -v
```

The [rounding study](../benchmarks/lanyon/mhd_rounding/README.md)
explains how to replay the saved output or repeat all six calculations.
The full calculation uses eight work partitions on macOS.

## Build and verify a periodic pulse

Use the Python environment and fresh `out` directory from the first
section. The [pulse guide](../benchmarks/lanyon/pulse/README.md)
explains the two input forms, compiler output and timing protocol.

```sh
python3 tools/compile_pulse.py build examples/pulse-explicit.json --output "$out/pulse"
"$out/pulse/demo.sh" "$out/trace.f64le"
cmp "$out/trace.f64le" "$out/pulse/trace-generated.f64le"
python3 tools/compile_pulse.py verify "$out/pulse"
python3 tools/compile_pulse.py suite --output "$out/pulse-suite"
python3 -B -m unittest discover -s benchmarks/lanyon/pulse -v
```

## Generate the Maxwell operators

After building the Lean modules, run these checks from the repository
root. The [operator guide](../benchmarks/lanyon/mx_generated/README.md)
explains how the graph determines the generated programs.

```sh
line=benchmarks/lanyon/mx_generated
python3 -B tools/mx_synthesis.py --check
python3 -B tools/mx_emit_c.py --check
python3 -B tools/mx_emit_lean.py --check
python3 -B tools/test_mx_synthesis.py
python3 -B tools/test_mx_emit_lean.py
python3 -B -m unittest discover -s "$line" -v
python3 -B "$line/verify.py" --output "$out/maxwell-operators.json"
```
