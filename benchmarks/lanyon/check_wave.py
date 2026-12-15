"""Replay every complete scalar step with Lean Float and compare the bits."""
import argparse
from pathlib import Path
import struct
import subprocess
import tempfile

from fv import run
from wave1 import run as wave
import ctypes as ct


def bits(x):
    return str(struct.unpack("=Q", struct.pack("=d", x))[0])


def compare(lib, case, limited=False):
    initial = run.exact(case, 0.)
    if limited:
        plan = wave.plan_create(lib, 0, wave.config(case))
        info = lib.ck_wave1_plan_info(plan)
        step, solve, destroy = lib.ck_wave1_step, lib.ck_wave1_solve, lib.ck_wave1_plan_destroy
    else:
        plan, info = run.start(lib, 0, case.config())
        step, solve, destroy = lib.ck_fv1_step, lib.ck_fv1_solve, lib.ck_fv1_plan_destroy
    try:
        params = [case.velocity, case.diffusivity, info.dt, info.dx, *initial]
        replay = subprocess.check_output(
            ["lean", "--run", str(Path(__file__).with_name("WaveTrace.lean")),
             "wave" if limited else "ssp", str(info.steps), *map(bits, params)], text=True).splitlines()
        run.check(len(replay) == info.steps, "step count")
        state = run.buffer(initial)
        for i, line in enumerate(replay):
            run.check(step(plan, state, state) == 0, "step failed")
            run.check(line.split() == list(map(bits, state)), f"{case.name} step {i+1}")
        end = run.buffer(initial)
        run.check(solve(plan, end, end) == 0, "solve failed")
        run.check(bytes(end) == bytes(state), "full solve differs")
        print(case.name, info.steps, "steps,", info.steps*len(initial), "matching values")
    finally:
        destroy(plan)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        lib = run.build(Path(tmp), args.source_dir, ["cc"])
        for case in run.CASES + run.EXTRA:
            compare(lib, case)

    with tempfile.TemporaryDirectory() as tmp:
        src = [wave.ROOT / "solver/wave1.c", wave.HERE / "adapter.c", wave.HERE / "lanyon_wave.c"]
        lib = wave.compile_library(Path(tmp), args.source_dir, ["cc"], "wave1", src,
                                   {wave.SOURCE: wave.DIGESTS[wave.SOURCE]})
        wave.setup(lib, "ck_wave1", wave.Config)
        lib.ck_wave1_step.argtypes = [ct.c_void_p, wave.PDouble, wave.PDouble]
        lib.ck_wave1_step.restype = ct.c_int
        for case in wave.SYSTEMS:
            compare(lib, case, limited=True)
