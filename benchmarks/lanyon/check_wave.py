"""Replay every complete scalar step with Lean Float and compare the bits."""
import argparse
from pathlib import Path
import struct
import subprocess
import tempfile

from fv import run


def bits(x):
    return str(struct.unpack("=Q", struct.pack("=d", x))[0])


def compare(lib, case):
    initial = run.exact(case, 0.)
    plan, info = run.start(lib, 0, case.config())
    try:
        params = [case.velocity, case.diffusivity, info.dt, info.dx, *initial]
        replay = subprocess.check_output(
            ["lean", "--run", str(Path(__file__).with_name("WaveTrace.lean")),
             str(info.steps), *map(bits, params)], text=True).splitlines()
        run.check(len(replay) == info.steps, "step count")
        state = run.buffer(initial)
        for i, line in enumerate(replay):
            run.check(lib.ck_fv1_step(plan, state, state) == 0, "step failed")
            run.check(line.split() == list(map(bits, state)), f"{case.name} step {i+1}")
        end = run.buffer(initial)
        run.check(lib.ck_fv1_solve(plan, end, end) == 0, "solve failed")
        run.check(bytes(end) == bytes(state), "full solve differs")
        print(case.name, info.steps, "steps,", info.steps*len(initial), "matching values")
    finally:
        lib.ck_fv1_plan_destroy(plan)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        lib = run.build(Path(tmp), args.source_dir, ["cc"])
        for case in run.CASES + run.EXTRA:
            compare(lib, case)
