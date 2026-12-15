"""Reuse the R38 clock, dispatch and complete-call checks on the reviewed R39 image."""

import argparse
import gc
import json
import os
from pathlib import Path

import ew_audit as audit
import eu_timing as timing
from ew_audit import HERE, require, sha, read
from eu_audit import dump


def image(folder, build):
    require(sha(folder / "quadrant.dylib") == build["library_sha256"], "library changed")
    return timing.load(folder)


def prepare(folder):
    data = read(folder / "checks.json")
    require(data == read(HERE / "checks.json"), "untimed evidence differs")
    import ew_verify

    ew_verify.check_archive(read(HERE / "verification.json"), folder / "upstream.c")
    audit.verify_replay(data)
    results = audit.evidence(data)
    lib, paths, code, pcs, slide = image(folder, data["build"])
    require(
        sha(folder / "driver.s") == read(HERE / "review.json")["assembly_sha256"]
        and code.encode() == (folder / "driver.s").read_bytes(),
        "reviewed assembly required",
    )
    asm = audit.inspect(code, pcs)
    negative = timing.negative(lib, paths, pcs, slide)
    warm = timing.warm(paths)
    dump(
        folder / "freeze.json",
        dict(
            sources=audit.sources(),
            build=data["build"],
            results=results,
            negative=negative,
            warm=warm,
            host=timing.host(),
            assembly=asm,
            pcs=pcs,
        ),
    )
    audit.freeze(folder)


def measure(folder, i):
    checksum = sha(folder / "freeze.json")
    f = audit.freeze(folder)
    if i == 2:
        audit.check_run(read(folder / "run-1.json"), 1, f, checksum)
    lib, paths, code, pcs, slide = image(folder, f["build"])
    require(
        pcs == f["pcs"]
        and code.encode() == (folder / "driver.s").read_bytes()
        and timing.host() == f["host"],
        "changed environment",
    )
    r = dict(
        complete=False,
        run=i,
        seed=audit.SEEDS[i - 1],
        host=f["host"],
        freeze_sha256=checksum,
        library_sha256=f["build"]["library_sha256"],
        load_before=os.getloadavg(),
        pairs=[],
    )
    with (folder / f"run-{i}.json").open("x") as log:
        gc.disable()
        try:
            r["warm"] = timing.warm(paths)
            require(r["warm"] == f["warm"], "warm-up drift")
            for first in audit.order(i):
                timing.pair(lib, paths, pcs, slide, first, f["results"], r["pairs"])
            r["load_after"] = os.getloadavg()
            require(
                sha(folder / "quadrant.dylib") == r["library_sha256"]
                and sha(folder / "freeze.json") == checksum
                and audit.freeze(folder) == f,
                "drift",
            )
            r["complete"] = True
            audit.check_run(r, i, f, checksum)
        except BaseException as exc:
            r.update(complete=False, error=repr(exc))
            raise
        finally:
            gc.enable()
            json.dump(r, log, indent=2, allow_nan=False)
            log.write("\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("inspect", "prepare", "1", "2", "report"))
    ap.add_argument("folder", type=Path)
    args = ap.parse_args()
    folder = args.folder.resolve()
    if args.action == "inspect":
        _, _, asm, pcs, _ = image(folder, read(folder / "checks.json")["build"])
        with (folder / "driver.s").open("x") as stream:
            stream.write(asm)
        print(sha(folder / "driver.s"), audit.inspect(asm, pcs))
    elif args.action == "prepare":
        prepare(folder)
    elif args.action == "report":
        dump(folder / "paired.json", audit.replay(folder))
    else:
        measure(folder, int(args.action))
