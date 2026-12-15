"""Run one preflight or one fresh process of the verified Burgers study."""

import argparse
import ctypes as ct
import gc
import json
import os
from pathlib import Path

import bg_audit as audit
import bg_live as live
import bg_protocol as p
import numpy as np
from bg_protocol import digest, dump, read, require, sha


def prepare(folder, pins, study=p.FACE):
    folder.mkdir(exist_ok=False, parents=True)
    before = audit.sources(study)
    build = live.build(folder, pins, study)
    binary = folder / "field.dylib"
    lib = live.load(binary)
    code, addresses = audit.loaded(binary, lib, study)
    (folder / "field.s").write_text(code)
    assembly = audit.inspect(code, addresses, study)
    negative = live.negative(folder, study)
    gaps, tests = live.preflight(lib, folder, study)
    dump(folder / "preflight.json", tests)
    freeze = {
        "sources": before,
        "build": build,
        "assembly": assembly,
        "gaps": gaps,
        "control": negative,
        "host": live.host(),
        "records": {name: sha(folder / name) for name in sorted(study.records)},
    }
    require(sha(binary) == build["library_sha256"], "changed image")
    audit.check_freeze(folder, freeze, study)
    dump(folder / "freeze.json", freeze)


def pair(lib, addresses, spec, tables, dest, study=p.FACE):
    row = dict(spec)
    dest.append(row)
    case, j = spec["case"], spec["shift"]
    buf = p.batch(tables[case, "initial"], j)
    source = np.frombuffer(buf, dtype="<f8").reshape(128, 128)
    initial = np.empty_like(source)
    output = np.empty_like(source)
    result = (live.Result * 128)()
    ns = ct.c_uint64()
    cfg = live.config(case)
    slide = live.pointer(getattr(lib, study.symbols["generated"])) - addresses["generated"]
    order = [("ck", "generated"), ("other", spec["baseline"])]
    if spec["first"] == "other":
        order.reverse()
    for key, method in order:
        symbol = study.symbols[method]
        target = getattr(lib, symbol)
        initial[:] = source
        output.fill(np.nan)
        ct.memset(result, 255, ct.sizeof(result))
        ns.value = 0
        status = lib.bg_time(
            target, ct.byref(cfg), initial.ctypes.data, output.ctypes.data, result, ct.byref(ns)
        )
        row[key] = {"status": status, "ns": ns.value, "symbol": symbol}
        actual = np.column_stack((output, [r.mass for r in result])).astype("<f8").tobytes()
        row[key].update(input_sha256=digest(initial.tobytes()), output_sha256=digest(actual))
        require(status == 0 and ns.value >= 500000, "failed or short block")
        require(
            all(r.address == live.pointer(target) and r.values() == p.plan(case) for r in result),
            "incorrect live plan",
        )
        row[key].update(plan=result[0].values(), address=result[0].address - slide, checked=len(result))
        require(
            initial.tobytes() == buf and actual == p.batch(tables[case, method], j),
            "input or endpoint bytes changed",
        )
    p.validate_pair(row, spec, tables, addresses, study)


def measure(folder, run, study=p.FACE):
    path = folder / "freeze.json"
    binary = folder / "field.dylib"
    checksum = sha(path)
    freeze = read(path)
    tables = audit.check_freeze(folder, freeze, study)
    require(
        sha(binary) == freeze["build"]["library_sha256"] and live.host() == freeze["host"],
        "host or binary changed",
    )
    if run == 2:
        p.check_run(read(folder / "run-1.json"), 1, freeze, checksum, tables, study)
    lib = live.load(binary)
    code, addresses = audit.loaded(binary, lib, study)
    require(audit.inspect(code, addresses, study) == freeze["assembly"], "loaded assembly changed")
    report = {
        "complete": False,
        "host": live.host(),
        "run": run,
        "seed": study.seeds[run - 1],
        "library_sha256": sha(binary),
        "freeze_sha256": checksum,
        "load_before": os.getloadavg(),
        "warm": [],
        "pairs": [],
    }
    with (folder / f"run-{run}.json").open("x") as stream:
        gc.disable()
        try:
            for name, jobs in zip(("warm", "pairs"), p.schedule(run, study), strict=True):
                for spec in jobs:
                    pair(lib, addresses, spec, tables, report[name], study)
            report["load_after"] = os.getloadavg()
            require(
                sha(path) == checksum
                and sha(binary) == report["library_sha256"]
                and audit.sources(study) == freeze["sources"],
                "source drift",
            )
            report["complete"] = True
            p.check_run(report, run, freeze, checksum, tables, study)
        except BaseException as error:
            report.update(complete=False, error=str(error))
            raise
        finally:
            gc.enable()
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("prepare", "1", "2"))
    ap.add_argument("folder", type=Path)
    ap.add_argument("--pins", type=Path)
    args = ap.parse_args()
    if args.action == "prepare":
        if args.pins is None:
            ap.error("Supply the pinned Burgers implementation directory")
        prepare(args.folder, args.pins)
    else:
        measure(args.folder, int(args.action))
