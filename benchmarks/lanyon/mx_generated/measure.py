"""Run one preflight or one fresh process of the verified Maxwell study."""

import argparse
import ctypes as ct
import gc
import json
import os
from pathlib import Path

import mx_audit as audit
import mx_live as live
import mx_protocol as p
import numpy as np
from mx_protocol import digest, dump, read, require, sha


def prepare(folder, pins):
    folder.mkdir(exist_ok=False, parents=True)
    before = audit.sources()
    build = live.build(folder, pins)
    binary = folder / "field.dylib"
    lib = live.load(binary)
    code, addresses = audit.loaded(binary, lib)
    (folder / "field.s").write_text(code)
    assembly = audit.inspect(code, addresses)
    negative = live.negative(folder)
    gaps, tests = live.preflight(lib, folder)
    dump(folder / "preflight.json", tests)
    freeze = {
        "sources": before,
        "build": build,
        "assembly": assembly,
        "gaps": gaps,
        "control": negative,
        "host": live.host(),
        "records": {name: sha(folder / name) for name in sorted(audit.RECORDS)},
    }
    require(sha(binary) == build["library_sha256"], "changed image")
    audit.check_freeze(folder, freeze)
    dump(folder / "freeze.json", freeze)


def pair(lib, addresses, spec, tables, dest):
    row = dict(spec)
    dest.append(row)
    n = spec["n"]
    buf = p.shift(tables[n, "initial"], n, spec["shift"])
    source = np.frombuffer(buf, dtype="<f8").reshape(n, n, 6)
    initial = live.empty(n)
    output = live.empty(n)
    order = [("ck", "generated"), ("other", spec["baseline"])]
    if spec["first"] == "other":
        order.reverse()
    for key, method in order:
        record = live.Result()
        symbol = p.SYMBOLS[method]
        target = getattr(lib, symbol)
        initial[:] = source
        output.fill(np.nan)
        status = lib.mx_time(target, n, 0.137, 0.4, initial.ctypes.data, output.ctypes.data, ct.byref(record))
        row[key] = {
            "status": status,
            "ns": record.ns,
            "symbol": symbol,
            "input_sha256": digest(initial.tobytes()),
            "output_sha256": digest(output.tobytes()),
        }
        require(status == 0 and record.ns >= 500000, "failed or short solve")
        require(record.address == live.pointer(target) and record.values() == p.plan(n), "incorrect live plan")
        slide = live.pointer(getattr(lib, p.SYMBOLS["generated"])) - addresses["generated"]
        row[key].update(plan=record.values(), address=record.address - slide)
        expected = p.shift(tables[n, method], n, spec["shift"])
        require(initial.tobytes() == buf and output.tobytes() == expected, "input or endpoint bytes changed")
    p.validate_pair(row, spec, tables, addresses)


def measure(folder, run):
    path = folder / "freeze.json"
    binary = folder / "field.dylib"
    checksum = sha(path)
    freeze = read(path)
    tables = audit.check_freeze(folder, freeze)
    require(
        sha(binary) == freeze["build"]["library_sha256"] and live.host() == freeze["host"],
        "host or binary changed",
    )
    if run == 2:
        p.check_run(read(folder / "run-1.json"), 1, freeze, checksum, tables)
    lib = live.load(binary)
    code, addresses = audit.loaded(binary, lib)
    require(audit.inspect(code, addresses) == freeze["assembly"], "loaded assembly changed")
    report = {
        "complete": False,
        "host": live.host(),
        "run": run,
        "seed": p.SEEDS[run - 1],
        "library_sha256": sha(binary),
        "freeze_sha256": checksum,
        "load_before": os.getloadavg(),
        "warm": [],
        "pairs": [],
    }
    with (folder / f"run-{run}.json").open("x") as stream:
        gc.disable()
        try:
            for name, jobs in zip(("warm", "pairs"), p.schedule(run), strict=True):
                for spec in jobs:
                    pair(lib, addresses, spec, tables, report[name])
            report["load_after"] = os.getloadavg()
            require(
                sha(path) == checksum
                and sha(binary) == report["library_sha256"]
                and audit.sources() == freeze["sources"],
                "source drift",
            )
            report["complete"] = True
            p.check_run(report, run, freeze, checksum, tables)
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
            ap.error("Supply the pinned Maxwell implementation directory")
        prepare(args.folder, args.pins)
    else:
        measure(args.folder, int(args.action))
