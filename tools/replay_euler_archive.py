"""Use the original binary64 fixtures for the frozen Euler wave audit."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

FOLDER = Path(__file__).resolve().parents[1] / "benchmarks/lanyon/ew_generated"
sys.path.insert(0, str(FOLDER))
import ew_verify as audit

REPORT = "09625d9e2008c8d76e2dc4158f08fc01b678ec47ff8be7c68185b797b99d1c35"


def restore(name, local, digest):
    raw = (FOLDER / "m4-max" / (name + ".f64le")).read_bytes()
    saved = np.frombuffer(raw, dtype="<f8").reshape(local.shape)
    audit.records.require(audit.protocol.field_digest(saved) == digest, "Euler fixture digest differs")
    # Track generator drift separately from the exact archived input check.
    # NumPy vector operations and exp can round differently across hosts.
    np.testing.assert_allclose(saved, local, rtol=1e-13, atol=1e-14, equal_nan=False)
    return saved


def replay(pin):
    raw = (FOLDER / "verification.json").read_bytes()
    audit.records.require(hashlib.sha256(raw).hexdigest() == REPORT, "Euler report digest differs")
    report = json.loads(raw)
    components, grids = audit.fixtures(), audit.sweep_fixtures()
    for block in report["components"]:
        key = block["name"]
        labels, local = components[key]
        components[key] = labels, restore(key, local, block["input_sha256"])
    for sweep in report["sweeps"]:
        key = sweep["fixture"]
        grids[key] = restore(key, grids[key], sweep["initial_sha256"])

    # The historical verifier has no input arguments for its two providers.
    # Change only these providers for this single-process archive invocation.
    originals = audit.fixtures, audit.sweep_fixtures
    try:
        audit.fixtures = lambda: components
        audit.sweep_fixtures = lambda: grids
        audit.check_archive(report, pin)
    finally:
        audit.fixtures, audit.sweep_fixtures = originals


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    replay(parser.parse_args().source)
