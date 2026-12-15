"""Collect and independently audit six cases before accepting a reference input."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import audit

HERE = Path(__file__).resolve().parent


def accept(directory, report):
    if report.exists():
        raise FileExistsError(report)
    status = audit.main([str(directory), "--out", str(report)])
    if status:
        return 2
    checked = json.loads(report.read_bytes())
    if checked.get("audit_pass") is not True:
        return 2
    decisions = checked["recomputed_summary"]
    reference = decisions["designate_rounded_reference_input"] is True
    sensitivity = decisions["both_tested_perturbations_pass"] is True
    print("Rounded reference accepted" if reference else "Rounded reference rejected")
    print("Both perturbations passed" if sensitivity else "Perturbation check failed")
    return 0 if reference and sensitivity else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory for raw study files")
    parser.add_argument("--audit", type=Path, required=True, help="new independent report")
    parser.add_argument("--replay", action="store_true", help="audit an existing study only")
    args = parser.parse_args(argv)
    if args.audit.exists():
        raise FileExistsError(args.audit)
    if not args.replay:
        if sys.platform != "darwin":
            parser.error("The eight-partition study needs macOS. Use --replay to check saved data.")
        if args.out.exists():
            raise FileExistsError(args.out)
        result = subprocess.run([sys.executable, "-B", str(HERE / "study.py"), "--out", str(args.out)])
        if result.returncode not in (0, 1) or not (args.out / "summary.json").exists():
            return 2
    return accept(args.out, args.audit)


if __name__ == "__main__":
    raise SystemExit(main())
