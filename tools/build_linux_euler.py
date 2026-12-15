"""Build both Euler schedules with the raw Linux clock and run their small checks."""

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks/lanyon/ew_generated"))
import ew_full


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--source", required=True, type=Path)
    args = parser.parse_args()
    if sys.platform != "linux":
        parser.error("Use ew_full.py directly on macOS")
    # The historical timing translation unit includes time.h in strict C11.
    # Expose clock_gettime and CLOCK_MONOTONIC_RAW before the first header.
    flags = ew_full.full.FLAGS
    try:
        ew_full.full.FLAGS = [*flags, "-D_GNU_SOURCE"]
        ew_full.run(args.folder.resolve(), args.source, None)
    finally:
        ew_full.full.FLAGS = flags


if __name__ == "__main__":
    main()
