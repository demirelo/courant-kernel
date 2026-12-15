"""Explicit wave comparison. Use the shared Burgers protocol with three baselines."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bg_generated"))

import bg_protocol as p
import measure
from bg_protocol import digest, read, require, sha


class WaveEvidence:
    @staticmethod
    def files():
        return [x for x in HERE.iterdir() if x.suffix in {".py", ".c", ".json"}] + [
            p.ROOT / k
            for k in (
                "tools/bw_synthesis.py",
                "tools/bw_emit_lean.py",
                "tools/bw_emit_c.py",
                "docs/BURGERS-WAVE-SYNTHESIS.md",
                "Tests/BurgersWavesDeployment.lean",
                "Tests/R37Signatures.lean",
                "specs/R37-STATEMENTS-v1.txt",
                "CourantKernel/GeneratedBurgersWaves.lean",
            )
        ]

    @staticmethod
    def check_evidence(tables):
        s = read(HERE / "synthesis.json")
        report = read(HERE / "verification.json")
        require(
            s["graph_sha256"]["direct"] == report["graph_sha256"]
            and s["shared_face_manifest_sha256"] == sha(p.HERE / "synthesis.json"),
            "wrong wave graph",
        )
        for files in (report["sources_sha256"], s["sources_sha256"], s["generated_sha256"]):
            require(files and all(sha(p.ROOT / k) == h for k, h in files.items()), "source drift")
        require(
            report["passed"] and len(report["cases"]) == 29 and report["full_steps_compared"] == 4469,
            "incomplete replay",
        )
        require(
            {x["kind"] for x in report["mutations"]}
            == {"sign", "neighbor", "volume", "seam", "limiter", "cut", "dispatch"}
            and len(report["lean_rejections"]) == 3
            and all(x["passed"] for group in ("mutations", "lean_rejections") for x in report[group]),
            "missing controls",
        )
        control = next(x for x in report["mutations"] if x["kind"] == "dispatch")
        require(
            control["trajectory_word_mismatches"] == 0 and not control["capture"]["dispatch_matches"],
            "wrong dispatch control",
        )
        for key in ("handwritten", "lean"):
            expected = {(c, n) for c in p.CASES for n in (64, 128, 256, 512)}
            words = 0
            for x in report["cases"]:
                require(
                    x["passed"]
                    and x["waves"]["dispatch_matches"]
                    and x["waves"]["euler_calls"] == 2 * x["schedule"]["steps"],
                    "unverified trajectory",
                )
                for quantity in (
                    "first",
                    "second",
                    "field",
                    "transfer",
                    "cumulative",
                    "first_rate",
                    "second_rate",
                ):
                    part = x["exact"][key][quantity]
                    require(
                        part["word_mismatches"] == part["zero_sign_differences"] == part["nonfinite_words"] == 0
                        and part["generated_sha256"] == part[key + "_sha256"],
                        "different replay",
                    )
                    words += part["words_compared"]
                if x["canonical"]:
                    case, n = x["case"], x["schedule"]["cells"]
                    expected.remove((case, n))
                    if n == 128:
                        buf = tables[case, "generated"]
                        require(
                            x["initial_sha256"] == digest(tables[case, "initial"][:1024])
                            and x["final_sha256"] == digest(buf[:1024])
                            and x["full_transfer_bits"] == buf[1024:1032][::-1].hex(),
                            "different canonical solve",
                        )
            require(
                not expected and words == report["exact_totals"][key]["words_compared"] == 4838743,
                "replay coverage",
            )


WAVES = p.Study(
    {**p.SYMBOLS, "generated": "bw_generated_euler", "shared": "bg_generated_euler"},
    [*p.SOURCES[:-1], "benchmarks/lanyon/bw_generated/generated.c", p.SOURCES[-1]],
    (516002, 156031),
    920380,
    "a3fd865ea126548470b425d47390b7409c65cb1b85f6ae03cdf3add6cbfa6870",
    "f2c810021657a59da0fccc60198e064c3b9bd6abc8ad178e10bcbf22a10b1558",
    WaveEvidence,
)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("prepare", "1", "2", "replay"))
    ap.add_argument("folder", type=Path)
    ap.add_argument("--pins", type=Path)
    args = ap.parse_args()
    if args.action == "prepare":
        if not args.pins:
            ap.error("Specify the pinned file directory")
        measure.prepare(args.folder, args.pins, WAVES)
    elif args.action == "replay":
        p.dump(args.folder / "paired.json", p.replay(args.folder, WAVES))
    else:
        measure.measure(args.folder, int(args.action), WAVES)
