"""Replay the vector LF archive offline, using only its recorded raw outputs."""

import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import re

import vector_run as run
from vector_run import HERE, ROOT, native_lf, require


CORPUS = HERE.parent / "inventory-check.json"
VECTOR_FORMAT = 1
SHA256 = re.compile(r"[0-9a-f]{64}")
LANES = ("minus", "plus", "flux_left", "flux_right")
RAW_KEYS = {"status", "speed1", "speed2", "guarded", *LANES}
NONFINITE = {"nan": math.nan, "+inf": math.inf, "-inf": -math.inf}
BINARY64 = {"rounding": "FE_TONEAREST", "sizeof_double": 8, "radix": 2, "mantissa_bits": 53,
            "min_exponent": -1021, "max_exponent": 1024, "float_eval_method": 0,
            "contraction": "off", "fast_math": False}


def encode(value):
    return json.dumps(run.serial(value), sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def parse(data):
    def fields(items):
        obj = dict(items)
        require(len(obj) == len(items), "Duplicate JSON object key")
        return obj

    def nonfinite(value):
        raise ValueError(f"Unexpected bare JSON value {value}")

    return json.loads(data, object_pairs_hook=fields, parse_constant=nonfinite)


def equal(actual, expected, label):
    require(encode(actual) == encode(expected), f"{label} differs")


def read_archive(directory):
    directory = Path(directory)
    summary = parse((directory / "results.json").read_bytes())
    with gzip.open(directory / "samples.json.gz", "rb") as archive:
        payload = archive.read()
    require(run.digest(payload) == summary["detail_sha256"], "Uncompressed detail SHA-256 differs")
    details = parse(payload)
    require(payload == encode(details), "Archive detail is not canonical JSON")
    return summary, details


def pin_expectations():
    """Recover the verified SHA-256 for each manifest blob without opening pin C files."""
    entries, manifest_digest = native_lf.read_manifest()
    ledger = parse(CORPUS.read_bytes())
    require(ledger["manifest_sha256"] == manifest_digest, "Corpus ledger manifest SHA-256 differs")
    keyed = {(row["repository"], row["variant"], row["kind"]): row for row in ledger["files"]}
    require(len(keyed) == len(ledger["files"]), "Corpus ledger has duplicate pin identities")
    pins = []
    for entry in entries:
        if entry.kind != "C" or entry.repository not in run.COUNTS:
            continue
        evidence = keyed[entry.repository, entry.variant, entry.kind]
        require(evidence["status"] == "hash_verified" and evidence["revision"] == entry.revision
                and evidence["source_path"] == entry.source_path and evidence["git_blob_sha1"] == entry.expected_blob
                and evidence["expected_git_blob_sha1"] == entry.expected_blob,
                f"Corpus ledger differs from pin manifest for {entry.variant}")
        require(SHA256.fullmatch(evidence["sha256"]), f"Missing pin SHA-256 for {entry.variant}")
        model = native_lf.model_for(entry.repository, entry.variant)
        excluded = entry.repository == "CompressibleEuler" and entry.variant == "compressible_euler_2d"
        standard = model.prefix + "_lax_friedrichs"
        stem = model.prefix + "_wave_propagation" if excluded else standard
        classification = "wave_propagation" if excluded else "standard_lf"
        reason = "Declares wave propagation instead of LF" if excluded else "Declared on the physical state"
        interfaces = tuple(native_lf.AxisAPI(axis, *native_lf.routine_names(stem, axis),
                                             f"{model.prefix}_{axis}_flux") for axis in model.axes)
        missing = tuple(name for axis in model.axes for name in native_lf.routine_names(standard, axis)) if excluded else ()
        includes = tuple(item[1:-1] for item in evidence["include_directives"])
        pins.append(native_lf.Pin(entry, model, model.axes, classification, reason, evidence["sha256"],
                                 interfaces, stem, missing, None, b"", includes))
    require(len(pins) == 30 and len({pin.entry.variant for pin in pins}) == 30, "Incomplete vector pin manifest")
    return pins


def check_compiler(compiler, pins):
    require(set(compiler) == {"compiler", "target", "platform", "architecture", "preprocess_and_compile_flags",
                              "link_flags", "binary64", "include_sets"}, "Unexpected compiler provenance keys")
    for key in ("target", "platform", "architecture"):
        require(isinstance(compiler[key], str) and compiler[key], f"Missing compiler {key}")
    require(isinstance(compiler["compiler"], list) and compiler["compiler"]
            and all(isinstance(line, str) for line in compiler["compiler"]), "Missing compiler version")
    equal(compiler["preprocess_and_compile_flags"], list(native_lf.FLAGS), "Floating-point build flags")
    equal(compiler["binary64"], BINARY64, "Binary64 build constraints")
    link = ["-dynamiclib" if compiler["platform"].startswith(("macOS", "Darwin")) else "-shared", "-lm"]
    equal(compiler["link_flags"], link, "Compiler link flags")
    groups = compiler["include_sets"]
    expected = {frozenset(pin.includes + native_lf.ADAPTER_HEADERS)
                for pin in pins if pin.classification == "standard_lf"}
    require(len(groups) == len(expected), "Missing or extra compiler include group")
    observed = set()
    for group in groups:
        require(set(group) == {"direct_includes", "header_dependencies", "macro_count", "macro_sha256"},
                "Unexpected include provenance keys")
        require(len(group["direct_includes"]) == len(set(group["direct_includes"])), "Duplicate direct include")
        observed.add(frozenset(group["direct_includes"]))
        require(type(group["macro_count"]) is int and group["macro_count"] > 0
                and SHA256.fullmatch(group["macro_sha256"]), "Invalid macro digest record")
        headers = group["header_dependencies"]
        require(headers and len({header["path"] for header in headers}) == len(headers)
                and all(set(h) == {"path", "sha256"} and h["path"] and SHA256.fullmatch(h["sha256"]) for h in headers),
                "Invalid header dependency record")
    require(observed == expected, "Compiler includes differ from the pin ledger and adapter")
    return link


def check_build(build, pin, link):
    expected = (pin.record() | {"adapter_sha256": run.digest(native_lf.adapter(pin).encode("ascii")),
                                "compile_flags": list(native_lf.FLAGS), "link_flags": link})
    equal(build, expected, f"{pin.entry.variant} build and pin metadata")


def _number(value):
    if isinstance(value, str) and value in NONFINITE:
        return NONFINITE[value]
    require(type(value) is float and math.isfinite(value), "Invalid raw binary64 value")
    return value


def raw_result(output, fields):
    require(set(output) == RAW_KEYS and type(output["status"]) is int and output["guarded"] is False,
            "Invalid raw result status, shape or guard")
    groups = {}
    for key in LANES:
        require(set(output[key]) == set(fields), f"Raw {key} field domain differs")
        groups[key] = {name: _number(output[key][name]) for name in fields}
    return native_lf.Result(output["status"], _number(output["speed1"]), _number(output["speed2"]),
                            **groups, guarded=False)


def direction_replay(model, axis, archived):
    """Run a complete directional audit with a replay-only native-call substitute."""
    module = run.field if model.kind in ("maxwell", "vlasov") else run.gas
    pairs, lines = module.pairs(model, axis), module.lines(model, axis)
    context = f"{model.prefix}/{axis}"
    require(archived["axis"] == axis and archived["seed"] == module.SEED, f"{context} identity or seed differs")
    require(set(archived["pairs"]) == set(pairs) and len(pairs) == 40, f"{context} probe identities differ")
    require(set(archived["lines"]) == set(lines), f"{context} line identities differ")

    def observations():
        for label, points in pairs.items():
            archived_pair = archived["pairs"][label]
            equal([archived_pair["left"], archived_pair["right"]], points, f"{context}/{label} pair inputs")
            yield label, points, raw_result(archived_pair["raw"]["output"], model.state)
        for label, points in lines.items():
            archived_line = archived["lines"][label]
            equal(archived_line["points"], points, f"{context}/{label} line inputs")
            faces = archived_line["raw"]["faces"]
            require(len(faces) == len(points) == 8, f"{context}/{label} incomplete faces")
            for index, face in enumerate(faces):
                neighbor = (index + 1) % 8
                require(type(face["left"]) is int and type(face["right"]) is int
                        and (face["left"], face["right"]) == (index, neighbor),
                        f"{context}/{label} raw face order differs")
                result = raw_result({k: face[k] for k in RAW_KEYS}, model.state)
                yield f"{label}/face{index}", (points[index], points[neighbor]), result

    saved = iter(observations())
    consumed = 0

    def read_next(normal, left, right):
        nonlocal consumed
        require(normal == axis, f"{context} unexpected adapter direction {normal}")
        item = next(saved, None)
        require(item is not None, f"{context} called adapter beyond archived outputs")
        label, points, result = item
        equal((left, right), points, f"{context}/{label} adapter input order")
        consumed += 1
        return result

    regenerated = run.direction(model, axis, read_next)
    for failure in regenerated.get("failures", ()):
        if failure["stage"] in ("native_pair", "native_face"):
            raise ValueError(failure["message"])
    require(next(saved, None) is None and consumed == 40 + 8 * len(lines),
            f"{context} did not consume every archived raw output")
    equal(regenerated, archived, f"{context} regenerated direction")
    return regenerated


def replay(directory):
    stored, details = read_archive(directory)
    require(set(stored) == {"format", "compiler", "sources", "exclusions", "face_controls",
                            "rows", "mismatches", "detail_sha256"}, "Unexpected summary keys")
    equal(stored["format"], VECTOR_FORMAT, "Archive format")
    equal(stored["sources"], run.sources(), "Replay source digests")
    equal(stored["face_controls"], run.controls.face_controls(), "Face mutation controls")
    pins = pin_expectations()
    excludes = [pin.record() for pin in pins if pin.classification == "wave_propagation"]
    equal(stored["exclusions"], excludes, "Euler directional exclusions")
    require(len(excludes) == 1 and excludes[0]["axes"] == ["x", "y"], "Unexpected excluded directions")
    pins = [pin for pin in pins if pin.classification == "standard_lf"]
    require(len(pins) == 29 and set(details) == {pin.entry.variant for pin in pins}, "Archived vector pin coverage differs")
    link = check_compiler(stored["compiler"], pins)
    rows, mismatches = [], []
    counts = Counter()
    for pin in pins:
        variant = pin.entry.variant
        detail = details[variant]
        require(set(detail) == {"build", "axes"}, f"Unexpected {variant} detail keys")
        check_build(detail["build"], pin, link)
        require(set(detail["axes"]) == set(pin.axes), f"{variant} archived directional coverage differs")
        for axis in pin.axes:
            archived = detail["axes"][axis]
            regenerated = direction_replay(pin.model, axis, archived)
            counts[pin.entry.repository] += 1
            try:
                rows.append({"repository": pin.entry.repository, **run.summary(pin.model, axis, regenerated)})
            except ValueError as exc:
                mismatches.append([variant, axis, str(exc)])
    require(counts == run.COUNTS and sum(counts.values()) == 70, "Unexpected vector direction totals")
    equal(rows, stored["rows"], "Replay summary rows")
    equal(mismatches, stored["mismatches"], "Replay mismatch rows")
    require(not mismatches and len(rows) == 70, "Archived acceptance includes directional mismatches")
    equal(stored["sources"], run.sources(), "Replay sources after verification")
    return {"variants": len(pins), "directions": len(rows), "pairs": 40 * len(rows),
            "lines": sum(row["lines"] for row in rows)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=HERE)
    args = parser.parse_args()
    result = replay(args.directory)
    print(f"Replayed {result['variants']} variants, {result['directions']} directions, "
          f"{result['pairs']} interface pairs and {result['lines']} periodic lines")


if __name__ == "__main__":
    main()
