"""Build the original and one-site Burgers DG drivers, with optional counting."""

import ctypes as ct
import difflib
import json
from pathlib import Path
import runpy
import subprocess


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SYNTHESIS = HERE.parent / "dg_synthesis"
SYNTH = runpy.run_path(str(SYNTHESIS / "verify.py"))
DG = SYNTH["DG"]
CONFIG, STATS = DG["Config"], DG["Stats"]
sha, require = SYNTH["sha"], SYNTH["require"]

FLAGS = ("-std=c11", "-O3", "-mcpu=apple-m4", "-fno-lto", "-fno-fast-math", "-ffp-contract=off", "-fPIC")
STRICT = ("-Wall", "-Wextra", "-Wpedantic", "-Werror")
ORIGINAL_LINE = b"        double dt = speed == 0 ? remaining : fmin(remaining, (cfl_limit / (double)n) / speed);\n"
SMALLER_LINE = ORIGINAL_LINE.replace(b"cfl_limit", b"0.095")
RENAMED = {
    "burgers_dg_native": "ck_dg_steps_smaller_native",
    "burgers_dg_residual": "ck_dg_steps_smaller_residual",
    "burgers_dg_solve_with": "ck_dg_steps_smaller_solve_with",
    "ck_burgers_dg_solve": "ck_dg_steps_smaller_solve",
    "ck_dg_steps_reset_counts": "ck_dg_steps_smaller_reset_counts",
    "ck_dg_steps_read_counts": "ck_dg_steps_smaller_read_counts",
}
CONTROL = {name: renamed.replace("smaller", "control") for name, renamed in RENAMED.items()}
COUNTERS = b"""
static _Thread_local size_t attempted_steps, rhs_evaluations;

void ck_dg_steps_reset_counts(void)
{
    attempted_steps = 0;
    rhs_evaluations = 0;
}

void ck_dg_steps_read_counts(size_t *attempts, size_t *rhs)
{
    *attempts = attempted_steps;
    *rhs = rhs_evaluations;
}
"""


def replace_once(source, old, new):
    require(source.count(old) == 1, f"Driver edit is no longer unique: {old!r}")
    return source.replace(old, new, 1)


def add_counters(source):
    base = b"static const double cfl_limit = 0.1;\n"
    result = replace_once(source, base, COUNTERS + b"\n" + base)
    attempt = b"    const ck_burgers_dg_cell *stage = q;\n"
    result = replace_once(result, attempt, b"    ++attempted_steps;\n" + attempt)
    rhs = b"        const double outward = burgers_dg_residual(config, ops, stage, next);\n"
    return replace_once(result, rhs, b"        ++rhs_evaluations;\n" + rhs)


def audit_drivers(folder):
    control = (ROOT / "solver/burgers_dg.c").read_bytes()
    smaller = replace_once(control, ORIGINAL_LINE, SMALLER_LINE)
    require(replace_once(smaller, SMALLER_LINE, ORIGINAL_LINE) == control,
            "The smaller-target source did not round trip to the control")
    counted = add_counters(control)
    counted_smaller = add_counters(smaller)
    require(replace_once(counted, ORIGINAL_LINE, SMALLER_LINE) == counted_smaller,
            "The counted drivers differ outside the trial step setting")
    records = {}
    for name, data in (("control", control), ("smaller", smaller),
                       ("counted-control", counted), ("counted-smaller", counted_smaller)):
        filename = f"{name}.c"
        (folder / filename).write_bytes(data)
        records[filename] = sha(data)
    diff = difflib.unified_diff(control.decode().splitlines(), smaller.decode().splitlines(),
                                "control.c", "smaller.c", lineterm="")
    return {"sha256": records, "trial_step_edit": list(diff),
            "source_line": control.splitlines().index(ORIGINAL_LINE.rstrip()) + 1,
            "counted_entries": ["try_step entry", "immediately before every residual call"]}


def baseline_records():
    baseline, original_hash = SYNTH["original_archive"]()
    archive = SYNTHESIS / "accuracy-m4-max.json"
    data = archive.read_bytes()
    synthesized = json.loads(data)
    require(synthesized["original_archive_sha256"] == original_hash and all(synthesized["gates"].values()),
            "The synthesis accuracy archive no longer matches the original DG baseline")
    for name, digest in synthesized["sources"].items():
        require(sha((ROOT / name).read_bytes()) == digest, f"Frozen synthesis source changed: {name}")
    return baseline, synthesized, {"original_dg": original_hash, "synthesized_dg": sha(data)}


def configure(lib, counted):
    ptr = ct.c_void_p
    lib.ck_dg_steps_solve.argtypes = [ct.c_int, ct.c_int, CONFIG, ptr, ptr, ct.POINTER(STATS)]
    lib.ck_dg_steps_solve.restype = ct.c_int
    lib.ck_dg_steps_residual.argtypes = [ct.c_int, CONFIG, ptr, ptr]
    lib.ck_dg_steps_residual.restype = ct.c_double
    if counted:
        lib.ck_dg_steps_counts.argtypes = [ct.c_int, ct.POINTER(ct.c_size_t), ct.POINTER(ct.c_size_t)]
        lib.ck_dg_steps_counts.restype = None
    lib.ck_dg_steps_timebase.argtypes = [ct.POINTER(ct.c_uint32), ct.POINTER(ct.c_uint32)]
    lib.ck_dg_steps_timebase.restype = ct.c_int
    lib.ck_dg_steps_adjacent_ticks.argtypes = []
    lib.ck_dg_steps_adjacent_ticks.restype = ct.c_uint64
    lib.ck_dg_steps_ticks.argtypes = [ptr, ct.c_int, ct.c_int, CONFIG, ptr, ptr, ct.POINTER(STATS),
                                     ct.POINTER(ct.c_int)]
    lib.ck_dg_steps_ticks.restype = ct.c_uint64
    lib.ck_dg_steps_touch.argtypes = [ptr, ptr, ct.c_size_t]
    lib.ck_dg_steps_touch.restype = None


def build(folder, source_dir, compiler, reverse):
    audit = audit_drivers(folder)
    pins = SYNTH["pinned_files"](folder, source_dir)
    commands = []

    def run(*parts):
        full = [compiler, *parts]
        subprocess.run(full, cwd=ROOT, check=True)
        commands.append([str(arg).replace(str(folder), "$BUILD") for arg in full])

    def compile_object(name, source, options=(), strict=True):
        path = folder / f"{name}.o"
        run(*FLAGS, *(STRICT if strict else ()), "-I", "solver", "-I", str(folder), *options,
            "-c", str(source), "-o", str(path))
        return path

    rename = tuple(f"-D{before}={after}" for before, after in RENAMED.items())
    control_names = tuple(f"-D{before}={after}" for before, after in CONTROL.items())
    common = [compile_object(f"public{degree}", "benchmarks/lanyon/dg_steps/public.c",
                             (*control_names, f"-DDEGREE={degree}"), strict=False) for degree in (1, 2)]
    common.append(compile_object("timer", "benchmarks/lanyon/dg_steps/timer.c"))
    libraries, link_orders = [], {}
    for counted in (False, True):
        tag = "counted-" if counted else ""
        control = compile_object(f"{tag}control", folder / f"{tag}control.c", control_names)
        smaller = compile_object(f"{tag}smaller", folder / f"{tag}smaller.c", rename)
        entry_flags = (*control_names, "-DCK_DG_STEPS_COUNTED") if counted else control_names
        entry = compile_object(f"{tag}entry", "benchmarks/lanyon/dg_steps/driver.c", entry_flags)
        objects = [control, entry, smaller, *common]
        if reverse:
            objects.reverse()
        name = "counted" if counted else "timed"
        link_orders[name] = [obj.name for obj in objects]
        library = folder / f"{name}.dylib"
        run("-dynamiclib", "-fno-lto", *(str(path) for path in objects), "-lm", "-o", str(library))
        symbols = subprocess.check_output(["nm", "-gU", str(library)], text=True)
        for rule in ("control", "smaller"):
            require(f"_ck_dg_steps_{rule}_solve_with" in symbols, f"Missing prefixed {rule} driver")
        require("_burgers_dg_solve_with" not in symbols, "Unprefixed solve driver exported")
        lib = ct.CDLL(str(library))
        configure(lib, counted)
        libraries.append(lib)
    record = {"flags": FLAGS, "public_pins": pins, "compiler_commands": commands,
              "driver_audit": audit, "reverse_link_order": reverse, "linked_objects": link_orders}
    return libraries[0], libraries[1], record
