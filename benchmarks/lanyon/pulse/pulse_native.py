"""Build one strict library and exercise the same call site for every pulse method."""

import ctypes as ct
import hashlib
import json
import math
import shlex
import struct
import subprocess
import sys

from pulse_protocol import (
    BATCH,
    BLOB,
    HERE,
    PIN,
    PLAN,
    REV,
    ROOT,
    SOURCES,
    SYMBOLS,
    N,
    compile_command,
    digest,
    pack_plan,
    pulse,
    require,
    rotate,
    sha,
    shifted_block,
    validate_row,
)

sys.path.insert(0, str(ROOT / "tools"))
import pulse_c
import pulse_graph

sys.path.pop(0)

UPSTREAM = "linear_advection_1d.c"


def generate(folder):
    specs = [pulse_graph.load_spec(ROOT / f"examples/pulse-{form}.json") for form in ("short", "explicit")]
    require(
        specs[0] == specs[1] and pulse_graph.evaluate_plan(specs[0]).steps == PLAN["steps"],
        "specification mismatch",
    )
    (folder / "specification.json").write_bytes(specs[0].canonical_bytes())
    graph = pulse_graph.default_graph()
    (folder / "graph.json").write_bytes(graph.canonical_bytes())
    (folder / "pulse.c").write_text(pulse_c.render(graph))


def build(folder, pins):
    folder = folder.resolve(strict=True)
    catalog = json.loads((HERE.parent / "upstream.json").read_bytes())["AdvectionDiffusion"]
    data = (pins / UPSTREAM).read_bytes()
    blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
    require(
        REV == catalog["revision"]
        and blob == BLOB == catalog["variants"]["linear_advection_1d"]["C"]
        and digest(data) == PIN,
        "bad public component",
    )
    # The public file is the only include in this directory.
    include = folder / "public"
    include.mkdir()
    (include / UPSTREAM).write_bytes(data)
    generate(folder)
    library = folder / "pulse.dylib"
    require(not library.exists(), "image already exists")
    args = compile_command(folder)
    compiler = subprocess.check_output(["clang", "--version"], text=True).strip()
    actions = subprocess.run([*args, "-###"], cwd=ROOT, check=True, text=True, capture_output=True)
    jobs = [shlex.split(line) for line in actions.stderr.splitlines() if '"-cc1"' in line]
    excluded = {
        "-ffast-math",
        "-menable-unsafe-fp-math",
        "-menable-no-infs",
        "-menable-no-nans",
        "-fno-signed-zeros",
        "-fapprox-func",
        "-freciprocal-math",
        "-funsafe-math-optimizations",
        "-fassociative-math",
        "-ffinite-math-only",
        "-ffp-contract=fast",
        "-ffp-contract=on",
    }
    require(
        len(jobs) == 4 and all("-ffp-contract=off" in job and not excluded.intersection(job) for job in jobs),
        "unexpected compile action",
    )
    subprocess.run(args, cwd=ROOT, check=True)
    require(sha(include / UPSTREAM) == PIN, "pin changed during build")
    return library, {
        "compiler": compiler,
        "library_sha256": sha(library),
        "command": [s.replace(str(folder), "$BUILD") for s in args],
        "public": {"revision": REV, "git_blob": BLOB, "sha256": PIN},
    }


class Config(ct.Structure):
    _fields_ = [
        ("n", ct.c_size_t),
        ("length", ct.c_double),
        ("velocity", ct.c_double),
        ("time", ct.c_double),
        ("cfl", ct.c_double),
    ]


class Result(ct.Structure):
    _fields_ = [
        ("steps", ct.c_size_t),
        ("dx", ct.c_double),
        ("dt", ct.c_double),
        ("scale", ct.c_double),
        ("predictor", ct.c_double),
        ("status", ct.c_int),
        ("update", ct.c_size_t),
    ]


class Evaluated(ct.Structure):
    _fields_ = [("steps", ct.c_size_t)] + [
        (k, ct.c_double) for k in ("dx", "dt", "scale", "c", "predictor", "positive_speed", "negative_speed")
    ]


def unpack(row):
    return {k: getattr(row, k) for k, _ in row._fields_ if k != "update"}


def load(path):
    lib = ct.CDLL(str(path.resolve(strict=True)))
    ptr = ct.c_void_p
    shared = [ptr, ct.POINTER(Config), ptr, ptr, ct.POINTER(Result)]
    for name, args in {
        "ck_pulse_once": shared,
        "ck_pulse_batch": [ptr, *shared, ct.POINTER(ct.c_uint64)],
        "ck_pulse_plan_eval": [ct.POINTER(Config), ct.POINTER(Evaluated)],
        "wave1_create": [ct.POINTER(Config), ct.POINTER(ptr), ptr],
        "ck_wave1_step": [ptr, ptr, ptr],
    }.items():
        fn = getattr(lib, name)
        fn.argtypes = args
        fn.restype = ct.c_int
    lib.ck_wave1_plan_destroy.argtypes = [ptr]
    lib.ck_wave1_plan_destroy.restype = None
    return lib


def once(lib, method, cfg, field):
    inp = ct.create_string_buffer(field, len(field))
    out = (ct.c_double * cfg.n)(*([math.nan] * cfg.n))
    result = Result()
    status = lib.ck_pulse_once(getattr(lib, SYMBOLS[method]), ct.byref(cfg), inp, out, ct.byref(result))
    require(result.update == ct.cast(getattr(lib, SYMBOLS[method]), ct.c_void_p).value, "wrong live update")
    require(status == 0 and inp.raw == field and all(map(math.isfinite, out)), "failed solve")
    return bytes(out), unpack(result)


def preflight(lib, folder):
    initial = b"".join(pulse(j) for j in range(N))
    fields, gap = {}, {}
    for v in (1, -1):
        cfg = Config(N, 1, v, 2, 0.9)
        evaluated = Evaluated()
        require(lib.ck_pulse_plan_eval(ct.byref(cfg), ct.byref(evaluated)) == 0, "graph rejected pulse")
        expected = {k: x for k, x in PLAN.items() if k != "status"}
        require(
            unpack(evaluated)
            == {**expected, "c": PLAN["scale"], "positive_speed": max(v, 0), "negative_speed": min(v, 0)},
            "plan mismatch",
        )
        by_method = {}
        for method in SYMBOLS:
            parts = []
            for j in range(N):
                out, info = once(lib, method, cfg, pulse(j))
                require(pack_plan(info, 0) == pack_plan(PLAN, 0), "preflight plan mismatch")
                require(j == 0 or out == rotate(parts[0], j), "translation differs")
                parts.append(out)
            buf = by_method[method] = b"".join(parts)
            key = f"{method}-{v}"
            (folder / (key + ".f64")).write_bytes(buf)
            fields[key] = digest(buf)
        require(by_method["wave1"] == by_method["generated"], "signed deployment bits")
        gap[str(v)] = max(
            abs(x - y)
            for (x,), (y,) in zip(
                struct.iter_unpack("<d", by_method["generated"]),
                struct.iter_unpack("<d", by_method["adapted"]),
                strict=True,
            )
        )
        require(gap[str(v)] <= 1e-11, "public deployment error")
    return {"input_sha256": digest(initial), "fields": fields, "gap": gap}


def observe(lib, method, case):
    cfg = Config(*case.config())
    n = cfg.n
    data = struct.pack(f"<{n}d", *case.initial)
    answer, plan = once(lib, method, cfg, data)
    buf = ct.create_string_buffer(data, len(data))
    p = ct.c_void_p()
    require(lib.wave1_create(ct.byref(cfg), ct.byref(p), getattr(lib, SYMBOLS[method])) == 0, "plan creation")
    frames = []
    try:
        for _ in range(plan["steps"]):
            require(lib.ck_wave1_step(p, buf, buf) == 0, "step failure")
            frames.append(buf.raw)
    finally:
        lib.ck_wave1_plan_destroy(p)
    require(answer == frames[-1], "step and full solve disagree")
    return data, plan, frames


def compare_suite(lib):
    sys.path.insert(0, str(ROOT / "tools"))
    import pulse_verification as suite

    sys.path.pop(0)
    evidence = []
    for case in suite.cases():
        data, info, frames = observe(lib, "generated", case)
        row = {
            "name": case.name,
            "config": list(case.config()),
            "plan": info,
            "initial_sha256": digest(data),
            "final_sha256": digest(frames[-1]),
            "generated_sha256": digest(data + b"".join(frames)),
        }
        for method in ("wave1", "adapted"):
            initial, plan, other = observe(lib, method, case)
            require(data == initial and plan == info, "unequal accuracy case")
            if method == "wave1":
                require(other == frames, "wave1 step bits")
            gap = 0.0
            for x, y in zip(frames, other, strict=True):
                for (a,), (b,) in zip(struct.iter_unpack("<d", x), struct.iter_unpack("<d", y), strict=True):
                    require(math.isfinite(a) and math.isfinite(b), "nonfinite stage")
                    gap = max(gap, abs(a - b))
            require(gap <= 1e-11, "excess field difference")
            row[method + "_sha256"] = digest(data + b"".join(other))
            row[method + "_gap"] = gap
        evidence.append(row)
    return evidence


def batch_pair(lib, spec, inputs, tables, dest, addresses):
    row = dict(spec)
    dest.append(row)
    v = spec["velocity"]
    batch = shifted_block(inputs, spec["variant"])
    inp = ct.create_string_buffer(len(batch))
    out = ct.create_string_buffer(len(batch))
    nan = struct.pack("<d", math.nan) * (N * BATCH)
    rows = (Result * BATCH)()
    methods = [("ck", "generated"), ("other", spec["baseline"])]
    if spec["first"] == "other":
        methods.reverse()
    for key, method in methods:
        cfg = Config(N, 1, v, 2, 0.9)
        duration = ct.c_uint64()
        symbol = SYMBOLS[method]
        update = getattr(lib, symbol)
        ct.memset(rows, 255, ct.sizeof(rows))
        ct.memmove(inp, batch, len(batch))
        ct.memmove(out, nan, len(nan))
        status = lib.ck_pulse_batch(
            lib.ck_pulse_once, update, ct.byref(cfg), inp, out, rows, ct.byref(duration)
        )
        ptr = ct.cast(update, ct.c_void_p).value
        slide = ptr - addresses[method]
        row[key] = {
            "ns": duration.value,
            "symbol": symbol,
            "velocity": v,
            "status": status,
            "input_sha256": digest(inp.raw),
            "output_sha256": digest(out.raw),
            "count": len(rows),
        }
        for i, res in enumerate(rows):
            if res.update != ptr or pack_plan(unpack(res), 0) != pack_plan(PLAN, 0):
                row[key]["failed_index"] = i
                row[key]["failed_status"] = res.status
                raise ValueError("bad plan inside batch")
        row[key].update(plan=unpack(rows[0]), address=rows[0].update - slide)
        row[key]["plans_sha256"] = digest(b"".join(pack_plan(unpack(res), res.update - slide) for res in rows))
        require(
            inp.raw == batch and out.raw == shifted_block(tables[v, method], spec["variant"]),
            "changed input or output bits",
        )
        require(status == 0 and duration.value >= 500000, "failed or short batch")
    validate_row(row, spec, inputs, tables, addresses)


def check_dispatch(lib, folder):
    """Use the real per-solve entry with a counting callback in a separate untimed run."""
    callback = ct.CFUNCTYPE(None, ct.c_void_p, ct.c_void_p, ct.c_void_p)
    evidence = []
    for v in (1, -1):
        cfg = Config(N, 1, v, 2, 0.9)
        for key, symbol in SYMBOLS.items():
            update = callback((symbol, lib))
            counts = []

            @callback
            def counted(plan, q, out, counts=counts, update=update):
                counts.append(plan)
                update(plan, q, out)

            inp = ct.create_string_buffer(pulse(0), N * 8)
            out = (ct.c_double * N)(*([math.nan] * N))
            result = Result()
            status = lib.ck_pulse_once(counted, ct.byref(cfg), inp, out, ct.byref(result))
            expected = (folder / f"{key}-{v}.f64").read_bytes()[: 8 * N]
            require(len(counts) == PLAN["steps"] and len(set(counts)) == 1, "inactive or substituted update")
            require(
                result.update == ct.cast(counted, ct.c_void_p).value
                and status == 0
                and pack_plan(unpack(result), 0) == pack_plan(PLAN, 0)
                and bytes(out) == expected
                and inp.raw == pulse(0),
                "dispatch changed result",
            )
            evidence.append(
                {"velocity": v, "method": key, "calls": len(counts), "final_sha256": digest(bytes(out))}
            )
    return evidence


def dead_dispatch(folder, build):
    """Force the same independent update for every request. A numerical check alone could miss this."""
    import pulse_machine as machine

    text = (HERE / "batch.c").read_text()
    anchor = "    ck_wave1_plan *plan = NULL;"
    require(text.count(anchor) == 1, "mutation anchor")
    injected = "    extern void wave1_native_update(ck_wave1_plan *, const double *, double *);\n    update = wave1_native_update;\n"
    wrong = folder / "wrong.c"
    wrong.write_text(text.replace(anchor, injected + anchor))
    binary = folder / "wrong.dylib"
    args = [arg.replace("$BUILD", str(folder.resolve())) for arg in build["command"]]
    args[args.index(SOURCES[-1])] = str(wrong.resolve())
    args[-1] = str(binary.resolve())
    subprocess.run(args, cwd=ROOT, check=True)
    lib = load(binary)
    code = machine.listing(binary)
    try:
        machine.inspect(code, machine.addresses(binary, lib))
    except ValueError as error:
        require(
            str(error) in ("update dispatch", "fresh allocation, dispatch and output", "plan wiring"),
            "dispatch not rejected by structural check: " + str(error),
        )
        cause = str(error)
    else:
        raise ValueError("undetected dead update")
    try:
        check_dispatch(lib, folder)
    except ValueError as error:
        require(str(error) == "inactive or substituted update", "dispatch control missed")
    else:
        raise ValueError("dispatch control executed")
    return {
        "rejected_by": cause,
        "callback_rejected": True,
        "mutation_sha256": sha(wrong),
        "assembly_sha256": digest(code.encode()),
    }
