"""Shared build, source checks and ctypes interface for periodic viscous Burgers grids."""

import ctypes as ct
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import platform
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MANIFEST = HERE.parent / "upstream.json"
PIN_REPO = "BurgersEquation"
PIN_VARIANTS = {f"{d}d": f"viscous_burgers_isotropic_{d}d" for d in (2, 3)}
PIN_BLOBS = {"2d": "7ae54ba56bd80a054202304bb3c9d9350e3ece22",
             "3d": "0940e3ff261436cab1fc4e2819e5a0bad2e15f8d"}
FLAGS = ("-std=c11", "-O3", "-flto", "-fPIC", "-shared",
         "-fno-fast-math", "-ffp-contract=off", "-fno-math-errno")
PROVIDERS = {"generated": "ck_viscous_grids_solve", "raw": "ck_viscous_grids_public_raw_solve",
             "guarded": "ck_viscous_grids_public_guarded_solve"}
OBSERVED_PROVIDERS = {name: symbol + "_observed" for name, symbol in PROVIDERS.items()}
STAGES = {d: {name: f"ck_viscous_grids_{d}d_{name}_stage" for name in PROVIDERS} for d in (2, 3)}
SWEEPS = {d: {name: tuple(f"ck_viscous_grids_{d}d_{name}_{axis}_sweep" for axis in "xyz"[:d])
               for name in PROVIDERS} for d in (2, 3)}
PROBES = {name: f"ck_viscous_grids_{name}_probe" for name in PROVIDERS}
PDouble = ct.POINTER(ct.c_double)
WorkCounts = (ct.c_uint64 * 5) * 3
WORK_COLUMNS = ("stages", "reconstructions", "wave_faces", "diffusion_faces", "updates")


class Config(ct.Structure):
    _fields_ = [("d", ct.c_size_t), ("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double),
                ("viscosity", ct.c_double), ("speed_bound", ct.c_double)]


class Stats(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("rhs_evaluations", ct.c_size_t), ("time", ct.c_double),
                ("boundary_mass", ct.c_double), ("first_stage_flux", ct.c_double),
                ("second_stage_flux", ct.c_double)]


class Probe(ct.Structure):
    _fields_ = [("parameter_valid", ct.c_int), *((name, ct.c_double) for name in
               ("trace_left", "trace_right", "flux", "minus", "plus", "interface_state")),
                ("gradient", ct.c_double * 3), ("viscous_flux", ct.c_double)]


Observer = ct.CFUNCTYPE(ct.c_int, ct.c_size_t, PDouble, PDouble, ct.POINTER(Stats), ct.c_void_p)


StageObserver = ct.CFUNCTYPE(ct.c_int, ct.c_size_t, ct.c_int, PDouble, ct.c_size_t, ct.c_void_p)
INITIAL, EULER1, EULER2, COMPLETE = range(4)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def field_sha256(field):
    return hashlib.sha256(field.astype("<f8", copy=False).tobytes()).hexdigest()


def pointer(field):
    return field.ctypes.data_as(PDouble)


def config(d, n, background):
    """Frozen schedule for the Cole–Hopf fixtures, checked on stored bits."""
    require(d in (2, 3) and type(n) is int and n >= 1, "Expected d=2 or 3 and a positive integer grid size")
    viscosity = Fraction(1, 64)
    bound = abs(Fraction(str(background))) + Fraction(1, 4)
    final = Fraction(1, 16)
    rate = d * (3 * bound * n + 2 * viscosity * n * n)
    steps = math.ceil(final * rate / Fraction(9, 10))
    result = Config(d, n, steps, float(final / steps), float(viscosity), float(bound))
    actual_rate = d * (3 * Fraction(result.speed_bound) * n + 2 * Fraction(result.viscosity) * n * n)
    require(Fraction(result.dt) * actual_rate <= Fraction(9, 10), "Stored step exceeds the planned CFL")
    return result


def sources():
    files = ["docs/VISCOUS-GRIDS-PRD.md", "benchmarks/lanyon/upstream.json", "tools/generate_viscous_grids.py",
             "tools/generate_burgers_cube.py", "tools/generate_viscous_line.py",
             "solver/viscous_grids.c", "solver/viscous_grids.h", "solver/viscous_grids_cfl.h",
             "solver/viscous_grids_generated.h", "solver/viscous_grids_spatial.inc", "solver/viscous_grids_internal.h"]
    files.extend(str(HERE.relative_to(ROOT) / name) for name in
                 ("adapter.h", "adapter.c", "adapter_2d.c", "adapter_3d.c", "adapter_pin.inc", "adapter_gradient.inc",
                  "clock.c", "native.py"))
    return {name: sha256(ROOT / name) for name in files}


def verified_pins(pin_path=None):
    entry = json.loads(MANIFEST.read_text())[PIN_REPO]
    revision = entry["revision"]
    require(revision == "dd9b081228ea598daa1a097726a84246f94c075d", "Manifest differs from the PRD revision")
    if pin_path is None:
        pin_path = ROOT / ".lake/public-pde" / PIN_REPO / revision / "implementations"
        if not all((pin_path / f"{variant}.c").is_file() for variant in PIN_VARIANTS.values()):
            pin_path = ROOT.parents[1] / "work/public-pde" / PIN_REPO / revision / "implementations"
    paths, evidence = {}, {}
    for provider, variant in PIN_VARIANTS.items():
        pin = (Path(pin_path) / f"{variant}.c").resolve(strict=True)
        pin_bytes = pin.read_bytes()
        actual_blob = hashlib.sha1(b"blob " + str(len(pin_bytes)).encode("ascii") + b"\0" + pin_bytes).hexdigest()
        require(actual_blob == PIN_BLOBS[provider] == entry["variants"][variant]["C"],
                f"Public source does not match the pinned Git blob for {variant}")
        lines = pin_bytes.decode("ascii").splitlines()
        d = int(provider[0])
        flux = [54, 66] if d == 2 else [58, 71, 84]
        diffusion = [153, 167] if d == 2 else [195, 211, 227]
        normal_gradient = [832, 866] if d == 2 else [1211, 1260, 1309]
        gradients = [[832, 834], [863, 866]] if d == 2 else [[1211, 1213, 1216], [1257, 1260, 1262], [1303, 1306, 1309]]
        for axis, (fi, di, gi) in zip("xyz", zip(flux, diffusion, normal_gradient)):
            require(lines[fi - 1].strip() == "flux->flux_f = (0.5 * f * f);" and
                    lines[di - 1].strip() == f"diffusive_flux->diffusive_flux_f = (nu * f_{axis});" and
                    lines[gi - 1].strip() ==
                    f"interface_gradient->interface_f_{axis} = ((f_R{axis} - f_L{axis}) / ({axis}_R{axis} - {axis}_L{axis}));",
                    f"Pinned flux coefficient or centered gradient differs for {variant} {axis}")
        paths[provider] = pin
        evidence[provider] = {"repository": f"lanyonai/{PIN_REPO}", "revision": revision,
                              "path": f"implementations/{variant}.c", "git_blob_sha1": actual_blob,
                              "sha256": hashlib.sha256(pin_bytes).hexdigest(), "convective_flux_lines": flux,
                              "viscous_flux_lines": diffusion, "gradient_lines": gradients}

    return paths, evidence


def build(directory, pin_path=None, cc="clang", *, count=False, normal_only=False):
    directory = Path(directory).resolve(strict=True)
    pins, provenance = verified_pins(pin_path)
    # Compile only the verified snapshots, one distinct C translation unit per pin.
    frozen = {}
    for provider, pin in pins.items():
        frozen[provider] = directory / f"{PIN_VARIANTS[provider]}.c"
        with frozen[provider].open("xb") as target:
            target.write(pin.read_bytes())
    require(verified_pins(directory)[1] == provenance, "Public pins changed while making build snapshots")
    ext = ".dylib" if sys.platform == "darwin" else ".so"
    library = directory / f"viscous-grids{ext}"
    require(not library.exists(), f"Library already exists at {library}")
    fingerprint = sources()
    subprocess.run([sys.executable, "-B", "tools/generate_viscous_grids.py", "--check"], cwd=ROOT, check=True)
    version = subprocess.check_output([cc, "--version"], text=True).strip()
    require("clang version" in version.lower(), "Expected Clang for strict FP and inlining validation")
    inputs = ("solver/viscous_grids.c", *(str(HERE.relative_to(ROOT) / name)
               for name in ("adapter.c", "adapter_2d.c", "adapter_3d.c", "clock.c")))
    flags = FLAGS
    if sys.platform == "darwin":
        flags = (*flags, "-Wl,-install_name,@rpath/viscous-grids.dylib")
    elif sys.platform.startswith("linux"):
        flags = (*flags, "-fuse-ld=lld", "-Wl,-soname,viscous-grids.so")
    if count:
        flags = (*flags, "-DCK_VG_COUNT")
    if normal_only:
        flags = (*flags, "-DCK_VG_NORMAL_ONLY")
    defines = tuple(f'-DCK_VISCOUS_GRIDS_{key.upper()}_PIN="{path}"' for key, path in frozen.items())
    compile_args = [*flags, "-I", "solver", *defines, *inputs, "-lm", "-o", str(library)]
    dry_run = subprocess.run([cc, "-###", *compile_args], cwd=ROOT, check=True, text=True, capture_output=True)
    actions = [shlex.split(line) for line in dry_run.stderr.splitlines() if '"-cc1"' in line]
    unsafe = {"-ffast-math", "-menable-unsafe-fp-math", "-menable-no-infs", "-menable-no-nans",
              "-fno-signed-zeros", "-fapprox-func", "-freciprocal-math", "-funsafe-math-optimizations",
              "-fassociative-math", "-ffinite-math-only", "-ffp-contract=fast", "-ffp-contract=on"}
    require(len(actions) == len(inputs) and all("-ffp-contract=off" in action and not unsafe.intersection(action)
                                               for action in actions),
            "Compile actions changed the expected floating-point options")
    subprocess.run([cc, *compile_args], cwd=ROOT, check=True)
    require(fingerprint == sources(), "A build source changed during compilation")
    require(verified_pins(directory)[1] == provenance, "Public pins changed during compilation")
    return library, {"compiler": version, "target": actions[0][actions[0].index("-triple") + 1],
                     "platform": platform.platform(), "flags": list(flags),
                     "command": [argument.replace(str(directory), "$BUILD") for argument in [cc, *compile_args]],
                     "sources_sha256": fingerprint, "public_pins": provenance, "normal_only": normal_only,
                     "library_sha256": sha256(library)}


def open_library(path):
    lib = ct.CDLL(str(Path(path).resolve(strict=True)))
    for symbol in PROVIDERS.values():
        solve = getattr(lib, symbol)
        solve.argtypes = [ct.POINTER(Config), PDouble, PDouble, ct.POINTER(Stats), Observer, ct.c_void_p]
        solve.restype = ct.c_int
    for symbol in OBSERVED_PROVIDERS.values():
        solve = getattr(lib, symbol)
        solve.argtypes = [ct.POINTER(Config), PDouble, PDouble, ct.POINTER(Stats), StageObserver, ct.c_void_p]
        solve.restype = ct.c_int
    for d in (2, 3):
        for name in PROVIDERS:
            for symbol in (STAGES[d][name], *SWEEPS[d][name]):
                stage = getattr(lib, symbol)
                stage.argtypes = [ct.c_size_t, *([ct.c_double] * 4), *([PDouble] * 7)]
                stage.restype = None
    for symbol in PROBES.values():
        function = getattr(lib, symbol)
        function.argtypes = [ct.c_size_t, ct.c_size_t, ct.c_double, ct.c_size_t,
                             PDouble, ct.c_size_t, ct.POINTER(Probe)]
        function.restype = ct.c_int
    return lib


def probe(lib, provider, d, n, viscosity, axis, field, i):
    require(field.dtype.name == "float64" and field.dtype.isnative and field.flags.c_contiguous
            and field.size == n ** d, "Expected a contiguous native float64 grid")
    result = Probe()
    status = getattr(lib, PROBES[provider])(d, n, viscosity, axis, pointer(field), i, ct.byref(result))
    require(status == 0, "Invalid projection probe")
    values = {name: getattr(result, name) for name, _ in Probe._fields_}
    values["parameter_valid"] = bool(values["parameter_valid"])
    values["gradient"] = tuple(values["gradient"][:d])
    return values


def read_work_counts(lib):
    read = lib.ck_viscous_grids_count_read
    read.argtypes = [ct.POINTER(WorkCounts)]
    read.restype = None
    counts = WorkCounts()
    read(ct.byref(counts))
    return {axis: dict(zip(WORK_COLUMNS, row, strict=True)) for axis, row in zip("xyz", counts, strict=True)}


def reset_work_counts(lib):
    reset = lib.ck_viscous_grids_count_reset
    reset.argtypes = []
    reset.restype = None
    reset()
