"""Shared build, source checks and ctypes interface for periodic viscous Burgers."""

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
PIN_VARIANTS = {"iso": "viscous_burgers_isotropic_1d", "full": "viscous_burgers_full_1d"}
PIN_BLOBS = {"iso": "c56d3da4f73da6458ae12b4ccdf2a89c0235f808",
             "full": "302d7cf8b26da7784f3816aa4128be20bd036a3f"}
FLAGS = ("-std=c11", "-O3", "-flto", "-fPIC", "-shared",
         "-fno-fast-math", "-ffp-contract=off", "-fno-math-errno")
PROVIDERS = {name: f"ck_viscous_line_{name}_solve" for name in ("iso_raw", "full_raw", "iso_guarded", "full_guarded")}
PROVIDERS = {"generated": "ck_viscous_line_solve", **PROVIDERS}
OBSERVED_PROVIDERS = {name: symbol + "_observed" for name, symbol in PROVIDERS.items()}
STAGES = {name: f"ck_viscous_line_{name}_stage" for name in PROVIDERS}
PROBES = {name: f"ck_viscous_line_{name}_probe" for name in PROVIDERS}
PDouble = ct.POINTER(ct.c_double)
WorkCounts = ct.c_uint64 * 5
WORK_COLUMNS = ("stages", "reconstructions", "wave_faces", "diffusion_faces", "updates")


class Config(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double),
                ("viscosity", ct.c_double), ("speed_bound", ct.c_double)]


class Stats(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("rhs_evaluations", ct.c_size_t), ("time", ct.c_double),
                ("boundary_mass", ct.c_double), ("first_stage_flux", ct.c_double),
                ("second_stage_flux", ct.c_double)]


class Probe(ct.Structure):
    _fields_ = [("parameter_valid", ct.c_int), *((name, ct.c_double) for name in
               ("trace_left", "trace_right", "flux", "minus", "plus", "interface_state", "gradient", "viscous_flux"))]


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


def config(n, background):
    """Frozen schedule for the Cole–Hopf fixtures, checked on stored bits."""
    require(type(n) is int and n >= 1, "Expected a positive integer grid size")
    viscosity = Fraction(1, 64)
    bound = abs(Fraction(str(background))) + Fraction(1, 4)
    final = Fraction(1, 4)
    rate = 3 * bound * n + 2 * viscosity * n * n
    steps = math.ceil(final * rate / Fraction(9, 10))
    result = Config(n, steps, float(final / steps), float(viscosity), float(bound))
    actual_rate = 3 * Fraction(result.speed_bound) * n + 2 * Fraction(result.viscosity) * n * n
    require(Fraction(result.dt) * actual_rate <= Fraction(9, 10), "Stored step exceeds the planned CFL")
    return result


def sources():
    files = ["docs/VISCOUS-LINE-PRD.md", "benchmarks/lanyon/upstream.json", "tools/generate_viscous_line.py",
             "solver/viscous_line.c", "solver/viscous_line.h", "solver/viscous_line_cfl.h",
             "solver/viscous_line_generated.h", "solver/viscous_line_spatial.inc", "solver/viscous_line_internal.h"]
    files.extend(str(HERE.relative_to(ROOT) / name) for name in
                 ("adapter.h", "adapter_iso.c", "adapter_full.c", "adapter_pin.inc", "clock.c", "native.py"))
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
        viscosity = "nu" if provider == "iso" else "nu_xx"
        require(lines[114].strip() == f"diffusive_flux->diffusive_flux_f = ({viscosity} * f_x);"
                and lines[492].strip() == "interface_gradient->interface_f_x = ((f_Rx - f_Lx) / (x_Rx - x_Lx));",
                f"Viscous flux coefficient or centered gradient differs for {variant}")
        paths[provider] = pin
        evidence[provider] = {"repository": f"lanyonai/{PIN_REPO}", "revision": revision,
                              "path": f"implementations/{variant}.c", "git_blob_sha1": actual_blob,
                              "sha256": hashlib.sha256(pin_bytes).hexdigest(),
                              "flux_line": 115, "gradient_line": 493}
    return paths, evidence


def build(directory, pin_path=None, cc="clang", *, count=False):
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
    library = directory / f"viscous-line{ext}"
    require(not library.exists(), f"Library already exists at {library}")
    fingerprint = sources()
    subprocess.run([sys.executable, "-B", "tools/generate_viscous_line.py", "--check"], cwd=ROOT, check=True)
    version = subprocess.check_output([cc, "--version"], text=True).strip()
    require("clang version" in version.lower(), "Expected Clang for strict FP and inlining validation")
    inputs = ("solver/viscous_line.c", *(str(HERE.relative_to(ROOT) / name)
               for name in ("adapter_iso.c", "adapter_full.c", "clock.c")))
    flags = FLAGS
    if sys.platform == "darwin":
        flags = (*flags, "-Wl,-install_name,@rpath/viscous-line.dylib")
    elif sys.platform.startswith("linux"):
        flags = (*flags, "-fuse-ld=lld", "-Wl,-soname,viscous-line.so")
    if count:
        flags = (*flags, "-DCK_VL_COUNT")
    defines = tuple(f'-DCK_VISCOUS_LINE_{key.upper()}_PIN="{path}"' for key, path in frozen.items())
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
                     "sources_sha256": fingerprint, "public_pins": provenance, "library_sha256": sha256(library)}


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
    for symbol in STAGES.values():
        stage = getattr(lib, symbol)
        stage.argtypes = [ct.c_size_t, *([ct.c_double] * 4), *([PDouble] * 7)]
        stage.restype = None
    for symbol in PROBES.values():
        function = getattr(lib, symbol)
        function.argtypes = [*([ct.c_double] * 8), ct.POINTER(Probe)]
        function.restype = None
    return lib


def probe(lib, provider, viscosity, x_left, x_right, previous, center, next, left, right):
    result = Probe()
    getattr(lib, PROBES[provider])(viscosity, x_left, x_right, previous, center, next, left, right, ct.byref(result))
    return {name: (bool(value) if name == "parameter_valid" else value)
            for name, _ in Probe._fields_ for value in (getattr(result, name),)}


def read_work_counts(lib):
    read = lib.ck_viscous_line_count_read
    read.argtypes = [ct.POINTER(WorkCounts)]
    read.restype = None
    counts = WorkCounts()
    read(ct.byref(counts))
    return dict(zip(WORK_COLUMNS, counts, strict=True))


def reset_work_counts(lib):
    reset = lib.ck_viscous_line_count_reset
    reset.argtypes = []
    reset.restype = None
    reset()
