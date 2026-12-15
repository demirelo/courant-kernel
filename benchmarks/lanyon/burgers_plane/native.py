"""Shared build, source checks and ctypes interface for planar Burgers."""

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

from fixtures import T_CFL


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MANIFEST = HERE.parent / "upstream.json"
PIN_REPO = "BurgersEquation"
PIN_VARIANT = "inviscid_burgers_2d"
FLAGS = ("-std=c11", "-O3", "-flto", "-fPIC", "-shared",
         "-fno-fast-math", "-ffp-contract=off", "-fno-math-errno")
PROVIDERS = {"generated": "ck_burgers_plane_solve",
             "guarded": "ck_burgers_plane_public_guarded_solve",
             "raw": "ck_burgers_plane_public_raw_solve"}
PDouble = ct.POINTER(ct.c_double)


class Config(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double), ("speed_bound", ct.c_double),
                ("periodic_x", ct.c_int), ("periodic_y", ct.c_int)]


class Stats(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("rhs_evaluations", ct.c_size_t), ("time", ct.c_double),
                ("boundary_mass", ct.c_double), ("first_stage_flux", ct.c_double),
                ("second_stage_flux", ct.c_double)]


class LineConfig(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double), ("speed_bound", ct.c_double),
                ("final_time", ct.c_double), ("cfl", ct.c_double), ("periodic", ct.c_int)]


class LineInfo(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("dx", ct.c_double), ("dt", ct.c_double)]


Observer = ct.CFUNCTYPE(ct.c_int, ct.c_size_t, PDouble, PDouble, ct.POINTER(Stats), ct.c_void_p)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def field_sha256(field):
    return hashlib.sha256(field.astype("<f8", copy=False).tobytes()).hexdigest()


def pointer(field):
    return field.ctypes.data_as(PDouble)


def config(n, time_text, periodic=(True, True)):
    steps = max(1, math.ceil(2 * n * Fraction(str(time_text)) / Fraction(T_CFL)))
    return Config(n, steps, float(time_text) / steps, 1.0, *periodic)


def sources():
    files = ["docs/BURGERS-PLANE-PRD.md", "benchmarks/lanyon/upstream.json", "tools/generate_burgers_plane.py",
             "solver/burgers_plane.c", "solver/burgers_plane.h", "solver/burgers_plane_generated.h",
             "solver/burgers_plane_spatial.inc", "solver/burgers_plane_internal.h",
             "solver/burgers.c", "solver/burgers.h", "solver/burgers_internal.h", "solver/burgers_spatial.h"]
    files.extend(str(HERE.relative_to(ROOT) / name) for name in
                 ("adapter.c", "adapter.h", "native.py", "fixtures.py", "reference.py", "audit.py", "verify.py"))
    return {name: sha256(ROOT / name) for name in files}


def verified_pin(pin_path=None):
    entry = json.loads(MANIFEST.read_text())[PIN_REPO]
    revision = entry["revision"]
    blob = entry["variants"][PIN_VARIANT]["C"]
    if pin_path is None:
        pin_path = ROOT / ".lake/public-pde" / PIN_REPO / revision / f"implementations/{PIN_VARIANT}.c"
    pin = Path(pin_path).resolve(strict=True)
    pin_bytes = pin.read_bytes()
    actual_blob = hashlib.sha1(b"blob " + str(len(pin_bytes)).encode("ascii") + b"\0" + pin_bytes).hexdigest()
    require(actual_blob == blob, f"Public source does not match the pinned Git blob {blob}")
    return pin, {"repository": f"lanyonai/{PIN_REPO}", "revision": revision,
                 "path": f"implementations/{PIN_VARIANT}.c", "git_blob_sha1": actual_blob,
                 "sha256": hashlib.sha256(pin_bytes).hexdigest()}


def build(directory, pin_path=None, cc="clang"):
    directory = Path(directory).resolve(strict=True)
    pin, provenance = verified_pin(pin_path)
    # Store the verified bytes in the build directory so an unrelated cache edit
    # between verification and compilation cannot change the included source.
    frozen_pin = directory / f"{PIN_VARIANT}.c"
    with frozen_pin.open("xb") as target:
        target.write(pin.read_bytes())
    verified_pin(frozen_pin)
    ext = ".dylib" if sys.platform == "darwin" else ".so"
    library = directory / f"burgers-plane{ext}"
    require(not library.exists(), f"Library already exists at {library}")
    fingerprint = sources()
    subprocess.run([sys.executable, "tools/generate_burgers_plane.py", "--check"], cwd=ROOT, check=True)
    version = subprocess.check_output([cc, "--version"], text=True).strip()
    require("clang version" in version.lower(), "Expected Clang for strict FP and inlining validation")
    inputs = ("solver/burgers_plane.c", str(HERE.relative_to(ROOT) / "adapter.c"), "solver/burgers.c")
    if sys.platform == "darwin":
        flags = (*FLAGS, "-Wl,-install_name,@rpath/burgers-plane.dylib")
    elif sys.platform.startswith("linux"):
        flags = (*FLAGS, "-fuse-ld=lld", "-Wl,-soname,burgers-plane.so")
    else:
        flags = FLAGS
    compile_args = [*flags, "-I", "solver", f'-DCK_BURGERS_PLANE_PIN="{frozen_pin}"', *inputs,
                    "-lm", "-o", str(library)]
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
    require(verified_pin(frozen_pin)[1] == provenance, "Public pin changed during compilation")
    return library, {"compiler": version, "target": actions[0][actions[0].index("-triple") + 1],
                     "platform": platform.platform(), "flags": list(flags),
                     "command": [argument.replace(str(directory), "$BUILD") for argument in [cc, *compile_args]],
                     "sources_sha256": fingerprint, "public_pin": provenance, "library_sha256": sha256(library)}


def open_library(path):
    lib = ct.CDLL(str(Path(path).resolve(strict=True)))
    for symbol in PROVIDERS.values():
        solve = getattr(lib, symbol)
        solve.argtypes = [ct.POINTER(Config), PDouble, PDouble, ct.POINTER(Stats), Observer, ct.c_void_p]
        solve.restype = ct.c_int
    lib.ck_burgers_plane_public_fluctuations.argtypes = [ct.c_int, ct.c_int, ct.c_double, ct.c_double, PDouble, PDouble]
    lib.ck_burgers_plane_public_fluctuations.restype = None
    lib.ck_burgers_plan_create.argtypes = [ct.POINTER(LineConfig), ct.POINTER(ct.c_void_p)]
    lib.ck_burgers_plan_create.restype = ct.c_int
    lib.ck_burgers_plan_info.argtypes = [ct.c_void_p]
    lib.ck_burgers_plan_info.restype = LineInfo
    lib.ck_burgers_solve.argtypes = [ct.c_void_p, PDouble, PDouble]
    lib.ck_burgers_solve.restype = ct.c_int
    lib.ck_burgers_plan_destroy.argtypes = [ct.c_void_p]
    lib.ck_burgers_plan_destroy.restype = None
    return lib
