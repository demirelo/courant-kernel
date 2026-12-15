"""Compile untouched C pin bytes, with a field-name-based adapter."""
import ctypes
import hashlib
from pathlib import Path
import platform
import shlex
import subprocess

from subset import check_expansion

FLAGS = ("-std=c11", "-O2", "-fno-fast-math", "-ffp-contract=off", "-fPIC")
ADAPTER_HEADERS = ("float.h", "fenv.h")
DOUBLE_PTR = ctypes.POINTER(ctypes.c_double)


class CompilerError(RuntimeError):
    """A compiler or linked adapter failed."""


def adapter(model):
    prefix = model.prefix
    lines = [
        '#include "pin.c"',
        *(f"#include <{header}>" for header in ADAPTER_HEADERS),
        "#ifdef __FAST_MATH__",
        '#error "fast math is unsupported"',
        "#endif",
        '_Static_assert(sizeof(double) == 8 && FLT_RADIX == 2 && DBL_MANT_DIG == 53',
        '    && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,',
        '    "the audit requires binary64 double expressions");',
        "int ck_audit_flux(int axis, const double *coordinates, const double *parameters,",
        "                  const double *state, double *out) {",
        "  if (fegetround() != FE_TONEAREST) return 4;",
    ]
    for role in ("coordinates", "parameters", "state"):
        fields = model.fields[role]
        if fields:
            lines.append(f"  const {prefix}_{role} {role}_value = {{")
            lines.extend(f"    .{name} = {role}[{i}]," for i, name in enumerate(fields))
            lines.append("  };")
        else:
            # A few pins use an empty parameter struct and no parameter reads.
            lines.append(f"  {prefix}_{role} {role}_value;")
    lines.extend([
        f"  int status = !{prefix}_state_valid(&state_value);",
        f"  status |= !{prefix}_parameters_valid(&parameters_value) << 1;",
        "  if (status) return status;",
        f"  {prefix}_flux flux = {{",
        *(f"    .{name} = NAN," for name in model.fields["flux"]),
        "  };",
        "  switch (axis) {",
    ])
    for i, axis in enumerate(model.axes):
        lines.extend([
            f"    case {i}:",
            f"      {prefix}_{axis}_flux(&coordinates_value, &parameters_value, &state_value, &flux);",
            "      break;",
        ])
    lines.extend(["    default: return 8;", "  }"])
    lines.extend(f"  out[{i}] = flux.{name};" for i, name in enumerate(model.fields["flux"]))
    lines.extend(["  return 0;", "}", ""])
    return "\n".join(lines)


class Compiler:
    def __init__(self, cc, scratch):
        self.cc = cc
        self.scratch = scratch
        self.link_flags = ("-dynamiclib",) if platform.system() == "Darwin" else ("-shared",)
        self.headers = {}
        self.provenance = {
            "compiler": self.run("--version").splitlines(),
            "target": self.run("-dumpmachine").strip(),
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "preprocess_and_compile_flags": list(FLAGS),
            "link_flags": list(self.link_flags + ("-lm",)),
            "binary64": {
                "rounding": "FE_TONEAREST",
                "sizeof_double": 8,
                "radix": 2,
                "mantissa_bits": 53,
                "min_exponent": -1021,
                "max_exponent": 1024,
                "float_eval_method": 0,
                "contraction": "off",
                "fast_math": False,
            },
            "include_sets": [],
        }

    def run(self, *args, directory=None):
        try:
            proc = subprocess.run([self.cc, *args], cwd=directory or self.scratch, check=False,
                                  stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise CompilerError(str(exc)) from exc
        if proc.returncode:
            raise CompilerError((proc.stderr or proc.stdout).strip().replace(str(self.scratch), "<build>"))
        return proc.stdout

    def register_headers(self, includes, directory):
        group = includes + ADAPTER_HEADERS
        if group not in self.headers:
            dependencies = self.run(*FLAGS, "-M", "-MT", "audit", "adapter.c", directory=directory)
            paths = shlex.split(dependencies.split(":", 1)[1].replace("\\\n", " "))
            headers = []
            for name in sorted(set(paths) - {"adapter.c", "pin.c"}):
                path = directory / name
                if path.resolve().parent == directory:
                    continue
                headers.append({"path": name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
            macros = self.run(*FLAGS, "-dM", "-E", "adapter.c", directory=directory)
            macros = "\n".join(sorted(macros.splitlines())) + "\n"
            self.headers[group] = {
                "direct_includes": list(group),
                "header_dependencies": headers,
                "macro_count": len(macros.splitlines()),
                "macro_sha256": hashlib.sha256(macros.encode()).hexdigest(),
            }
            self.provenance["include_sets"].append(self.headers[group])

    def compile(self, model, data, source, includes, name):
        """The caller checks the blob hash before passing source bytes."""
        directory = self.scratch / name
        directory.mkdir()
        (directory / "pin.c").write_bytes(data)
        (directory / "adapter.c").write_text(adapter(model))
        self.register_headers(includes, directory)
        expanded = self.run(*FLAGS, "-E", "-P", "adapter.c", directory=directory)
        check_expansion(source, expanded, model)
        # Compile the very translation unit whose audited tokens we checked.
        (directory / "adapter.i").write_text(expanded)
        library = directory / "flux.so"
        self.run(*FLAGS, *self.link_flags, "adapter.i", "-lm", "-o", library.name, directory=directory)
        try:
            call = ctypes.CDLL(str(library)).ck_audit_flux
        except (OSError, AttributeError) as exc:
            raise CompilerError(str(exc).replace(str(self.scratch), "<build>")) from exc
        call.argtypes = [ctypes.c_int, DOUBLE_PTR, DOUBLE_PTR, DOUBLE_PTR, DOUBLE_PTR]
        call.restype = ctypes.c_int
        return call


def native_flux(call, model, axis, inputs):
    arrays = []
    for role in ("coordinates", "parameters", "state"):
        fields = model.fields[role]
        arrays.append((ctypes.c_double * len(fields))(*(inputs[name] for name in fields)))
    fields = model.fields["flux"]
    output = (ctypes.c_double * len(fields))()
    status = call(model.axes.index(axis), *arrays, output)
    return status, dict(zip(fields, output, strict=True))
