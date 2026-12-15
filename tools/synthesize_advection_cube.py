#!/usr/bin/env python3
"""Derive and check the signed 3D advection fluctuations over exact reals.

Read the pinned LF expressions, solve for a signed factor times the trace
jump, and check the corresponding generated C expressions and bindings.
This is a source-level algebra check. Binary64 and compiler checks are separate.
"""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re

from synthesize_burgers_plane import (
    CALLS, INPUTS, ROOT, ZERO, combine, expression, pin_body, pin_expr, require,
)


AXES = ("x", "y", "z")
SIDES = ("minus", "plus")
STEM = "linear_advection_3d"
PIN_REVISION = "71d2724e9d5bee03913a5a0fd151255f0478feed"
PIN_BLOB = "df5d9b5e72769d1a61a92f2f4cf839d5f808f2a6"
PIN_SHA256 = "dfa08ec36cbbecbea0b53e02d4984bdd9a92a968ad4448a6f8db44fe1623c4a3"
FILES = {
    "header": "solver/advection_cube_generated.h",
    "runner": "solver/advection_cube.c",
    "stage": "solver/advection_cube_spatial.inc",
    "adapter": "benchmarks/lanyon/advection_cube/adapter.c",
}
NAMES = {**INPUTS, "speed": ("input", "a")}
MAGNITUDE = (0, 0, 1)
ABS_SPEED = expression("fabs(speed)", NAMES, CALLS)
CANDIDATES = ("0.0", "speed", "fmin(0.0, speed)", "fmax(0.0, speed)", "fabs(speed)")


def laurent(expr, sign, *, allow_division=False):
    """Normalize in (left, right, A) with a = sign*A and A > 0."""
    op, *args = expr
    if op == "constant":
        return combine([(ZERO, args[0])])
    if op == "input":
        power, coefficient = {
            "left": ((1, 0, 0), 1), "state": ((1, 0, 0), 1),
            "right": ((0, 1, 0), 1), "a": (MAGNITUDE, sign),
        }[args[0]]
        return combine([(power, Fraction(coefficient))])
    if op == "/":
        require(allow_division and sign != 0 and args[1] == ABS_SPEED,
                "Division requires the exact public absolute-speed denominator and nonzero speed")
        return {(i, j, k - 1): c for (i, j, k), c in laurent(
            args[0], sign, allow_division=allow_division).items()}
    lhs, *tail = [laurent(arg, sign, allow_division=allow_division) for arg in args]
    if op in ("min", "max", "abs"):
        # Only compare scalar multiples of positive A against one another.
        require(all(set(term) <= {MAGNITUDE} for term in (lhs, *tail)), "Invalid speed clip")
        scalars = [term.get(MAGNITUDE, 0) for term in (lhs, *tail)]
        return combine([(MAGNITUDE, {"min": min, "max": max, "abs": abs}[op](*scalars))])
    rhs, = tail
    if op == "*":
        return combine((tuple(x + y for x, y in zip(p, q)), a * b)
                       for p, a in lhs.items() for q, b in rhs.items())
    require(op in ("+", "-"), f"Unsupported polynomial operator {op}")
    return combine([*lhs.items(), *((p, c if op == "+" else -c) for p, c in rhs.items())])


def divisors(expr):
    op, *args = expr
    if op in ("constant", "input"):
        return []
    return ([args[1]] if op == "/" else []) + [d for term in args for d in divisors(term)]


def public_components(pin, axis):
    lf = f"{STEM}_lax_friedrichs_{axis}"
    names = {f"a{axis}": NAMES["speed"], "f_L": NAMES["left"], "f_R": NAMES["right"]}
    symbols = {}
    for kind, target in (("wave", "wave_family->wave{i}.wave_f"), ("speed", "speed_family->speed{i}")):
        body = pin_body(pin, f"{lf}_{kind}_family")
        require(body.count(f"double a{axis} = P->a{axis};") == 1, f"Changed public {axis} velocity binding")
        if kind == "wave":
            for side in ("L", "R"):
                require(body.count(f"double f_{side} = U_{side}->f;") == 1, f"Changed public {axis} traces")
        for i in (1, 2):
            term = pin_expr(body, target.format(i=i), names)
            if kind == "wave":
                require(divisors(term) == [ABS_SPEED], f"Changed public {axis} division")
            symbols[f"{kind}{i}"] = term
    components = {}
    for side, result in zip(("left", "right"), SIDES):
        body = pin_body(pin, f"{lf}_{side}_fluctuation")
        for family in ("wave", "speed"):
            require(body.count(f"{lf}_{family}_family(C_L, C_R, U_L, U_R, P, &{family}_family);") == 1,
                    f"Changed public {axis} {side} {family} call")
        for i in (1, 2):
            body = body.replace(f"wave_family.wave{i}.wave_f", f"wave{i}")
            body = body.replace(f"speed_family.speed{i}", f"speed{i}")
        components[result] = pin_expr(body, f"{side}_fluctuation->fluctuation_f", symbols)
    flux = pin_body(pin, f"{STEM}_{axis}_flux")
    require(f"double a{axis} = P->a{axis};" in flux and "double f = U->f;" in flux,
            f"Changed public {axis} flux binding")
    components["return"] = pin_expr(flux, "flux->flux_f", {**names, "f": NAMES["state"]})
    for side in ("left", "right"):
        body = pin_body(pin, f"{STEM}_minmod_{axis}_{side}_reconstruction")
        aliases = {"f_L": "previous", "f": "center", "f_R": "next"}
        for name, state in zip(aliases, ("U_L", "U", "U_R")):
            require(f"double {name} = {state}->f;" in body, f"Changed public {axis} reconstruction binding")
        components[side] = pin_expr(body, f"{side}_reconstruction->reconstruction_f",
                                    {name: NAMES[value] for name, value in aliases.items()})
    return components


def generated_components(header):
    prefix = "#ifndef CK_ADVECTION_CUBE_GENERATED_H\n#define CK_ADVECTION_CUBE_GENERATED_H\n\n#include <math.h>"
    text = re.sub(r"\A/\* [^*\n]* \*/\s*", "", header, count=1).strip()
    require(text.startswith(prefix) and text.endswith("#endif"), "Changed generated header structure")
    text = text[len(prefix):-len("#endif")].strip()
    for index, axis in enumerate(AXES):
        components = {}
        for kind, result_type, inputs, outputs in (
            ("reconstruct", "void", ("previous", "center", "next"), ("left", "right")),
            ("flux", "double", ("state",), ("return",)),
            ("waves", "void", ("left", "right"), SIDES),
        ):
            parameters = ["const double velocity[3]", *(f"double {name}" for name in inputs)]
            parameters.extend(f"double *{name}" for name in outputs if name != "return")
            signature = re.escape(f"static inline {result_type} ck_ac_generated_{axis}_{kind}({', '.join(parameters)})")
            match = re.match(signature.replace(r"\ ", r"\s+") + r"\s*\{([^{}]*)\}", text)
            require(match is not None, f"Missing generated {axis} {kind} function")
            text = text[match.end():].strip()
            scope = {name: NAMES[name] for name in inputs}
            statements = match[1].strip().split(";")
            require(not statements.pop().strip(), f"Missing semicolon in {axis} {kind}")
            if kind == "reconstruct":
                require(statements and statements.pop(0).strip() == "(void)velocity",
                        f"Changed generated {axis} reconstruction argument")
            else:
                scope["directional_velocity"] = NAMES["speed"]
            for statement in statements:
                require(not any(token in statement for token in ("++", "--", "//", "/*", "*/")),
                        f"Unsupported token in generated {axis} {kind} statement")
                statement = statement.strip().replace(f"velocity[{index}]", "directional_velocity")
                binding = re.fullmatch(r"const double (\w+)\s*=\s*(.+)", statement, re.S)
                if binding:
                    name, rhs = binding.groups()
                    require(name not in scope and name not in outputs, f"Duplicate definition: {name}")
                    scope[name] = expression(rhs, scope, CALLS)
                    continue
                output = re.fullmatch(r"(?:\*(\w+)\s*=|\b(return)\b)\s*(.+)", statement, re.S)
                require(output is not None, f"Unsupported generated {axis} {kind} statement")
                name = output[1] or output[2]
                require(name in outputs and name not in components, f"Unexpected generated {axis} output {name}")
                components[name] = expression(output[3], scope, CALLS)
            require(all(name in components for name in outputs), f"Missing output in generated {axis} {kind}")
        yield axis, components
    require(not text, "Extra generated header content")


def check_bindings(runner, stage, adapter):
    def stage_bindings(source, provider, waves):
        name = f"ck_advection_cube_{provider}_stage"
        block = re.search(rf'(?m)^#define AC_STAGE {name}\n(.*?)^#include "advection_cube_spatial.inc"$',
                          source, re.S)
        require(block is not None, f"Missing {provider} stage")
        prefix = provider if provider == "generated" else "public"
        patterns = [f"#define AC_{axis.upper()}_{kind.upper()} ck_ac_{prefix}_{axis}_{output}"
                    for axis in AXES
                    for kind, output in (("reconstruct", "reconstruct"), ("waves", waves), ("flux", "flux"))]
        patterns += [f"#define AC_{axis.upper()}_SWEEP ck_advection_cube_{provider}_{axis}_sweep"
                     for axis in AXES]
        require(sorted(block[1].strip().splitlines()) == sorted(patterns)
                and re.search(rf"return ck_advection_cube_run\([^;]+,\s*{name}\);", source),
                f"Changed {provider} stage binding")
    require('#include "advection_cube_generated.h"' in runner, "Missing generated header binding")
    stage_bindings(runner, "generated", "waves")
    stage_bindings(adapter, "public_guarded", "guarded")
    stage_bindings(adapter, "public_raw", "raw")
    for axis in AXES:
        for kind in ("RECONSTRUCT", "WAVES", "FLUX"):
            require(re.search(rf"\bAC_{axis.upper()}_{kind}\(", stage), f"Missing {axis} {kind} stage call")
    flat = re.sub(r"\s|\\\n", "", adapter)
    guard = ("staticinlinevoidck_ac_public_##axis##_guarded(constdoublevelocity[3],doubleleft,doubleright,"
             "double*minus,double*plus){if(velocity[index]==0.0){*minus=0.0;*plus=0.0;}"
             "else{ck_ac_public_##axis##_raw(velocity,left,right,minus,plus);}}")
    require(flat.count(guard) == 1, "Changed public zero-speed guard")
    for index, axis in enumerate(AXES):
        require(flat.count(f"AC_PINNED_AXIS({axis},{index})") == 1
                and f".a{axis}=velocity[{index}]" in flat, f"Changed public {axis} runtime velocity binding")
    for side, name in (("left", "m"), ("right", "p")):
        require(f"{STEM}_lax_friedrichs_##axis##_{side}_fluctuation(&origin,&origin,&l,&r,&para,&{name});" in flat,
                f"Changed public {side} fluctuation binding")
    require("#includeCK_ADVECTION_CUBE_PIN" in flat
            and "*minus=m.fluctuation_f;*plus=p.fluctuation_f;" in flat, "Changed public output binding")


def polynomial_terms(poly):
    return [[list(powers), str(coefficient)] for powers, coefficient in sorted(poly.items())]


def check(header, pin, runner, stage, adapter):
    check_bindings(runner, stage, adapter)
    result = {}
    for axis, generated in generated_components(header):
        public = public_components(pin, axis)
        for side in ("left", "right"):
            require(generated[side] == public[side], f"Changed generated {axis} {side} reconstruction")
        for sign in (-1, 0, 1):
            require(laurent(generated["return"], sign) == laurent(public["return"], sign),
                    f"Changed generated {axis} flux")
        outputs = {}
        for side in SIDES:
            target = {sign: laurent(public[side], sign, allow_division=True) for sign in (-1, 1)}
            selected = []
            for factor in CANDIDATES:
                term = expression(f"{factor} * (right - left)", NAMES, CALLS)
                if all(laurent(term, sign) == target[sign] for sign in target):
                    selected.append((factor, term))
            require(len(selected) == 1, f"No unique signed factor for public {axis} {side}")
            factor, term = selected[0]
            require(all(laurent(generated[side], sign) == target[sign] for sign in target),
                    f"Generated {axis} {side} differs on a nonzero-speed branch")
            require(laurent(term, 0) == laurent(generated[side], 0) == {},
                    f"Nonzero generated {axis} {side} at zero speed")
            outputs[side] = {"factor": factor, "expression": f"{factor} * (right - left)", "zero_speed": "0",
                             "negative_speed": polynomial_terms(target[-1]),
                             "positive_speed": polynomial_terms(target[1])}
        result[axis] = {"reconstruction_and_flux_checked": True, "fluctuations": outputs}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pin", type=Path, required=True, help="Local copy of the pinned public C file")
    parser.add_argument("--output", type=Path, help="Write JSON evidence here instead of stdout")
    args = parser.parse_args()
    try:
        pin = args.pin.read_bytes()
        require(hashlib.sha256(pin).hexdigest() == PIN_SHA256, "Wrong pinned public C file")
        inputs = {key: (ROOT / path).read_bytes() for key, path in FILES.items()}
        results = check(pin=pin.decode(), **{key: data.decode() for key, data in inputs.items()})
        evidence = {
            "scope": "R30 exact real component expressions and source bindings",
            "nonzero_speed_domain": "a = ±A, A > 0",
            "zero_speed_domain": "a = 0, pinned denominator zero, public adapter returns zeros",
            "polynomial_variable_order": ["left", "right", "A"],
            "candidates": list(CANDIDATES),
            "pin_revision": PIN_REVISION,
            "pin_blob": PIN_BLOB,
            "pin_sha256": PIN_SHA256,
            "source_sha256": {FILES[key]: hashlib.sha256(data).hexdigest() for key, data in inputs.items()},
            "directions": results,
        }
        output = json.dumps(evidence, indent=2, sort_keys=True) + "\n"
        if args.output:
            args.output.write_text(output)
        else:
            print(output, end="")
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
