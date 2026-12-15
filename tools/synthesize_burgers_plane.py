#!/usr/bin/env python3
"""Derive the R26 division-free LF fluctuations and check the active C expressions.

The checker interprets real arithmetic, with rational constants and an exact
Laurent polynomial in the two traces and their positive maximum absolute value.
It checks the zero branch separately. It does not verify compiler behavior,
binary64 equivalence, or a translation from Lean to C.
"""

import argparse
import ast
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
PIN_SHA256 = "ba143f5fd4704fecf2c09ac847bf802767c0adc72f1ad432b82e5fcc1f3531ce"
AXES = ("x", "y")
HEADER = "solver/burgers_plane_generated.h"
RUNNER = "solver/burgers_plane.c"
STAGE = "solver/burgers_plane_spatial.inc"
ADAPTER = "benchmarks/lanyon/burgers_plane/adapter.c"
INPUTS = {name: ("input", name) for name in ("previous", "center", "next", "left", "right", "state")}
BINOPS = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/"}
ZERO = (0, 0, 0)


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def expression(text, names, calls):
    """Read the shared C/Python expression subset, rejecting other syntax."""
    text = re.sub(r"\s+", " ", text.strip())
    require(re.fullmatch(r"[a-zA-Z_0-9. ,()+*/-]+", text) is not None, f"Invalid expression {text!r}")

    def walk(node):
        if isinstance(node, ast.Name) and node.id in names:
            return names[node.id]
        if isinstance(node, ast.Constant):
            token = ast.get_source_segment(text, node)
            if re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", token):
                return ("constant", Fraction(token))
        if isinstance(node, ast.BinOp) and type(node.op) in BINOPS:
            return (BINOPS[type(node.op)], walk(node.left), walk(node.right))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return ("-", ("constant", Fraction(0)), walk(node.operand))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
            if node.func.id in calls:
                return calls[node.func.id](*(walk(arg) for arg in node.args))
        raise ValueError(f"Unsupported expression {text!r}")

    try:
        return walk(ast.parse(text, mode="eval").body)
    except (SyntaxError, TypeError) as error:
        raise ValueError(f"Invalid expression {text!r}") from error


CALLS = {"fmin": lambda a, b: ("min", a, b), "fmax": lambda a, b: ("max", a, b),
         "fabs": lambda a: ("abs", a)}
SPEED = expression("fmax(fabs(left), fabs(right))", INPUTS, CALLS)


def read_header(text):
    """Read every function and statement in the generated header."""
    functions = re.sub(r"\A/\* [^*\n]* \*/\s*", "", text, count=1).strip()
    prefix = "#ifndef CK_BURGERS_PLANE_GENERATED_H\n#define CK_BURGERS_PLANE_GENERATED_H\n\n#include <math.h>"
    require(functions.startswith(prefix) and functions.endswith("#endif"), "Generated header structure changed")
    functions = functions[len(prefix):-len("#endif")].strip()
    result = {}
    for axis in AXES:
        stem = f"ck_bp_generated_{axis}"
        names = {}
        for kind, return_type, inputs, outputs in (
            ("reconstruct", "void", ("previous", "center", "next"), ("left", "right")),
            ("flux", "double", ("state",), ("return",)),
            ("waves", "void", ("left", "right"), ("minus", "plus")),
        ):
            signature = [f"double {name}" for name in inputs]
            signature.extend(f"double *{name}" for name in outputs if name != "return")
            pattern = re.escape(f"static inline {return_type} {stem}_{kind}({', '.join(signature)})")
            match = re.match(pattern.replace(r"\ ", r"\s+") + r"\s*\{([^{}]*)\}", functions)
            require(match is not None, f"Missing generated {axis} {kind} function")
            functions = functions[match.end():].strip()
            scope = {name: INPUTS[name] for name in inputs}
            calls = dict(CALLS)
            if kind == "waves":
                flux = names["return"]

                def apply_flux(state):
                    return substitute(flux, {INPUTS["state"]: state})

                calls[f"{stem}_flux"] = apply_flux
            statements = match[1].strip().split(";")
            require(not statements.pop().strip(), f"Missing final semicolon in {axis} {kind}")
            for statement in statements:
                binding = re.fullmatch(r"const double (\w+)\s*=\s*(.+)", statement.strip(), re.S)
                if binding:
                    name, rhs = binding.groups()
                    require(name not in scope and name not in outputs, f"Duplicate definition of {name}")
                    scope[name] = expression(rhs, scope, calls)
                else:
                    output = re.fullmatch(r"(?:\*(\w+)\s*=|\b(return)\b)\s*(.+)", statement.strip(), re.S)
                    require(output is not None, f"Unsupported statement in {axis} {kind}")
                    name = output[1] or output[2]
                    require(name in outputs and name not in names, f"Unexpected output {name}")
                    names[name] = expression(output[3], scope, calls)
            require(all(name in names for name in outputs), f"Missing output in {axis} {kind}")
        result[axis] = names
    require(not functions, "Extra statements in generated header")
    return result


def substitute(expr, replacements):
    if expr in replacements:
        return replacements[expr]
    if expr[0] in ("input", "constant"):
        return expr
    return (expr[0], *(substitute(term, replacements) for term in expr[1:]))


def combine(terms):
    result = {}
    for power, coefficient in terms:
        result[power] = result.get(power, 0) + coefficient
    return {power: coefficient for power, coefficient in result.items() if coefficient}


def laurent(expr, *, public=False):
    """Interpret A=max(abs(left),abs(right)) as an indeterminate on A>0."""
    if expr == SPEED:
        return {(0, 0, 1): Fraction(1)}
    op, *args = expr
    if op == "constant":
        return combine([(ZERO, args[0])])
    if expr == INPUTS["left"] or expr == INPUTS["state"]:
        return {(1, 0, 0): Fraction(1)}
    if expr == INPUTS["right"]:
        return {(0, 1, 0): Fraction(1)}
    require(op in "+-*/", f"Unsupported polynomial term or changed speed {expr!r}")
    left = laurent(args[0], public=public)
    if op == "/":
        require(public and args[1] == SPEED, "Division is only allowed by positive A in the public formula")
        return {(i, j, k - 1): coefficient for (i, j, k), coefficient in left.items()}
    right = laurent(args[1], public=public)
    if op == "*":
        return combine((tuple(i + j for i, j in zip(p, q)), a * b)
                       for p, a in left.items() for q, b in right.items())
    sign = 1 if op == "+" else -1
    return combine([*left.items(), *((p, sign * b) for p, b in right.items())])


def rational_value(expr, values):
    op, *args = expr
    if op == "constant":
        return args[0]
    if op == "input":
        return values[args[0]]
    return {"abs": abs, "max": max, "min": min, "+": Fraction.__add__, "-": Fraction.__sub__,
            "*": Fraction.__mul__}[op](*(rational_value(term, values) for term in args))


def pin_body(pin, name):
    match = re.search(rf"static inline void\s+{name}\([^{{;]*\)\s*\{{([^{{}}]*)\}}", pin)
    require(match is not None, f"Missing public component {name}")
    return match[1]


def pin_expr(body, target, names, calls=CALLS):
    rhs = re.findall(rf"\b{re.escape(target)}\s*=\s*([^;]+);", body)
    require(len(rhs) == 1, f"Missing or repeated public assignment {target}")
    return expression(rhs[0], names, calls)


def public_components(pin, axis):
    """Read public speed, waves, clipping and reconstruction for one axis."""
    stem = "inviscid_burgers_2d"
    lf = f"{stem}_lax_friedrichs_{axis}"
    names = {"f_L": INPUTS["left"], "f_R": INPUTS["right"]}
    body = pin_body(pin, f"{lf}_speed_family")
    speed1, speed2 = (pin_expr(body, f"speed_family->speed{i}", names) for i in (1, 2))
    neg_speed = expression("-fmax(fabs(left), fabs(right))", INPUTS, CALLS)
    require((speed1, speed2) == (neg_speed, SPEED), f"Unexpected public {axis} signed speeds")
    body = pin_body(pin, f"{lf}_wave_family")
    wave1, wave2 = (pin_expr(body, f"wave_family->wave{i}.wave_f", names) for i in (1, 2))
    # On A>0, clipping -A and A against zero selects exactly one speed.
    # Check the clipping expression in the pin before applying that sign law.
    for side, clamp in (("left", "fmin"), ("right", "fmax")):
        body = pin_body(pin, f"{lf}_{side}_fluctuation")
        for family in ("wave", "speed"):
            require(f"{lf}_{family}_family(C_L, C_R, U_L, U_R, P, &{family}_family);" in body,
                    f"Unexpected public {axis} {side} {family} call")
        symbols = {f"{kind}{i}": ("input", f"{kind}{i}") for kind in ("wave", "speed") for i in (1, 2)}
        for i in (1, 2):
            body = body.replace(f"wave_family.wave{i}.wave_f", f"wave{i}")
            body = body.replace(f"speed_family.speed{i}", f"speed{i}")
        expected = expression(f"wave1 * {clamp}(speed1, 0.0) + wave2 * {clamp}(speed2, 0.0)", symbols, CALLS)
        require(pin_expr(body, f"{side}_fluctuation->fluctuation_f", symbols) == expected,
                f"Unexpected public {axis} {side} clip")
    outputs = {"minus": laurent(("*", speed1, wave1), public=True),
               "plus": laurent(("*", speed2, wave2), public=True)}
    for side in ("left", "right"):
        body = pin_body(pin, f"{stem}_minmod_{axis}_{side}_reconstruction")
        names = {"f_L": INPUTS["previous"], "f": INPUTS["center"], "f_R": INPUTS["next"]}
        outputs[side] = pin_expr(body, f"{side}_reconstruction->reconstruction_f", names)
    outputs["return"] = laurent(pin_expr(pin_body(pin, f"{stem}_{axis}_flux"), "flux->flux_f",
                                         {"f": INPUTS["state"]}), public=True)
    return outputs


def check_wiring(runner, stage):
    generated = "\n".join(f"#define BP_{axis.upper()}_{kind.upper()} ck_bp_generated_{axis}_{kind}"
                          for axis in AXES for kind in ("reconstruct", "waves", "flux"))
    block = re.search(r"(?m)^#define BP_STAGE ck_burgers_plane_generated_stage\n(.*?)"
                      r'^#include "burgers_plane_spatial.inc"$', runner, re.S | re.M)
    require('#include "burgers_plane_generated.h"' in runner and block is not None
            and sorted(block[1].strip().splitlines()) == sorted(generated.splitlines()),
            "Generated stage bindings changed")
    require(re.search(r"return ck_burgers_plane_run\([^;]+,\s*ck_burgers_plane_generated_stage\);", runner),
            "Generated solve dispatch changed")
    for axis in AXES:
        for kind in ("RECONSTRUCT", "WAVES", "FLUX"):
            require(re.search(rf"\bBP_{axis.upper()}_{kind}\(", stage), f"Stage omits {axis} {kind}")


def check_public_guard(adapter):
    # Match the adapter's actual branch separately from the A>0 cancellation.
    flat = re.sub(r"\s|\\\n", "", adapter)
    pattern = ("staticinlinevoidck_bp_public_##axis##_guarded(doubleleft,doubleright,double*minus,double*plus)"
               "{if(left==0&&right==0){*minus=0;*plus=0;}"
               "else{ck_bp_public_##axis##_raw(left,right,minus,plus);}}")
    require(flat.count(pattern) == 1, "Public zero guard changed")
    for axis in AXES:
        cap = axis.upper()
        require(f"BP_PINNED_AXIS({axis})" in flat
                and f"#defineBP_{cap}_WAVESck_bp_public_{axis}_guarded" in flat,
                f"Public guard is missing from {axis} stage")


def emit_dag(poly):
    """Emit an expression DAG from normalized terms. Indices refer to earlier nodes."""
    variables = ("left", "right", "A")
    nodes = [["input", "left"], ["input", "right"], ["abs", 0], ["abs", 1], ["max", 2, 3]]
    refs = {"left": 0, "right": 1, "A": 4}
    terms = []
    for powers, coefficient in sorted(poly.items()):
        require(min(powers) >= 0, "A reciprocal remains in the final expression")
        terms.append(len(nodes))
        nodes.append(["rational", str(coefficient)])
        for name, power in zip(variables, powers):
            for _ in range(power):
                nodes.append(["mul", terms[-1], refs[name]])
                terms[-1] = len(nodes) - 1
    if not terms:
        return {"nodes": [["rational", "0"]], "result": 0}
    for term in terms[1:]:
        nodes.append(["add", terms[0], term])
        terms[0] = len(nodes) - 1
    return {"nodes": nodes, "result": terms[0]}


def check(header, pin, runner, stage, adapter):
    check_wiring(runner, stage)
    check_public_guard(adapter)
    parsed = read_header(header)
    results = {}
    for axis in AXES:
        expected = public_components(pin, axis)
        actual = parsed[axis]
        for side in ("left", "right"):
            require(actual[side] == expected[side], f"Generated {axis} {side} reconstruction differs")
        require(laurent(actual["return"]) == expected["return"], f"Generated {axis} flux differs")
        dags = {}
        for sign in ("minus", "plus"):
            require(laurent(actual[sign]) == expected[sign], f"Generated {axis} {sign} polynomial differs")
            require(rational_value(actual[sign], {"left": Fraction(0), "right": Fraction(0)}) == 0,
                    f"Generated {axis} {sign} is nonzero on the guarded branch")
            dags[sign] = emit_dag(expected[sign])
        results[axis] = {"flux_and_reconstruction_checked": True, "nonzero_speed": dags,
                         "both_zero": {"minus": "0", "plus": "0"}}
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pin", type=Path, required=True, help="Local copy of the pinned 2D Burgers C file")
    parser.add_argument("--output", type=Path, help="Write JSON evidence here instead of stdout")
    args = parser.parse_args()
    try:
        pin = args.pin.read_bytes()
        require(hashlib.sha256(pin).hexdigest() == PIN_SHA256, "Wrong pinned public C file")
        inputs = {name: (ROOT / name).read_bytes() for name in (HEADER, RUNNER, STAGE, ADAPTER)}
        text = {name: data.decode() for name, data in inputs.items()}
        result = check(text[HEADER], pin.decode(), text[RUNNER], text[STAGE], text[ADAPTER])
    except (OSError, ValueError) as error:
        parser.error(str(error))
    data = {"scope": "R26 real component expressions and source bindings",
            "nonzero_speed_domain": "A = max(abs(left), abs(right)) > 0",
            "zero_speed_domain": "A = 0 iff both traces equal zero",
            "dag_semantics": "Zero-based references to prior nodes. Constants are exact rationals.",
            "pin_sha256": PIN_SHA256, "source_sha256": {name: hashlib.sha256(data).hexdigest()
                                                       for name, data in inputs.items()},
            "directions": result}
    evidence = json.dumps(data, sort_keys=True, indent=2)
    if args.output:
        args.output.write_text(evidence + "\n")
    else:
        print(evidence)


if __name__ == "__main__":
    main()
