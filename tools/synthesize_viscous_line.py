#!/usr/bin/env python3
"""Check the exact real expressions of the pinned and generated viscous Burgers components."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re

import generate_viscous_line as generator
from synthesize_burgers_plane import (
    CALLS, INPUTS, ROOT, SPEED, combine, expression, laurent, pin_body, pin_expr,
    rational_value, require, substitute,
)

REVISION = "dd9b081228ea598daa1a097726a84246f94c075d"
PINS = {
    "iso": ("viscous_burgers_isotropic_1d.c", "nu", "c56d3da4f73da6458ae12b4ccdf2a89c0235f808",
            "457ac1ab24a14fd34e5440e5ff40fbc16032b6b5b2c05d4a7bde7937882f344f"),
    "full": ("viscous_burgers_full_1d.c", "nu_xx", "302d7cf8b26da7784f3816aa4128be20bd036a3f",
             "2faddb75d8f27c423e837587931489842d2f0dc642be07d664f190af7d996bcf"),
}
SIDES = ("minus", "plus")
NAMES = {**INPUTS, **{name: ("input", name) for name in ("viscosity", "dx", "x", "gradient")}}
DIFFUSION_NAMES = ("left", "right", "viscosity", "dx", "x")
LF_NAMES = {**NAMES, "alpha": SPEED}


def flat(text):
    return re.sub(r"\s|\\\n", "", text)


def require_code(source, code, context):
    require(code in source, f"Changed {context}: expected {code}")


def read_pin(pin, variant):
    stem = f"viscous_burgers_{variant}_1d"
    coefficient = PINS[variant][1]
    params = re.search(rf"static inline bool\s+{stem}_parameters_valid\([^{{;]*\)\s*\{{([^{{}}]*)\}}", pin)
    require(params is not None and flat(params[1]) == f"double{coefficient}=P->{coefficient};return({coefficient}>0.0);",
            f"Changed {variant} viscosity predicate")
    lf = f"{stem}_lax_friedrichs_x"
    names = {"f_L": INPUTS["left"], "f_R": INPUTS["right"]}
    waves = pin_body(pin, f"{lf}_wave_family")
    speeds = pin_body(pin, f"{lf}_speed_family")
    for component in (waves, speeds):
        for side in ("L", "R"):
            require_code(flat(component), f"doublef_{side}=U_{side}->f;", f"{variant} LF trace binding")
    speed = [pin_expr(speeds, f"speed_family->speed{i}", names) for i in (1, 2)]
    require(speed == [expression("-alpha", LF_NAMES, CALLS), SPEED], f"Changed {variant} signed LF speeds")
    results = {}
    for i, result, side, clip in ((1, "minus", "left", "fmin"), (2, "plus", "right", "fmax")):
        body = pin_body(pin, f"{lf}_{side}_fluctuation")
        for family in ("wave", "speed"):
            require_code(flat(body), f"{lf}_{family}_family(C_L,C_R,U_L,U_R,P,&{family}_family);",
                         f"{variant} {side} {family} call")
        symbols = {f"{kind}{j}": ("input", f"{kind}{j}") for kind in ("wave", "speed") for j in (1, 2)}
        for j in (1, 2):
            body = body.replace(f"wave_family.wave{j}.wave_f", f"wave{j}")
            body = body.replace(f"speed_family.speed{j}", f"speed{j}")
        expected = expression(f"wave1 * {clip}(speed1, 0.0) + wave2 * {clip}(speed2, 0.0)", symbols, CALLS)
        require(pin_expr(body, f"{side}_fluctuation->fluctuation_f", symbols) == expected,
                f"Changed {variant} {side} fluctuation clipping")
        wave = pin_expr(waves, f"wave_family->wave{i}.wave_f", names)
        require(division_terms(wave) == [SPEED], f"Changed {variant} {side} wave divisor")
        # For alpha > 0, clipping leaves exactly one of the signed products.
        results[result] = laurent(("*", speed[i - 1], wave), public=True)
    flux = pin_body(pin, f"{stem}_x_flux")
    require_code(flat(flux), "doublef=U->f;", f"{variant} physical flux state")
    results["flux"] = laurent(pin_expr(flux, "flux->flux_f", {"f": INPUTS["state"]}))
    aliases = {"f_L": "previous", "f": "center", "f_R": "next"}
    for side in ("left", "right"):
        body = pin_body(pin, f"{stem}_minmod_x_{side}_reconstruction")
        for name, state in zip(aliases, ("U_L", "U", "U_R")):
            require_code(flat(body), f"double{name}={state}->f;", f"{variant} reconstruction state")
        results[side] = pin_expr(body, f"{side}_reconstruction->reconstruction_f",
                                 {name: INPUTS[key] for name, key in aliases.items()})

    # Set x_R = x_L + dx on every face, including unwrapped periodic faces.
    states = {"f_Lx": INPUTS["left"], "f_Rx": INPUTS["right"]}
    centers = {**states, "x_Lx": NAMES["x"], "x_Rx": ("+", NAMES["x"], NAMES["dx"])}
    for kind, target in (("state", "interface_state->interface_f"),
                         ("gradient", "interface_gradient->interface_f_x")):
        body = pin_body(pin, f"{stem}_centered_diffusion_x_interface_{kind}")
        for tag in ("Lx", "Rx"):
            require_code(flat(body), f"doublef_{tag}=U_{tag}->f;", f"{variant} centered {kind} state")
            require_code(flat(body), f"doublex_{tag}=C_{tag}->x;", f"{variant} centered {kind} coordinate")
        results[kind] = pin_expr(body, target, centers)
    average = expression("0.5 * (left + right)", NAMES, CALLS)
    require(diffusion_poly(results["state"]) == diffusion_poly(average),
            f"Changed {variant} centered interface state")

    body = pin_body(pin, f"{stem}_x_diffusive_flux")
    require_code(flat(body), f"double{coefficient}=P->{coefficient};", f"{variant} diffusive coefficient binding")
    require_code(flat(body), "doublef_x=DU->f_x;", f"{variant} diffusive gradient binding")
    flux = pin_expr(body, "diffusive_flux->diffusive_flux_f",
                    {coefficient: NAMES["viscosity"], "f_x": NAMES["gradient"]})
    expected = expression("viscosity * gradient", NAMES, CALLS)
    require(flux == expected, f"Changed {variant} diffusion coefficient or gradient term")
    results["diffusion"] = diffusion_poly(substitute(flux, {NAMES["gradient"]: results["gradient"]}))
    return results


def division_terms(expr):
    op, *args = expr
    if op in ("input", "constant"):
        return []
    return ([args[1]] if op == "/" else []) + [term for arg in args for term in division_terms(arg)]


def diffusion_poly(expr):
    """Normalize a Laurent polynomial with real coordinate difference dx ≠ 0."""
    op, *args = expr
    if op == "input":
        require(args[0] in DIFFUSION_NAMES, f"Unexpected diffusion variable {args[0]}")
        return {tuple(int(name == args[0]) for name in DIFFUSION_NAMES): Fraction(1)}
    if op == "constant":
        return combine([((0,) * len(DIFFUSION_NAMES), args[0])])
    require(op in ("+", "-", "*", "/"), f"Unexpected diffusion operator {op}")
    lhs, rhs = (diffusion_poly(arg) for arg in args)
    if op == "/":
        require(len(rhs) == 1, "Diffusion denominator must simplify to one monomial")
        (p, c), = rhs.items()
        require(all(power == 0 for i, power in enumerate(p) if DIFFUSION_NAMES[i] != "dx"),
                "Diffusion denominator must depend on dx only")
        return {tuple(i - j for i, j in zip(powers, p)): value / c for powers, value in lhs.items()}
    if op == "*":
        return combine((tuple(i + j for i, j in zip(p, q)), a * b)
                       for p, a in lhs.items() for q, b in rhs.items())
    return combine([*lhs.items(), *((p, c if op == "+" else -c) for p, c in rhs.items())])


def generated_components(source):
    prefix = "#ifndef CK_VISCOUS_LINE_GENERATED_H\n#define CK_VISCOUS_LINE_GENERATED_H\n\n#include <math.h>"
    remaining = re.sub(r"\A/\* [^*\n]* \*/\s*", "", source, count=1).strip()
    require(remaining.startswith(prefix) and remaining.endswith("#endif"), "Changed generated header layout")
    remaining = remaining[len(prefix):-len("#endif")].strip()
    result = {}
    for name, rtype, inputs, outputs in (
        ("reconstruct", "void", ("previous", "center", "next"), ("left", "right")),
        ("flux", "double", ("state",), ("return",)),
        ("waves", "void", ("left", "right"), SIDES),
        ("diffusion", "double", ("viscosity", "inverse_dx", "left", "right"), ("return",)),
    ):
        params = [*(f"double {x}" for x in inputs), *(f"double *{x}" for x in outputs if x != "return")]
        signature = re.escape(f"static inline {rtype} ck_vl_generated_{name}({', '.join(params)})")
        body = re.match(signature.replace(r"\ ", r"\s+") + r"\s*\{([^{}]*)\}", remaining)
        require(body is not None, f"Changed generated {name} signature or body")
        remaining = remaining[body.end():].strip()
        scope = {x: NAMES[x] if x != "inverse_dx" else expression("1.0 / dx", NAMES, CALLS) for x in inputs}
        calls = dict(CALLS)
        if name == "waves":
            calls["ck_vl_generated_flux"] = lambda state: substitute(result["flux"], {NAMES["state"]: state})
        statements = body[1].strip().split(";")
        require(not statements.pop().strip(), f"Missing semicolon in generated {name}")
        seen = set()
        for statement in statements:
            statement = statement.strip()
            require(not any(token in statement for token in ("++", "--", "//", "/*", "*/")),
                    f"Unsupported token in generated {name}")
            declaration = re.fullmatch(r"const double (\w+)\s*=\s*(.+)", statement, re.S)
            if declaration:
                key, value = declaration.groups()
                require(key not in scope and key not in outputs, f"Duplicate generated variable {key}")
                scope[key] = expression(value, scope, calls)
                continue
            output = re.fullmatch(r"(?:\*(\w+)\s*=|\b(return)\b)\s*(.+)", statement, re.S)
            require(output is not None, f"Unsupported generated {name} statement")
            key = output[1] or output[2]
            require(key in outputs and key not in seen, f"Unexpected generated output {key}")
            seen.add(key)
            result[key if key != "return" else name] = expression(output[3], scope, calls)
        require(seen == set(outputs), f"Missing output in generated {name}")
    require(not remaining, "Extra content in generated component header")
    return result


def terms(poly):
    return [[list(powers), str(coefficient)] for powers, coefficient in sorted(poly.items())]


def specialize_maximum(poly, trace, sign):
    # On the selected sign/maximum region, substitute alpha = ± one of the traces.
    return combine(((i + (k if trace == "left" else 0), j + (k if trace == "right" else 0)),
                    c * sign ** k) for (i, j, k), c in poly.items())


def solve_symbols(public, generated):
    result = {}
    lf_choices = [f"{factor} * (0.5 * right * right - 0.5 * left * left {op} alpha * (right - left))"
                  for factor in ("0.5", "-0.5", "1.0", "-1.0") for op in ("+", "-")]
    for side in SIDES:
        target = public["iso"][side]
        require(target == public["full"][side], f"Public {side} fluctuations differ")
        selected = [text for text in lf_choices if laurent(expression(text, LF_NAMES, CALLS)) == target]
        require(len(selected) == 1, f"No unique signed LF {side} expression")
        require(laurent(generated[side]) == target, f"Changed generated {side} fluctuation polynomial")
        require(rational_value(generated[side], {"left": Fraction(0), "right": Fraction(0)}) == 0,
                f"Nonzero generated {side} fluctuation on the zero pair")
        operator = "-" if side == "minus" else "+"
        secant = f"0.5 * (0.5 * (right + left) {operator} alpha) * (right - left)"
        require(laurent(expression(secant, LF_NAMES, CALLS)) == target, f"Wrong signed LF secant for {side}")
        result[side] = {
            "selected": selected[0],
            "secant_form": secant,
            "zero_pair": "0",
            "general_terms": terms(target),
            "maximum_branches": {f"{symbol}{trace}": terms(specialize_maximum(target, trace, sign))
                                 for trace in ("left", "right") for sign, symbol in ((1, "+"), (-1, "-"))},
        }
    diffusion_choices = [f"{factor} * viscosity * (right - left){scaling}"
                         for factor in ("0.5", "1.0", "-1.0", "2.0")
                         for scaling in ("", " / dx", " / (dx * dx)", " * dx")]
    target = public["iso"]["diffusion"]
    require(target == public["full"]["diffusion"], "Public diffusive fluxes differ")
    selected = [text for text in diffusion_choices if diffusion_poly(expression(text, NAMES, CALLS)) == target]
    require(len(selected) == 1, "No unique centered diffusive flux")
    require(diffusion_poly(generated["diffusion"]) == target, "Changed generated centered diffusive flux")
    result["diffusion"] = {"selected": selected[0], "terms": terms(target)}
    return result



FILES = {
    "header": "solver/viscous_line_generated.h",
    "spatial": "solver/viscous_line_spatial.inc",
    "runner": "solver/viscous_line.c",
    "generator": "tools/generate_viscous_line.py",
    "adapter": "benchmarks/lanyon/viscous_line/adapter_pin.inc",
    **{key: f"benchmarks/lanyon/viscous_line/adapter_{key}.c" for key in PINS},
}


def check_spatial(source):
    compact = flat(re.sub(r"/\*.*?\*/", "", source, flags=re.S))
    statements = (
        ("constsize_tlast=n-1;", "last cell"),
        ("VL_RECONSTRUCT(viscosity,input[last],input[0],input[n==1?0:1],left,right);", "first-cell reconstruction"),
        ("for(size_ti=1;i<last;++i){VL_COUNT(1);"
         "VL_RECONSTRUCT(viscosity,input[i-1],input[i],input[i+1],left+i,right+i);}", "interior reconstruction"),
        ("if(n!=1){VL_COUNT(1);"
         "VL_RECONSTRUCT(viscosity,input[last-1],input[last],input[0],left+last,right+last);}", "last-cell reconstruction"),
        ("for(size_ti=0;i<last;++i){VL_COUNT(2);"
         "VL_WAVES(viscosity,right[i],left[i+1],minus+i,plus+i);VL_COUNT(3);"
         "diffusive[i]=VL_DIFFUSION(viscosity,dx,inverse_dx,input[i],input[i+1]);}", "interior faces"),
        ("VL_WAVES(viscosity,right[last],left[0],minus+last,plus+last);VL_COUNT(3);"
         "diffusive[last]=VL_DIFFUSION(viscosity,dx,inverse_dx,input[last],input[0]);", "periodic face"),
        ("for(size_ti=0;i<n;++i){VL_COUNT(4);constsize_tprevious=i==0?last:i-1;", "periodic divergence indices"),
        ("constdoublevolume=VL_FLUX(viscosity,right[i])-VL_FLUX(viscosity,left[i]);", "within-cell flux change"),
        ("output[i]=input[i]-scale*((plus[previous]+minus[i])+volume-(diffusive[i]-diffusive[previous]));",
         "viscous Euler stencil"),
    )
    for code, what in statements:
        require_code(compact, code, what)


def check_runner(source):
    compact = flat(source)
    expected = (
        '#include"viscous_line_generated.h"',
        "#defineVL_STAGEck_viscous_line_generated_stage"
        "#defineVL_RECONSTRUCT(viscosity,previous,center,next,left,right)"
        "ck_vl_generated_reconstruct(previous,center,next,left,right)"
        "#defineVL_WAVES(viscosity,left,right,minus,plus)ck_vl_generated_waves(left,right,minus,plus)"
        "#defineVL_DIFFUSION(viscosity,dx,inverse_dx,left,right)ck_vl_generated_diffusion(viscosity,inverse_dx,left,right)"
        "#defineVL_FLUX(viscosity,state)ck_vl_generated_flux(state)"
        '#include"viscous_line_spatial.inc"',
        "constdoublescale=config->dt*(double)cells;constdoubledx=1.0/(double)cells;"
        "constdoubleinverse_dx=1.0/dx;constdoubleviscosity=config->viscosity;",
        "stage(cells,scale,dx,inverse_dx,viscosity,current,stage1,left,right,minus,plus,diffusive);",
        "stage(cells,scale,dx,inverse_dx,viscosity,stage1,next,left,right,minus,plus,diffusive);",
        "next[i]=0.5*current[i]+0.5*next[i];",
        "ck_viscous_line_run(config,initial,out,stats,observer,NULL,context,ck_viscous_line_generated_stage,valid_viscosity);",
        "ck_viscous_line_run(config,initial,out,stats,NULL,observer,context,ck_viscous_line_generated_stage,valid_viscosity);",
    )
    for code in expected:
        require_code(compact, code, "generated driver or SSPRK2 binding")


def check_adapters(adapters, template):
    for variant, source in adapters.items():
        tag = variant.upper()
        compact = flat(source)
        for code in (f"#defineVL_PIN_PATHCK_VISCOUS_LINE_{tag}_PIN",
                     f"#defineVL_PIN_PREFIXviscous_burgers_{variant}_1d",
                     f"#defineVL_API_PREFIXck_viscous_line_{variant}", '#include"adapter_pin.inc"'):
            require_code(compact, code, f"{variant} adapter binding")
    compact = flat(template)
    check = {
        "public pin include": "#definemainVL_PIN_MAIN#includeVL_PIN_PATH#undefmain",
        "public function binding": "#definePIN(name)VL_JOIN(VL_PIN_PREFIX,name)",
        "public viscosity checker": "staticintvalid_viscosity(doubleviscosity)"
        "{constPIN(_parameters)parameters={viscosity};returnPIN(_parameters_valid)(&parameters);}",
        "public physical flux": "constPIN(_state)u={state};PIN(_flux)output;"
        "PIN(_x_flux)(&origin,&parameters,&u,&output);returnoutput.flux_f;",
        "public reconstruction": "constPIN(_state)p={previous},q={center},n={next};PIN(_minmod_reconstruction)lo,hi;"
        "PIN(_minmod_x_left_reconstruction)(&origin,&origin,&origin,&p,&q,&n,&parameters,&lo);"
        "PIN(_minmod_x_right_reconstruction)(&origin,&origin,&origin,&p,&q,&n,&parameters,&hi);"
        "*left=lo.reconstruction_f;*right=hi.reconstruction_f;",
        "public raw fluctuations": "constPIN(_state)l={left},r={right};PIN(_lax_friedrichs_fluctuation)m,p;"
        "PIN(_lax_friedrichs_x_left_fluctuation)(&origin,&origin,&l,&r,&parameters,&m);"
        "PIN(_lax_friedrichs_x_right_fluctuation)(&origin,&origin,&l,&r,&parameters,&p);"
        "*minus=m.fluctuation_f;*plus=p.fluctuation_f;",
        "public zero-pair guard": "staticinlinevoidguarded_waves(doubleviscosity,doubleleft,doubleright,"
        "double*minus,double*plus){if(left==0.0&&right==0.0){*minus=0.0;*plus=0.0;}"
        "else{raw_waves(viscosity,left,right,minus,plus);}}",
        "public diffusive geometry": "constPIN(_parameters)parameters={viscosity};"
        "constPIN(_coordinates)xl={x_left},xr={x_right},xf={0.5*(x_left+x_right)};"
        "constPIN(_state)l={left},r={right};",
        "public diffusion operands": "PIN(_centered_diffusion_x_interface_state)(&xl,&xr,&l,&r,&parameters,&face_state);"
        "PIN(_centered_diffusion_x_interface_gradient)(&xl,&xr,&l,&r,&parameters,&face_gradient);"
        "constPIN(_state)u={face_state.interface_f};PIN(_gradient)du={face_gradient.interface_f_x};"
        "PIN(_diffusive_flux)result;PIN(_x_diffusive_flux)(&xf,&parameters,&u,&du,&result);",
        "public diffusion result": "returnresult.diffusive_flux_f;",
    }
    for name, code in check.items():
        require_code(compact, code, name)
    for mode in ("raw", "guarded"):
        pattern = (f"#defineVL_STAGEAPI(_{mode}_stage)#defineVL_RECONSTRUCTpublic_reconstruct"
                   f"#defineVL_WAVES{mode}_waves"
                   "#defineVL_DIFFUSION(viscosity,dx,inverse_dx,left,right)public_diffusion(viscosity,0.0,dx,left,right,"
                   'NULL,NULL)#defineVL_FLUXpublic_flux#include"viscous_line_spatial.inc"')
        require_code(compact, pattern, f"{mode} stage and unwrapped face geometry")
        require_code(compact, f"VL_ADAPTER({mode})", f"{mode} API instantiation")
    for observers in ("observer,NULL", "NULL,observer"):
        require_code(compact, f"ck_viscous_line_run(config,initial,out,stats,{observers},"
                     "context,API(_##mode##_stage),valid_viscosity);", "public driver and viscosity validator")


def check(pins, sources):
    generated = generated_components(sources["header"])
    public = {variant: read_pin(pins[variant], variant) for variant in PINS}
    for variant, components in public.items():
        for side in ("left", "right"):
            require(generated[side] == components[side], f"Changed {variant} {side} reconstruction")
        require(laurent(generated["flux"]) == components["flux"], f"Changed {variant} physical flux")
    algebra = solve_symbols(public, generated)
    check_spatial(sources["spatial"])
    check_runner(sources["runner"])
    check_adapters({variant: sources[variant] for variant in PINS}, sources["adapter"])
    require(sources["header"] == generator.render(), "Generated header regeneration differs")
    require(sources["spatial"] == generator.render_spatial(), "Generated stencil regeneration differs")
    return algebra


def verified_pin(data, variant):
    file, _, blob, sha256 = PINS[variant]
    git_object = f"blob {len(data)}\0".encode() + data
    require(hashlib.sha1(git_object).hexdigest() == blob and hashlib.sha256(data).hexdigest() == sha256,
            f"Wrong pinned public C file: {file}")
    return data.decode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True, help="Pinned BurgersEquation implementations directory")
    parser.add_argument("--output", type=Path, help="Write JSON evidence here instead of stdout")
    args = parser.parse_args()
    try:
        pins = {variant: verified_pin((args.source_dir / path).read_bytes(), variant)
                for variant, (path, _, _, _) in PINS.items()}
        sources = {key: (ROOT / path).read_bytes() for key, path in FILES.items()}
        result = check(pins, {key: data.decode() for key, data in sources.items()})
        evidence = {
            "scope": "R31 exact real source expressions and periodic stencil bindings",
            "pin_revision": REVISION,
            "pins": {variant: {"source": path, "parameter": coefficient, "blob": blob, "sha256": sha256}
                     for variant, (path, coefficient, blob, sha256) in PINS.items()},
            "source_sha256": {FILES[key]: hashlib.sha256(data).hexdigest() for key, data in sources.items()},
            "lf_general_variables": ["left", "right", "alpha"],
            "lf_general_domain": "alpha > 0, |(left + right)/2| <= alpha <= M",
            "lf_maximum_branch_variables": ["left", "right"],
            "lf_pinned_speed": "max(abs(left), abs(right))",
            "diffusion_variables": list(DIFFUSION_NAMES),
            "diffusion_domain": "positive viscosity and dx with x_right = x_left + dx, including at the seam",
            "generated_regeneration_checked": True,
            "public_source_bindings_checked": True,
            "algebra": result,
        }
        payload = json.dumps(evidence, sort_keys=True, indent=2) + "\n"
        if args.output:
            args.output.write_text(payload)
        else:
            print(payload, end="")
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
