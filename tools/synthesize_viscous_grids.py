#!/usr/bin/env python3
"""Synthesize and replay the exact real 2D/3D viscous Burgers component identities."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re

import generate_viscous_grids as generator
from synthesize_burgers_plane import (
    CALLS, INPUTS, ROOT, SPEED, expression, laurent, pin_body, pin_expr, rational_value, require, substitute,
)
from synthesize_viscous_line import (
    LF_NAMES, NAMES, diffusion_poly, division_terms, flat, generated_components,
    require_code, specialize_maximum, terms,
)


REVISION = "dd9b081228ea598daa1a097726a84246f94c075d"
PINS = {
    2: ("7ae54ba56bd80a054202304bb3c9d9350e3ece22",
        "1183c5b175aeca8bcb5987f9a7e51d492b8a937a3ff51dfa8606932b0cc1e45b"),
    3: ("0940e3ff261436cab1fc4e2819e5a0bad2e15f8d",
        "8b874c110f95ed8955e843f7a9ec614182292ddb8ff6a25c3dd90ce7d18c528e"),
}
AXES = "xyz"
FACES = ("minus", "plus")
FILES = {
    "header": "solver/viscous_grids_generated.h",
    "spatial": "solver/viscous_grids_spatial.inc",
    "runner": "solver/viscous_grids.c",
    "internal": "solver/viscous_grids_internal.h",
    "generator": "tools/generate_viscous_grids.py",
    "cube_generator": "tools/generate_burgers_cube.py",
    "line_generator": "tools/generate_viscous_line.py",
    "checker": "tools/synthesize_viscous_grids.py",
    "line_checker": "tools/synthesize_viscous_line.py",
    "polynomials": "tools/synthesize_burgers_plane.py",
    "public_runner": "benchmarks/lanyon/viscous_grids/adapter.c",
    "template": "benchmarks/lanyon/viscous_grids/adapter_pin.inc",
    "gradients": "benchmarks/lanyon/viscous_grids/adapter_gradient.inc",
    **{f"adapter{d}": f"benchmarks/lanyon/viscous_grids/adapter_{d}d.c" for d in PINS},
}
ZERO = ("constant", Fraction(0))


def pin_stem(dimension):
    return f"viscous_burgers_iso_{dimension}d"


def pin_file(dimension):
    return f"viscous_burgers_isotropic_{dimension}d.c"


def check_aliases(body, aliases, context):
    compact = flat(body)
    for name, value in aliases.items():
        require(compact.count(f"double{name}={value};") == 1, f"Changed {context} binding for {name}")


def hyperbolic_components(pin, stem, axis):
    lf = f"{stem}_lax_friedrichs_{axis}"
    names = {"f_L": INPUTS["left"], "f_R": INPUTS["right"]}
    waves = pin_body(pin, f"{lf}_wave_family")
    speeds = pin_body(pin, f"{lf}_speed_family")
    for body in (waves, speeds):
        check_aliases(body, {"f_L": "U_L->f", "f_R": "U_R->f"}, f"{stem} {axis} trace")
    speed = [pin_expr(speeds, f"speed_family->speed{i}", names) for i in (1, 2)]
    require(speed == [expression("-alpha", LF_NAMES, CALLS), SPEED], f"Changed {stem} {axis} signed speeds")
    results = {}
    symbols = {f"{kind}{j}": ("input", f"{kind}{j}") for kind in ("wave", "speed") for j in (1, 2)}
    for i, result, side, clip in ((1, "minus", "left", "fmin"), (2, "plus", "right", "fmax")):
        body = pin_body(pin, f"{lf}_{side}_fluctuation")
        for family in ("wave", "speed"):
            require_code(flat(body), f"{lf}_{family}_family(C_L,C_R,U_L,U_R,P,&{family}_family);",
                         f"{axis} {side} {family} call")
        for j in (1, 2):
            body = body.replace(f"wave_family.wave{j}.wave_f", f"wave{j}")
            body = body.replace(f"speed_family.speed{j}", f"speed{j}")
        expected = expression(f"wave1 * {clip}(speed1, 0.0) + wave2 * {clip}(speed2, 0.0)", symbols, CALLS)
        require(pin_expr(body, f"{side}_fluctuation->fluctuation_f", symbols) == expected,
                f"Changed {stem} {axis} {side} clipping")
        wave = pin_expr(waves, f"wave_family->wave{i}.wave_f", names)
        require(division_terms(wave) == [SPEED], f"Changed {stem} {axis} {side} wave divisor")
        results[result] = laurent(("*", speed[i - 1], wave), public=True)
    flux = pin_body(pin, f"{stem}_{axis}_flux")
    check_aliases(flux, {"f": "U->f"}, f"{axis} flux")
    results["flux"] = laurent(pin_expr(flux, "flux->flux_f", {"f": INPUTS["state"]}))
    for side in ("left", "right"):
        body = pin_body(pin, f"{stem}_minmod_{axis}_{side}_reconstruction")
        check_aliases(body, {"f_L": "U_L->f", "f": "U->f", "f_R": "U_R->f"}, f"{axis} minmod")
        results[side] = pin_expr(body, f"{side}_reconstruction->reconstruction_f",
                                 {"f_L": INPUTS["previous"], "f": INPUTS["center"], "f_R": INPUTS["next"]})
    return results


def stencil_labels(normal, tangent):
    left, right = f"L{normal}", f"R{normal}"
    if tangent == normal:
        return (left, right)
    return (f"{left}_L{tangent}", f"{left}_R{tangent}", f"{right}_L{tangent}", f"{right}_R{tangent}")


def degree_in_states(expr):
    op, *args = expr
    if op == "input":
        return int(args[0].startswith("f_"))
    if op == "constant":
        return 0
    left, right = (degree_in_states(arg) for arg in args)
    require(op in "+-*/", "Unsupported centered gradient operator")
    if op == "/":
        require(right == 0, "A centered gradient denominator depends on a cell value")
        return left
    return left + right if op == "*" else max(left, right)


def gradient_coefficients(expr, states):
    """Certify homogeneity and extract independent cell coefficients of 1/dx."""
    require(degree_in_states(expr) <= 1, "Centered gradient is nonlinear in cell values")
    zeros = {value: ZERO for value in states.values()}
    require(not diffusion_poly(substitute(expr, zeros)), "Centered gradient has a nonzero constant term")
    coefficients = {}
    for name, variable in states.items():
        col = diffusion_poly(substitute(expr, {**zeros, variable: NAMES["left"]}))
        require(set(col) <= {(1, 0, 0, -1, 0)}, "Centered gradient must scale as 1/dx")
        if col:
            coefficients[name] = col[(1, 0, 0, -1, 0)]
    return coefficients


def centered_components(pin, dimension, normal):
    axes = AXES[:dimension]
    stem = pin_stem(dimension)
    name = f"{stem}_centered_diffusion_{normal}_interface_gradient"
    body = pin_body(pin, name)
    declaration = re.search(rf"static inline void\s+{name}\(([^{{;]*)\)\s*\{{", pin)
    require(declaration is not None, "Missing centered gradient signature")
    actual = re.findall(r"\*([CU]_[LR][xyz](?:_[LR][xyz])?)\b", declaration[1])
    expected = [f"{kind}_{label}" for tangent in axes for kind in ("C", "U")
                for label in stencil_labels(normal, tangent)]
    require(actual == expected, f"Changed {dimension}D {normal} gradient argument order")
    states, coords, aliases = {}, {}, {}
    for tangent in axes:
        labels = stencil_labels(normal, tangent)
        offsets = (0, 1) if tangent == normal else (-1, 1, -1, 1)
        for tag, offset in zip(labels, offsets):
            states[f"f_{tag}"] = ("input", f"f_{tag}")
            coordinate = f"{tangent}_{tag}"
            coords[coordinate] = ("*", ("constant", Fraction(offset)), NAMES["dx"])
            aliases[f"f_{tag}"] = f"U_{tag}->f"
            aliases[coordinate] = f"C_{tag}->{tangent}"
    check_aliases(body, aliases, f"{dimension}D {normal} gradient")
    gradients = {}
    for tangent in axes:
        expr = pin_expr(body, f"interface_gradient->interface_f_{tangent}", {**states, **coords})
        observed = gradient_coefficients(expr, states)
        labels = stencil_labels(normal, tangent)
        coeffs = (-1, 1) if tangent == normal else tuple(Fraction(k, 4) for k in (-1, 1, -1, 1))
        expected_poly = {f"f_{tag}": value for tag, value in zip(labels, coeffs)}
        require(observed == expected_poly, f"Changed {dimension}D {normal} gradient component {tangent}")
        gradients[tangent] = {key: str(value) for key, value in observed.items()}

    body = pin_body(pin, f"{stem}_centered_diffusion_{normal}_interface_state")
    check_aliases(body, {f"f_L{normal}": f"U_L{normal}->f", f"f_R{normal}": f"U_R{normal}->f"},
                  f"{dimension}D {normal} centered state")
    centered = pin_expr(body, "interface_state->interface_f",
                        {f"f_L{normal}": NAMES["left"], f"f_R{normal}": NAMES["right"]})
    require(diffusion_poly(centered) == diffusion_poly(expression("0.5 * (left + right)", NAMES, CALLS)),
            f"Changed {dimension}D {normal} centered state formula")
    body = pin_body(pin, f"{stem}_{normal}_diffusive_flux")
    check_aliases(body, {"nu": "P->nu", f"f_{normal}": f"DU->f_{normal}"},
                  f"{dimension}D {normal} normal flux")
    parsed = pin_expr(body, "diffusive_flux->diffusive_flux_f",
                      {"nu": NAMES["viscosity"], f"f_{normal}": NAMES["gradient"]})
    require(parsed == expression("viscosity * gradient", NAMES, CALLS), f"Changed {dimension}D {normal} viscosity factor")
    gradient = pin_expr(pin_body(pin, name), f"interface_gradient->interface_f_{normal}", {**states, **coords})
    normal_poly = substitute(gradient, {states[f"f_L{normal}"]: NAMES["left"], states[f"f_R{normal}"]: NAMES["right"]})
    flux = diffusion_poly(substitute(parsed, {NAMES["gradient"]: normal_poly}))
    return gradients, flux


def search(public, flux, generated):
    result = {}
    lf_candidates = [f"{scale} * (0.5 * right * right - 0.5 * left * left {sign} alpha * (right - left))"
                     for scale in ("-1.0", "-0.5", "0.5", "1.0") for sign in ("+", "-")]
    for side in FACES:
        poly = public[side]
        options = [option for option in lf_candidates if laurent(expression(option, LF_NAMES, CALLS)) == poly]
        require(len(options) == 1, f"No unique LF candidate for {side}")
        require(laurent(generated[side]) == poly, f"Changed generated {side} fluctuation polynomial")
        require(rational_value(generated[side], {"left": Fraction(0), "right": Fraction(0)}) == 0,
                f"Changed generated {side} zero-pair extension")
        result[side] = {"selected": options[0], "laurent_terms": terms(poly), "zero_pair": "0",
                        "maximum_branches": {f"{label}{trace}": terms(specialize_maximum(poly, trace, sign))
                                             for trace in ("left", "right")
                                             for label, sign in (("+", 1), ("-", -1))}}
    diffusion_candidates = [f"{c} * viscosity * (right - left){dx}"
                            for c in ("0.5", "1.0", "-1.0", "2.0")
                            for dx in (" / dx", " / (dx * dx)", " * dx", "")]
    options = [option for option in diffusion_candidates if diffusion_poly(expression(option, NAMES, CALLS)) == flux]
    require(len(options) == 1, "No unique centered viscous flux")
    require(diffusion_poly(generated["diffusion"]) == flux, "Changed generated centered viscous flux")
    result["diffusion"] = {"selected": options[0], "laurent_terms": terms(flux)}
    return result


def without_comments(text):
    return re.sub(r"/\*.*?\*/|//[^\n]*", "", text, flags=re.S)


def source_pattern(text):
    return flat(without_comments(text))


def check_conditionals(sources):
    expected = {
        "runner": ("ifdef CK_VG_COUNT", "endif"),
        "internal": ("ifndef CK_VISCOUS_GRIDS_INTERNAL_H", "ifdef CK_VG_COUNT", "else", "endif", "endif"),
        "public_runner": (),
        "template": ("if ADAPTER_D == 3", "endif") * 3,
        "gradients": ("if ADAPTER_D == 2", "else", "endif", "ifdef CK_VG_NORMAL_ONLY", "else", "endif",
                      "if ADAPTER_D == 2", "else", "endif", "if ADAPTER_D == 3", "endif"),
        **{f"adapter{d}": (f"ifndef CK_VISCOUS_GRIDS_{d}D_PIN", "endif") for d in PINS},
    }
    for key, directives in expected.items():
        text = without_comments(sources[key]).replace("\\\n", "")
        actual = re.findall(r"(?m)^[ \t]*#[ \t]*((?:ifdef|ifndef|if|elif|else|endif)\b[^\n]*)", text)
        context = "gradient" if key == "gradients" else key
        require(list(map(flat, actual)) == list(map(flat, directives)), f"Changed {context} conditional directives")


def ordered(source, fragments, name):
    cursor = 0
    for text in fragments:
        index = source.find(text, cursor)
        require(index >= 0, f"Changed {name}: expected {text}")
        cursor = index + len(text)


def check_spatial(source):
    source = source_pattern(source)
    match = re.search(r"#ifVG_D==2(.*?)#elifVG_D==3(.*?)#else#errorVG_Dmustbetwoorthree#endif(.*)", source)
    require(match is not None, "Changed dimension selection in shared stencil")
    for dimension in PINS:
        body = match[dimension - 1]
        for index, axis in enumerate(AXES[:dimension]):
            tag = f"VG_{axis.upper()}"
            marker = f"__attribute__((noinline))void{tag}_SWEEP("
            require(body.count(marker) == 1, f"Changed {dimension}D {axis} sweep")
            sweep = body.split(marker, 1)[1].split("__attribute__", 1)[0]
            stride = ("1", "n", "n*n")[index]
            update = ("output[i]=change;" if index == 0 else
                      "output[i]=input[i]-scale*(output[i]+change);" if index == dimension - 1 else
                      "output[i]+=change;")
            volume = f"constdoublevolume={tag}_FLUX(viscosity,right[i])-{tag}_FLUX(viscosity,left[i]);"
            fragments = [
                f"constsize_tcells={'*'.join('n' for _ in range(dimension))};",
                f"constsize_tstride={stride};constsize_tspan=n*stride;",
                "for(size_tbase=0;base<cells;base+=span){constsize_tlast=base+span-stride;"
                "constsize_tsecond=n==1?base:base+stride;",
                f"{tag}_RECONSTRUCT(viscosity,input[last+j],input[i],input[second+j],left+i,right+i);",
                f"{tag}_RECONSTRUCT(viscosity,input[i-stride],input[i],input[i+stride],left+i,right+i);",
                "if(n!=1){",
                f"{tag}_RECONSTRUCT(viscosity,input[i-stride],input[i],input[base+j],left+i,right+i);",
                f"{tag}_WAVES(viscosity,right[i],left[i+stride],minus+i,plus+i);",
                f"diffusive[i]={tag}_DIFFUSION(n,dx,inverse_dx,viscosity,input,i,i+stride);",
                f"constsize_ti=last+j;VG_COUNT({index},2);{tag}_WAVES(viscosity,right[i],left[base+j],minus+i,plus+i);",
                f"diffusive[i]={tag}_DIFFUSION(n,dx,inverse_dx,viscosity,input,i,base+j);",
                volume, "constdoublechange=(plus[last+j]+minus[i])+volume-(diffusive[i]-diffusive[last+j]);" + update,
                volume, "constdoublechange=(plus[i-stride]+minus[i])+volume-(diffusive[i]-diffusive[i-stride]);" + update,
            ]
            ordered(sweep, fragments, f"{dimension}D {axis} periodic sweep")
    args = "(n,scale,dx,inverse_dx,viscosity,input,output,left,right,minus,plus,diffusive);"
    ordered(match[3], (f"VG_X_SWEEP{args}", f"VG_Y_SWEEP{args}",
                       f"#ifVG_D==3VG_Z_SWEEP{args}#endif"), "unsplit sweep sequence")


def check_generated_driver(source):
    compact = source_pattern(source)
    require_code(compact, '#include"viscous_grids_generated.h"', "generated header include")
    for dimension in PINS:
        tag = f"ck_viscous_grids_{dimension}d_generated"
        prefix = f"#defineVG_D{dimension}#defineVG_STAGE{tag}_stage"
        definitions = prefix + "".join(
            f"#defineVG_{axis.upper()}_SWEEP{tag}_{axis}_sweep"
            f"#defineVG_{axis.upper()}_RECONSTRUCT(viscosity,previous,center,next,left,right)"
            "ck_vg_generated_reconstruct(previous,center,next,left,right)"
            f"#defineVG_{axis.upper()}_WAVES(viscosity,left,right,minus,plus)"
            "ck_vg_generated_waves(left,right,minus,plus)"
            f"#defineVG_{axis.upper()}_DIFFUSION(n,dx,inverse_dx,viscosity,input,i,j)"
            "ck_vg_generated_diffusion(viscosity,inverse_dx,input[i],input[j])"
            f"#defineVG_{axis.upper()}_FLUX(viscosity,state)ck_vg_generated_flux(state)"
            for axis in AXES[:dimension]
        ) + '#include"viscous_grids_spatial.inc"'
        require_code(compact, definitions, f"{dimension}D generated stencil bindings")
    ordered(compact, (
        "constsize_tn=config->n;constdoublescale=config->dt*(double)n;constdoubledx=1.0/(double)n;"
        "constdoubleinverse_dx=1.0/dx;constdoubleviscosity=config->viscosity;",
        "stage(n,scale,dx,inverse_dx,viscosity,current,stage1,left,right,minus,plus,diffusive);",
        "stage(n,scale,dx,inverse_dx,viscosity,stage1,next,left,right,minus,plus,diffusive);",
        "next[i]=0.5*current[i]+0.5*next[i];",
    ), "physical scales or SSPRK2")
    for observers in ("observer,NULL", "NULL,observer"):
        require_code(compact, f"ck_viscous_grids_run(config,initial,out,stats,{observers},context,"
                     "config!=NULL&&config->d==3?ck_viscous_grids_3d_generated_stage:"
                     "ck_viscous_grids_2d_generated_stage,valid_viscosity);", "generated solve dispatch")


def check_neighbors(source):
    for fragment in (
        "constsize_tcoordinate=(i/stride)%n;constsize_twrap=(n-1)*stride;"
        "if(forward){returncoordinate==n-1?i-wrap:i+stride;}returncoordinate==0?i+wrap:i-stride;",
        "returnaxis==0?1:axis==1?n:n*n;",
    ):
        require_code(source_pattern(source), fragment, "periodic coordinate neighbor")


def check_gradient_adapter(source):
    compact = source_pattern(source)
    common = {
        "normal coordinates": "return(normal_pair){{position(axis,0.0,ADAPTER_D,0.0),"
        "position(axis,dx,ADAPTER_D,0.0)},{{field[i]},{field[j]}}};",
        "transverse coordinates": "constPIN(_coordinates)coords[4]={position(axis,0.0,tangent,-dx),"
        "position(axis,0.0,tangent,dx),position(axis,dx,tangent,-dx),position(axis,dx,tangent,dx),};",
        "coordinate fields": "xyz[axis]=normal;if(tangent<ADAPTER_D){xyz[tangent]=transverse;}"
        "#ifADAPTER_D==2return(PIN(_coordinates)){xyz[0],xyz[1]};"
        "#elsereturn(PIN(_coordinates)){xyz[0],xyz[1],xyz[2]};#endif",
        "transverse periodic neighbors": "constsize_tstride=ck_vg_stride(n,tangent);"
        "im=ck_vg_neighbor(i,n,stride,0);ip=ck_vg_neighbor(i,n,stride,1);"
        "jm=ck_vg_neighbor(j,n,stride,0);jp=ck_vg_neighbor(j,n,stride,1);",
        "transverse field values": "return(tangent_pairs){{coords[0],coords[1],coords[2],coords[3]},"
        "{{field[im]},{field[ip]},{field[jm]},{field[jp]}}};",
        "normal pointers": "#defineNORMAL(pair)&(pair).c[0],&(pair).c[1],&(pair).u[0],&(pair).u[1]",
        "transverse pointers": "#defineTANGENT(pair)&(pair).c[0],&(pair).c[1],&(pair).c[2],&(pair).c[3],"
        "&(pair).u[0],&(pair).u[1],&(pair).u[2],&(pair).u[3]",
        "pinned diffusion call": "constPIN(_parameters)parameters={viscosity};"
        "constnormal_pairq=normal_cells(index,dx,field,i,j);tangents"
        "PIN(_centered_diffusion_interface_state)state;PIN(_centered_diffusion_interface_gradient)gradient;"
        "PIN(_centered_diffusion_##axis##_interface_state)(NORMAL(q),&parameters,&state);"
        "PIN(_centered_diffusion_##axis##_interface_gradient)(args,&parameters,&gradient);"
        "constPIN(_coordinates)xf=position(index,0.5*dx,ADAPTER_D,0.0);"
        "constPIN(_state)face_state={state.interface_f};"
        "PIN(_gradient)face_gradient=VG_GRADIENT_UPSTREAM(gradient);"
        "PIN(_diffusive_flux)result;PIN(_##axis##_diffusive_flux)(&xf,&parameters,&face_state,&face_gradient,&result);",
        "gradient and flux outputs": "if(probe!=NULL){probe->interface_state=state.interface_f;"
        "probe->gradient[0]=gradient.interface_f_x;probe->gradient[1]=gradient.interface_f_y;"
        "probe->gradient[2]=VG_GRADIENT_Z(gradient);}returnresult.diffusive_flux_f;",
    }
    for name, fragment in common.items():
        require_code(compact, fragment, name)
    definitions = re.search(r"#ifADAPTER_D==2(#defineVG_X_TANGENTS.*?)#else"
                            r"(#defineVG_X_TANGENTS.*?)#endif#defineVG_PINNED_DIFFUSION", compact)
    require(definitions is not None, "Changed gradient dimension selection")
    for dimension in PINS:
        axes = AXES[:dimension]
        text = definitions[dimension - 1]
        for index, axis in enumerate(axes):
            cap = axis.upper()
            tangent_vars = "".join(f"consttangent_pairs{s}=transverse_cells(n,{index},{j},dx,field,i,j,probe!=NULL);"
                                   for j, s in enumerate(axes) if s != axis)
            pointers = ",".join("NORMAL(q)" if s == axis else f"TANGENT({s})" for s in axes)
            require_code(text, f"#defineVG_{cap}_TANGENTS{tangent_vars}#define", f"{dimension}D {axis} tangents")
            require_code(text, f"#defineVG_{cap}_GRAD_ARGS{pointers}#define", f"{dimension}D {axis} gradient arguments")
            require_code(compact, f"VG_PINNED_DIFFUSION({axis},{index},VG_{cap}_TANGENTS,VG_{cap}_GRAD_ARGS)",
                         f"{axis} forward-axis binding")
        members = ",".join(f"(g).interface_f_{s}" for s in axes)
        require_code(text, f"#defineVG_GRADIENT_UPSTREAM(g)(PIN(_gradient)){{{members}}}",
                     f"{dimension}D upstream gradient selection")
        z = "0.0" if dimension == 2 else "(g).interface_f_z"
        require_code(text, f"#defineVG_GRADIENT_Z(g){z}", f"{dimension}D probe gradient output")


def check_public_adapters(sources):
    for d in PINS:
        expected = (f"#defineADAPTER_D{d}#defineVG_PIN_PATHCK_VISCOUS_GRIDS_{d}D_PIN"
                    f"#defineVG_PIN_PREFIX{pin_stem(d)}#defineVG_API_PREFIXck_viscous_grids_{d}d"
                    f"#defineVG_PIN_MAINck_viscous_grids_{d}d_unused_pin_main#include\"adapter_pin.inc\"")
        require_code(source_pattern(sources[f"adapter{d}"]), expected, f"{d}D pin adapter")
    compact = source_pattern(sources["template"])
    for name, fragment in {
        "pin include": "#definemainVG_PIN_MAIN#includeVG_PIN_PATH#undefmain",
        "pin function prefix": "#definePIN(name)VG_JOIN(VG_PIN_PREFIX,name)",
        "positive-viscosity validator": "constPIN(_parameters)parameters={viscosity};"
        "returnPIN(_parameters_valid)(&parameters);",
        "flux": "constPIN(_state)u={state};PIN(_flux)output;"
        "PIN(_##axis##_flux)(&origin,&parameters,&u,&output);returnoutput.flux_f;",
        "reconstruction": "constPIN(_state)p={previous},q={center},n={next};PIN(_minmod_reconstruction)lo,hi;"
        "PIN(_minmod_##axis##_left_reconstruction)(&origin,&origin,&origin,&p,&q,&n,&parameters,&lo);"
        "PIN(_minmod_##axis##_right_reconstruction)(&origin,&origin,&origin,&p,&q,&n,&parameters,&hi);"
        "*left=lo.reconstruction_f;*right=hi.reconstruction_f;",
        "raw waves": "constPIN(_state)l={left},r={right};PIN(_lax_friedrichs_fluctuation)m,p;"
        "PIN(_lax_friedrichs_##axis##_left_fluctuation)(&origin,&origin,&l,&r,&parameters,&m);"
        "PIN(_lax_friedrichs_##axis##_right_fluctuation)(&origin,&origin,&l,&r,&parameters,&p);"
        "*minus=m.fluctuation_f;*plus=p.fluctuation_f;",
        "zero-pair guard": "if(left==0.0&&right==0.0){*minus=0.0;*plus=0.0;}"
        "else{public_##axis##_raw(viscosity,left,right,minus,plus);}",
        "gradient include": '#include"adapter_gradient.inc"',
        "active axes": "VG_COMPONENTS(x)VG_COMPONENTS(y)#ifADAPTER_D==3VG_COMPONENTS(z)#endif",
    }.items():
        require_code(compact, fragment, f"public {name}")
    for mode in ("raw", "guarded"):
        pattern = f"#defineVG_DADAPTER_D#defineVG_STAGEAPI(_{mode}_stage)" + "".join(
            f"#defineVG_{s.upper()}_SWEEPAPI(_{mode}_{s}_sweep)"
            f"#defineVG_{s.upper()}_RECONSTRUCTpublic_{s}_reconstruct"
            f"#defineVG_{s.upper()}_WAVESpublic_{s}_{mode}"
            f"#defineVG_{s.upper()}_DIFFUSION(n,dx,inverse_dx,viscosity,input,i,j)"
            f"public_{s}_diffusion(n,dx,viscosity,input,i,j,NULL)#defineVG_{s.upper()}_FLUXpublic_{s}_flux"
            for s in AXES
        ) + '#include"viscous_grids_spatial.inc"'
        require_code(compact, pattern, f"public {mode} stencil bindings")
    check_gradient_adapter(sources["gradients"])
    runner = source_pattern(sources["public_runner"])
    for observers in ("observer,NULL", "NULL,observer"):
        require_code(runner, "constintcube=config!=NULL&&config->d==3;"
                     f"returnck_viscous_grids_run(config,initial,out,stats,{observers},context,"
                     "cube?ck_viscous_grids_3d_##mode##_stage:ck_viscous_grids_2d_##mode##_stage,"
                     "cube?ck_viscous_grids_3d_valid_viscosity:ck_viscous_grids_2d_valid_viscosity);",
                     "public solve dispatch")
    require_code(runner, "SOLVERS(raw)SOLVERS(guarded)#undefSOLVERS", "raw and guarded solve modes")


def check(pins, sources):
    header = sources["header"].replace("CK_VISCOUS_GRIDS_GENERATED_H", "CK_VISCOUS_LINE_GENERATED_H")
    generated = generated_components(header.replace("ck_vg_generated_", "ck_vl_generated_"))
    expected_flux = laurent(expression("0.5 * state * state", NAMES, CALLS))
    require(laurent(generated["flux"]) == expected_flux, "Changed generated physical flux")
    directions = {}
    for dimension, pin in pins.items():
        stem = pin_stem(dimension)
        require(re.search(rf"{stem}_parameters_valid\([^{{;]*\)\s*\{{\s*double nu = P->nu;\s*"
                          r"return \(nu > 0\.0\);\s*\}", pin), f"Changed {dimension}D viscosity validator")
        reports = {}
        for axis in AXES[:dimension]:
            public = hyperbolic_components(pin, stem, axis)
            require(public["flux"] == expected_flux, f"Changed {dimension}D {axis} physical flux")
            for trace in ("left", "right"):
                require(public[trace] == generated[trace], f"Changed {dimension}D {axis} {trace} reconstruction")
            gradients, flux = centered_components(pin, dimension, axis)
            reports[axis] = {"gradient_coefficients_over_dx": gradients, "normal_component": axis,
                             "selected_forms": search(public, flux, generated)}
        directions[f"{dimension}d"] = reports
    require(set(pins) == set(PINS), "Both pinned dimensions are required")
    check_spatial(sources["spatial"])
    check_generated_driver(sources["runner"])
    check_neighbors(sources["internal"])
    check_public_adapters(sources)
    check_conditionals(sources)
    require(sources["header"] == generator.render(), "Generated header regeneration failed")
    require(sources["spatial"] == generator.render_spatial(), "Generated spatial regeneration failed")
    return directions


def verified_pin(data, dimension):
    blob, sha256 = PINS[dimension]
    git_object = f"blob {len(data)}\0".encode() + data
    require(hashlib.sha1(git_object).hexdigest() == blob and hashlib.sha256(data).hexdigest() == sha256,
            f"Wrong pinned public C file: {pin_file(dimension)}")
    return data.decode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True, help="Pinned BurgersEquation implementations directory")
    parser.add_argument("--output", type=Path, help="Write JSON evidence here instead of stdout")
    args = parser.parse_args()
    try:
        pins = {d: verified_pin((args.source_dir / pin_file(d)).read_bytes(), d) for d in PINS}
        sources = {key: (ROOT / path).read_bytes() for key, path in FILES.items()}
        directions = check(pins, {key: value.decode() for key, value in sources.items()})
        evidence = {
            "scope": "R33 exact real component identities and active source bindings",
            "assumptions": ["dx > 0", "viscosity > 0", "alpha = max(abs(left), abs(right))"],
            "limits": "Source algebra only. No binary64, compiler or compiled-code proof is asserted.",
            "pin_revision": REVISION,
            "pins": {f"{d}d": {"path": pin_file(d), "blob": blob, "sha256": sha256}
                     for d, (blob, sha256) in PINS.items()},
            "source_sha256": {FILES[key]: hashlib.sha256(data).hexdigest() for key, data in sources.items()},
            "normal_coordinates": ["0", "dx"],
            "transverse_offsets": ["-dx", "dx"],
            "standard_adapter": "CK_VG_NORMAL_ONLY undefined",
            "signed_lf_variables": ["left", "right", "alpha"],
            "lf_maximum_branch_variables": ["left", "right"],
            "diffusion_variables": ["left", "right", "viscosity", "dx", "x"],
            "regeneration_checked": True,
            "directions": directions,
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
