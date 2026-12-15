"""Check the source spelling and input bindings of the four scalar LF bodies."""
import re


def tokens(s):
    return re.findall(r"[A-Za-z_]\w*|[0-9]+(?:\.[0-9]+)?|->|\S", s)


def body(source, name):
    bodies = re.findall(r"static\s+inline\s+void\s+" + re.escape(name) +
                        r"\s*\([^;{}]+\)\s*\{([^{}]+)\}", source)
    if len(bodies) != 1:
        raise ValueError(f"expected one definition for {name}")
    return tokens(bodies[0])


def check(source, model, axis):
    """Require the scalar formulas, including those with degree-specific names."""
    if model.kind not in ("advection", "burgers") or axis not in model.axes:
        raise ValueError("unsupported scalar direction")
    stems = [model.prefix + "_" + method for method in ("lax_friedrichs", "p1_dg", "p2_dg")]
    stem, = [s for s in stems if s + "_" + axis + "_left_fluctuation(" in source]
    prefix = stem + "_" + axis + "_"

    def match(suffix, expected):
        if body(source, prefix + suffix) != tokens(expected):
            raise ValueError("unexpected source formula in " + prefix + suffix)

    declarations = "".join(f"double {x}_{side} = C_{side}->{x};"
                           for x in model.axes for side in ("L", "R"))
    declarations += "double f_L = U_L->f; double f_R = U_R->f;"
    declarations += "".join(f"double {p} = P->{p};" for p in model.parameters)
    if model.kind == "advection":
        velocity = "a" if len(model.axes) == 1 else "a" + axis
        speed = f"fabs({velocity})"
        flux = f"(({velocity} * f_R) - ({velocity} * f_L))"
    else:
        speed = "fmax(fabs(f_L), fabs(f_R))"
        flux = "((0.5 * (f_R * f_R)) - (0.5 * (f_L * f_L)))"
    match("speed_family", declarations + f"speed_family->speed1 = -({speed}); speed_family->speed2 = {speed};")
    waves = "".join(f"wave_family->wave{i}.wave_f = (0.5 * ((f_R - f_L) {sign} ({flux} / {speed})));"
                    for i, sign in ((1, "-"), (2, "+")))
    match("wave_family", declarations + waves)
    for side, clip in (("left", "fmin"), ("right", "fmax")):
        match(side + "_fluctuation", f"""
            {stem}_wave_family wave_family;
            {prefix}wave_family(C_L, C_R, U_L, U_R, P, &wave_family);
            {stem}_speed_family speed_family;
            {prefix}speed_family(C_L, C_R, U_L, U_R, P, &speed_family);
            {side}_fluctuation->fluctuation_f =
                (wave_family.wave1.wave_f * {clip}(speed_family.speed1, 0.0)) +
                (wave_family.wave2.wave_f * {clip}(speed_family.speed2, 0.0));
        """)
    return {"prefix": prefix, "denominator": speed, "divisions": 2}
