"""Emit a strict binary64 C11 backend for the typed pulse graph."""

import pulse_graph


_C_TYPES = {"scalar": "double", "index": "size_t", "bool": "bool"}
_C_LITERALS = {"0": "0.0", "1": "1.0", "1/2": "0.5"}
_INFIX = {"add": "+", "sub": "-", "mul": "*", "div": "/", "lt": "<", "gt": ">"}
_LIBRARY = {"abs": "fabs", "fmax": "fmax", "fmin": "fmin", "ceil": "ceil"}


def _expr(node):
    args = [f"v_{arg}" for arg in node.args]
    if node.op == "const":
        return _C_LITERALS[node.args[0]]
    if node.op in _INFIX:
        return f"{args[0]} {_INFIX[node.op]} {args[1]}"
    # Match the Lean Float rule for equal operands, including opposite zeros.
    if node.op in ("fmin", "fmax"):
        a, b = args
        op = "<" if node.op == "fmin" else ">"
        tie = f"signbit({a}) ? {a} : {b}" if op == "<" else f"signbit({a}) ? {b} : {a}"
        return f"{a} {op} {b} ? {a} : ({b} {op} {a} ? {b} : ({tie}))"
    if node.op in _LIBRARY:
        return f"{_LIBRARY[node.op]}({', '.join(args)})"
    if node.op == "select":
        return f"{args[0]} ? {args[1]} : {args[2]}"
    if node.op == "index_to_scalar":
        return f"(double){args[0]}"
    raise ValueError(f"Unsupported operation: {node.op}")


def _types(stage):
    return {node.name: node.type for node in (*stage.inputs, *stage.nodes)}


def _nodes(stage):
    used = {arg for node in stage.nodes if node.op != "const" for arg in node.args}
    used.update(output.node for output in stage.outputs)
    lines = [f"    (void)v_{arg.name};" for arg in stage.inputs if arg.name not in used]
    for node in stage.nodes:
        lines.append(f"    /* {stage.name}.{node.name} */")
        lines.append(f"    const {_C_TYPES[node.type]} v_{node.name} = {_expr(node)};")
        if node.name not in used:
            lines.append(f"    (void)v_{node.name};")
    return "\n".join(lines)


def _parameters(stage):
    return ", ".join(f"{_C_TYPES[arg.type]} v_{arg.name}" for arg in stage.inputs)


def _plan_stage(stage):
    types = _types(stage)
    fields = "\n".join(f"    {_C_TYPES[types[out.node]]} {out.name};" for out in stage.outputs)
    result = ", ".join(f".{out.name} = v_{out.node}" for out in stage.outputs)
    return f"""typedef struct {{
{fields}
}} pulse_{stage.name};

static inline pulse_{stage.name} pulse_eval_{stage.name}({_parameters(stage)})
{{
{_nodes(stage)}
    return (pulse_{stage.name}){{{result}}};
}}
"""


def _spatial_stage(stage):
    types = _types(stage)
    results = ", ".join(f"{_C_TYPES[types[out.node]]} *out_{out.name}" for out in stage.outputs)
    stores = "\n".join(f"    *out_{out.name} = v_{out.node};" for out in stage.outputs)
    return f"""static inline void pulse_{stage.name}({_parameters(stage)}, {results})
{{
{_nodes(stage)}
{stores}
}}
"""


def _index(position, offset):
    if position == "first":
        return {-1: "n-1", 0: "0", 1: "1"}[offset]
    if position == "last":
        return {-1: "n-2", 0: "n-1", 1: "0"}[offset]
    return {-1: "i-1", 0: "i", 1: "i+1"}[offset]


def _call(stage, position, indent=4):
    args = [f"{arg.read.field}[{_index(position, arg.read.offset)}]" if arg.read else f"p->{arg.name}"
            for arg in stage.inputs]
    args.extend(f"&{out.name}[{_index(position, 0)}]" for out in stage.outputs)
    return (" " * indent) + f"pulse_{stage.name}({', '.join(args)});"


def _update(graph):
    reconstruct, waves, update = (graph.stage(name) for name in ("reconstruct", "waves", "update"))
    return f"""void ck_pulse_update(ck_wave1_plan *p, const double *restrict q, double *restrict next)
{{
    const size_t n = p->n;
    double *restrict left = p->left;
    double *restrict right = p->right;
    double *restrict left_wave = p->left_wave;
    double *restrict right_wave = p->right_wave;

{_call(reconstruct, "first")}
    for (size_t i = 1; i < n-1; ++i) {{
{_call(reconstruct, "interior", 8)}
    }}
{_call(reconstruct, "last")}
    for (size_t i = 0; i < n-1; ++i) {{
{_call(waves, "interior", 8)}
    }}
{_call(waves, "last")}

{_call(update, "first")}
    for (size_t i = 1; i < n; ++i) {{
{_call(update, "interior", 8)}
    }}
}}
"""


def _check_spatial_contract(graph):
    # Check the fixed loop bounds before binding any reads.
    expected = {"reconstruct": (("left", "right"), {"q"}, {"predictor"}),
                "waves": (("left_wave", "right_wave"), {"left", "right"},
                          {"positive_speed", "negative_speed"}),
                "update": (("next",), {"q", "left", "right", "left_wave", "right_wave"},
                           {"scale", "velocity"})}
    for name, (outputs, fields, scalars) in expected.items():
        stage = graph.stage(name)
        if tuple(output.name for output in stage.outputs) != outputs:
            raise ValueError(f"Spatial driver output mismatch in {stage.name}")
        if {arg.name for arg in stage.inputs if arg.read is None} != scalars:
            raise ValueError(f"Spatial driver parameter mismatch in {stage.name}")
        for arg in stage.inputs:
            if arg.read is None:
                continue
            if (arg.read.field not in fields or name == "waves" and arg.read.offset == -1 or
                    name == "update" and arg.read.offset == 1):
                raise ValueError(f"Spatial driver read outside its loop bounds in {stage.name}:{arg.name}")


def render(graph):
    """Emit a single source file. Define CK_PULSE_MAIN to include the binary trace CLI."""
    pulse_graph.validate(graph)
    _check_spatial_contract(graph)
    plan = ("schedule", "step_plan", "retry_plan", "finish_plan")
    spatial = ("reconstruct", "waves", "update")
    # Plan driver arguments follow the stage's typed inputs, so input reordering
    # changes the helper's signature and call in tandem.
    calls = []
    arguments = {
        "schedule": {"n": "cfg->cells", "velocity": "cfg->velocity", "final_time": "cfg->final_time",
                     "target_cfl": "cfg->cfl"},
        "step_plan": {"dx": "schedule.dx", "steps": "steps", "velocity": "cfg->velocity",
                      "final_time": "cfg->final_time"},
        "retry_plan": {"c": "values.c", "steps": "steps"},
        "finish_plan": {"c": "values.c", "velocity": "cfg->velocity"},
    }
    for name in plan:
        args = ", ".join(arguments[name][arg.name] for arg in graph.stage(name).inputs)
        calls.append(f"pulse_eval_{name}({args})")
    driver = _PLAN_DRIVER
    for name, call in zip(plan, calls, strict=True):
        driver = driver.replace("@" + name.upper() + "@", call)
    return "\n".join((_HEADER, *(_plan_stage(graph.stage(name)) for name in plan),
                      *(_spatial_stage(graph.stage(name)) for name in spatial), _update(graph), driver, _MAIN))


_HEADER = """/* Generated from the Courant Kernel typed pulse graph. */
#include "wave1_internal.h"

#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

_Static_assert(CHAR_BIT == 8 && sizeof(double) == 8 && FLT_RADIX == 2 &&
               DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && DBL_MIN_EXP == -1021 &&
               FLT_EVAL_METHOD == 0, "pulse requires binary64 operations");

typedef struct {
    size_t steps;
    double dx, dt, scale, c, predictor, positive_speed, negative_speed;
} ck_pulse_plan_values;

"""

_PLAN_DRIVER = """/* Compare the exact product of the first two stored nonnegative doubles
 * with the third. No rounded binary64 product participates in the decision. */
static bool pulse_product_le(double a, double b, double limit)
{
    if (a == 0.0 || b == 0.0) {
        return true;
    }
    int ea, eb, ec;
    const uint64_t ma = (uint64_t)ldexp(frexp(a, &ea), 53);
    const uint64_t mb = (uint64_t)ldexp(frexp(b, &eb), 53);
    const uint64_t mc = (uint64_t)ldexp(frexp(limit, &ec), 53);
    const uint64_t mask = UINT64_C(0xffffffff);
    const uint64_t a0 = ma & mask, a1 = ma >> 32, b0 = mb & mask, b1 = mb >> 32;
    const uint64_t lo_base = a0 * b0;
    const uint64_t cross = a1 * b0 + a0 * b1;
    const uint64_t lo = lo_base + (cross << 32);
    const uint64_t hi = a1 * b1 + (cross >> 32) + (lo < lo_base);
    const bool full_width = hi >= (UINT64_C(1) << 41);
    const int product_exponent = ea + eb - (full_width ? 0 : 1);
    if (product_exponent != ec) {
        return product_exponent < ec;
    }
    const unsigned shift = full_width ? 53 : 52;
    const uint64_t limit_hi = mc >> (64 - shift);
    const uint64_t limit_lo = mc << shift;
    return hi < limit_hi || (hi == limit_hi && lo <= limit_lo);
}

static bool pulse_count_valid(double steps)
{
    return isfinite(steps) && steps >= 1.0 && steps <= 0x1p53 &&
           steps < (double)SIZE_MAX && floor(steps) == steps;
}

ck_wave1_status ck_pulse_plan_eval(const ck_wave1_config *cfg, ck_pulse_plan_values *out)
{
    if (cfg == NULL || out == NULL || fegetround() != FE_TONEAREST ||
        cfg->cells < 3 || cfg->cells > UINT64_C(9007199254740992) ||
        cfg->cells > (SIZE_MAX - sizeof(ck_wave1_plan)) / (6 * sizeof(double))) {
        return CK_WAVE1_INVALID;
    }
    if (!isfinite(cfg->length) || !isfinite(cfg->velocity) ||
        !isfinite(cfg->final_time) || !isfinite(cfg->cfl)) {
        return CK_WAVE1_NONFINITE;
    }
    if (cfg->length != 1.0 || cfg->final_time <= 0.0 || cfg->cfl <= 0.0 || cfg->cfl >= 1.0) {
        return CK_WAVE1_INVALID;
    }
    const pulse_schedule schedule = @SCHEDULE@;
    double steps = schedule.steps;
    if (!pulse_count_valid(steps) || !isfinite(schedule.dx) || schedule.dx <= 0.0) {
        return CK_WAVE1_INVALID;
    }
    pulse_step_plan values = @STEP_PLAN@;
    const pulse_retry_plan decision = @RETRY_PLAN@;
    if (decision.retry) {
        if (steps >= 0x1p53) {
            return CK_WAVE1_INVALID;
        }
        steps = decision.incremented_steps;
        if (!pulse_count_valid(steps)) {
            return CK_WAVE1_INVALID;
        }
        values = @STEP_PLAN@;
    }
    const double speed = fabs(cfg->velocity);
    if (!isfinite(values.dt) || values.dt <= 0.0 || !isfinite(values.scale) ||
        values.scale <= 0.0 || !(values.c >= 0.0 && values.c <= 1.0) ||
        !pulse_product_le(speed, values.dt, schedule.dx) ||
        !pulse_product_le(speed, values.scale, 1.0)) {
        return CK_WAVE1_INVALID;
    }
    const pulse_finish_plan finish = @FINISH_PLAN@;
    *out = (ck_pulse_plan_values){(size_t)steps, schedule.dx, values.dt, values.scale,
                                  values.c, finish.predictor, finish.positive_speed, finish.negative_speed};
    return CK_WAVE1_OK;
}

ck_wave1_status ck_pulse_plan_create(const ck_wave1_config *cfg, ck_wave1_plan **out)
{
    if (out == NULL) {
        return CK_WAVE1_INVALID;
    }
    *out = NULL;
    ck_pulse_plan_values values;
    const ck_wave1_status status = ck_pulse_plan_eval(cfg, &values);
    if (status != CK_WAVE1_OK) {
        return status;
    }

    const size_t n = cfg->cells;
    ck_wave1_plan *p = malloc(sizeof(*p) + 6 * n * sizeof(double));
    if (p == NULL) {
        return CK_WAVE1_ALLOC;
    }
    p->info = (ck_wave1_info){values.steps, values.dx, values.dt};
    p->n = n;
    p->velocity = cfg->velocity;
    p->positive_speed = values.positive_speed;
    p->negative_speed = values.negative_speed;
    p->scale = values.scale;
    p->predictor = values.predictor;
    p->update = ck_pulse_update;
    p->left = p->storage;
    p->right = p->left + n;
    p->left_wave = p->right + n;
    p->right_wave = p->left_wave + n;
    p->work[0] = p->right_wave + n;
    p->work[1] = p->work[0] + n;
    *out = p;
    return CK_WAVE1_OK;
}
"""

_MAIN = r"""#ifdef CK_PULSE_MAIN
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

static bool pulse_parse_count(const char *text, size_t *count)
{
    char *end;
    errno = 0;
    const uintmax_t value = strtoumax(text, &end, 10);
    if (text[0] < '0' || text[0] > '9' || text == end || *end != '\0' || errno || value > SIZE_MAX) {
        return false;
    }
    *count = (size_t)value;
    return true;
}

static bool pulse_parse_double(const char *text, double *value)
{
    char *end;
    errno = 0;
    const double parsed = strtod(text, &end);
    if (text == end || *end != '\0' || !isfinite(parsed) || (parsed == 0.0 && errno == ERANGE)) {
        return false;
    }
    *value = parsed;
    return true;
}

static bool pulse_read_field(FILE *file, size_t n, double *field)
{
    for (size_t i = 0; i < n; ++i) {
        unsigned char bytes[8];
        if (fread(bytes, 1, sizeof(bytes), file) != sizeof(bytes)) {
            return false;
        }
        uint64_t bits = 0;
        for (unsigned j = 0; j < 8; ++j) {
            bits |= (uint64_t)bytes[j] << (8 * j);
        }
        memcpy(&field[i], &bits, sizeof(bits));
        if (!isfinite(field[i])) {
            return false;
        }
    }
    return fgetc(file) == EOF && !ferror(file);
}

static bool pulse_write_field(FILE *file, size_t n, const double *field)
{
    for (size_t i = 0; i < n; ++i) {
        uint64_t bits;
        memcpy(&bits, &field[i], sizeof(bits));
        unsigned char bytes[8];
        for (unsigned j = 0; j < 8; ++j) {
            bytes[j] = (unsigned char)(bits >> (8 * j));
        }
        if (fwrite(bytes, 1, sizeof(bytes), file) != sizeof(bytes)) {
            return false;
        }
    }
    return true;
}

int main(int argc, char **argv)
{
    ck_wave1_config cfg = {.length = 1.0};
    if (argc != 7 || !pulse_parse_count(argv[1], &cfg.cells) ||
        !pulse_parse_double(argv[2], &cfg.velocity) || !pulse_parse_double(argv[3], &cfg.final_time) ||
        !pulse_parse_double(argv[4], &cfg.cfl)) {
        fputs("usage: pulse N VELOCITY T TARGET INITIAL.bin TRACE.bin\n", stderr);
        return EXIT_FAILURE;
    }

    ck_pulse_plan_values values;
    ck_wave1_plan *plan;
    if (ck_pulse_plan_eval(&cfg, &values) != CK_WAVE1_OK || ck_pulse_plan_create(&cfg, &plan) != CK_WAVE1_OK) {
        fputs("invalid pulse plan or allocation failure\n", stderr);
        return EXIT_FAILURE;
    }

    const size_t n = cfg.cells;
    double *field = malloc(n * sizeof(double));
    double *next = malloc(n * sizeof(double));
    FILE *input = fopen(argv[5], "rb");
    bool ok = input != NULL && field != NULL && next != NULL && pulse_read_field(input, n, field);
    if (input != NULL && fclose(input) != 0) {
        ok = false;
    }
    FILE *trace = ok ? fopen(argv[6], "wbx") : NULL;
    if (trace != NULL) {
        ok = pulse_write_field(trace, n, field);
        for (size_t k = 0; ok && k < values.steps; ++k) {
            ok = ck_wave1_step(plan, field, next) == CK_WAVE1_OK && pulse_write_field(trace, n, next);
            double *old = field;
            field = next;
            next = old;
        }
        if (fclose(trace) != 0) {
            ok = false;
        }
        if (!ok) {
            (void)remove(argv[6]);
        }
    } else {
        ok = false;
    }

    free(next);
    free(field);
    ck_wave1_plan_destroy(plan);
    if (!ok) {
        fputs("could not read the field or write the pulse trace\n", stderr);
        return EXIT_FAILURE;
    }
    printf("%zu %a %a %a %a %a %a %a\n", values.steps, values.dx, values.dt, values.scale,
           values.c, values.predictor, values.positive_speed, values.negative_speed);
    return EXIT_SUCCESS;
}
#endif
"""
