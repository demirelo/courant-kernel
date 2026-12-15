#include "public_adapter.h"

#include <float.h>
#include <math.h>

#ifndef CK_AD3_PIN
#error "verified public pin required"
#endif
#ifndef CK_AD3_PIN_PREFIX
#error "public C symbol prefix required"
#endif
#ifndef CK_AD3_TAG
#error "unique public-adapter tag required"
#endif
#if CK_AD3_DIM < 1 || CK_AD3_DIM > 3
#error "unsupported public pin dimension"
#endif
#ifndef CK_AD3_ISOTROPIC
#error "coefficient layout required"
#endif

#define JOIN_RAW(a, b) a ## b
#define JOIN(a, b) JOIN_RAW(a, b)
#define PUBLIC(name) JOIN(JOIN(JOIN(ck_ad3_public_, CK_AD3_TAG), _), name)
#define PIN(name) JOIN(JOIN(CK_AD3_PIN_PREFIX, _), name)
#define main PUBLIC(pin_main)
#include CK_AD3_PIN
#undef main

enum { face_sites = 4 * CK_AD3_DIM - 2 };

typedef struct {
    PIN(parameters) parameters;
    PIN(coordinates) nodes[CK_AD3_DIM][face_sites];
    double scale;
} public_context;

typedef struct {
    PIN(centered_diffusion_interface_gradient) gradient;
    PIN(flux) left, right;
    PIN(diffusive_flux) diffusion;
} public_face;

static int compatible_shape(const ck_ad3_config *cfg)
{
#if CK_AD3_ISOTROPIC
    for (int i = 0; i < CK_AD3_DIM; ++i)
        for (int j = 0; j < CK_AD3_DIM; ++j)
            if (cfg->D[3 * i + j] != (i == j ? cfg->D[0] : 0.0))
                return 0;
#else
    (void)cfg;
#endif
    return 1;
}

static PIN(coordinates) point(const double p[3])
{
    return (PIN(coordinates)){.x = p[0],
#if CK_AD3_DIM > 1
                             .y = p[1],
#endif
#if CK_AD3_DIM > 2
                             .z = p[2],
#endif
    };
}

static public_context prepare(const ck_ad3_config *cfg)
{
    const double h = 1.0 / (double)cfg->n;
    public_context out = {.scale = cfg->dt / h};
    out.parameters = (PIN(parameters)){
#if CK_AD3_DIM == 1
        .a = cfg->a[0],
#else
        .ax = cfg->a[0], .ay = cfg->a[1],
#if CK_AD3_DIM == 3
        .az = cfg->a[2],
#endif
#endif
#if CK_AD3_ISOTROPIC
        .D = cfg->D[0],
#else
        .Dxx = cfg->D[0],
#if CK_AD3_DIM > 1
        .Dxy = cfg->D[1], .Dyx = cfg->D[3], .Dyy = cfg->D[4],
#endif
#if CK_AD3_DIM > 2
        .Dxz = cfg->D[2], .Dyz = cfg->D[5], .Dzx = cfg->D[6], .Dzy = cfg->D[7], .Dzz = cfg->D[8],
#endif
#endif
    };
    for (int axis = 0; axis < CK_AD3_DIM; ++axis) {
        double p[3] = {0.0, 0.0, 0.0};
        out.nodes[axis][0] = point(p);
        p[axis] = h;
        out.nodes[axis][1] = point(p);
        int next = 2;
        for (int tangent = 0; tangent < CK_AD3_DIM; ++tangent) {
            if (tangent == axis)
                continue;
            for (int side = 0; side < 2; ++side) {
                p[axis] = side ? h : 0.0;
                p[tangent] = -h;
                out.nodes[axis][next++] = point(p);
                p[tangent] = h;
                out.nodes[axis][next++] = point(p);
            }
            p[tangent] = 0.0;
        }
    }
    return out;
}

#define AD3_NORMAL &c[0], &c[1], &u[0], &u[1]
#define AD3_TRANSVERSE_0 &c[2], &c[3], &c[4], &c[5], &u[2], &u[3], &u[4], &u[5]
#define AD3_TRANSVERSE_1 &c[6], &c[7], &c[8], &c[9], &u[6], &u[7], &u[8], &u[9]

static inline public_face evaluate_face(const public_context *ctx, int axis, const double *s)
{
    const PIN(coordinates) *c = ctx->nodes[axis];
    const PIN(parameters) *p = &ctx->parameters;
    PIN(state) u[face_sites];
    for (int site = 0; site < face_sites; ++site)
        u[site].f = s[site];
    public_face out = {
        .gradient = {.interface_f_x = NAN,
#if CK_AD3_DIM > 1
                     .interface_f_y = NAN,
#endif
#if CK_AD3_DIM > 2
                     .interface_f_z = NAN,
#endif
        },
        .left = {.flux_f = NAN}, .right = {.flux_f = NAN},
        .diffusion = {.diffusive_flux_f = NAN},
    };
    switch (axis) {
    case 0:
        PIN(centered_diffusion_x_interface_gradient)(
            AD3_NORMAL,
#if CK_AD3_DIM > 1
            AD3_TRANSVERSE_0,
#endif
#if CK_AD3_DIM > 2
            AD3_TRANSVERSE_1,
#endif
            p, &out.gradient);
        break;
#if CK_AD3_DIM > 1
    case 1:
        PIN(centered_diffusion_y_interface_gradient)(
            AD3_TRANSVERSE_0, AD3_NORMAL,
#if CK_AD3_DIM > 2
            AD3_TRANSVERSE_1,
#endif
            p, &out.gradient);
        break;
#endif
#if CK_AD3_DIM > 2
    default:
        PIN(centered_diffusion_z_interface_gradient)(AD3_TRANSVERSE_0, AD3_TRANSVERSE_1, AD3_NORMAL,
                                                     p, &out.gradient);
        break;
#endif
    }
    PIN(gradient) gradient = {.f_x = out.gradient.interface_f_x,
#if CK_AD3_DIM > 1
                             .f_y = out.gradient.interface_f_y,
#endif
#if CK_AD3_DIM > 2
                             .f_z = out.gradient.interface_f_z,
#endif
    };
#define EVAL_AXIS(axis_name) \
    PIN(JOIN(axis_name, _flux))(&c[0], p, &u[0], &out.left); \
    PIN(JOIN(axis_name, _flux))(&c[1], p, &u[1], &out.right); \
    PIN(JOIN(axis_name, _diffusive_flux))(&c[0], p, &u[0], &gradient, &out.diffusion)
    switch (axis) {
    case 0: EVAL_AXIS(x); break;
#if CK_AD3_DIM > 1
    case 1: EVAL_AXIS(y); break;
#endif
#if CK_AD3_DIM > 2
    default: EVAL_AXIS(z); break;
#endif
    }
#undef EVAL_AXIS
    return out;
}

ck_ad3_status PUBLIC(face)(const ck_ad3_config *cfg, int axis, const double *states, double *out)
{
    if (!cfg || cfg->n < 4 || axis < 0 || axis >= CK_AD3_DIM || !states || !out)
        return CK_AD3_INVALID;
    if (!compatible_shape(cfg))
        return CK_AD3_TENSOR;
    for (int i = 0; i < face_sites; ++i)
        if (!isfinite(states[i]))
            return CK_AD3_NONFINITE;
    public_context ctx = prepare(cfg);
    if (!PIN(parameters_valid)(&ctx.parameters))
        return CK_AD3_TENSOR;
    public_face value = evaluate_face(&ctx, axis, states);
    double result[] = {value.gradient.interface_f_x,
#if CK_AD3_DIM > 1
                       value.gradient.interface_f_y,
#endif
#if CK_AD3_DIM > 2
                       value.gradient.interface_f_z,
#endif
                       value.left.flux_f, value.right.flux_f, value.diffusion.diffusive_flux_f};
    for (int k = 0; k < CK_AD3_DIM + 3; ++k)
        if (!isfinite(result[k]))
            return CK_AD3_NONFINITE;
    for (int k = 0; k < CK_AD3_DIM + 3; ++k)
        out[k] = result[k];
    return CK_AD3_OK;
}

#if CK_AD3_DIM == 3

static inline double net(const public_context *ctx, int axis, const double *values)
{
    public_face f = evaluate_face(ctx, axis, values);
    return f.diffusion.diffusive_flux_f - (0.5 * f.left.flux_f + 0.5 * f.right.flux_f);
}

static size_t wrap_next(size_t i, size_t n) { return i + 1 == n ? 0 : i + 1; }
static size_t wrap_prev(size_t i, size_t n) { return i ? i - 1 : n - 1; }

static void raw_rhs(const ck_ad3_config *cfg, const double *input, double *delta, void *data)
{
    const public_context *ctx = data;
    size_t n = cfg->n, plane = n * n;
    size_t cells = n * plane;
    for (size_t i = 0; i < cells; ++i)
        delta[i] = 0.0;
    for (size_t z = 0; z < n; ++z)
        for (size_t y = 0; y < n; ++y)
            for (size_t x = 0; x < n; ++x) {
                size_t pos[] = {x, y * n, z * plane};
                size_t low[] = {wrap_prev(x, n), wrap_prev(y, n) * n, wrap_prev(z, n) * plane};
                size_t high[] = {wrap_next(x, n), wrap_next(y, n) * n, wrap_next(z, n) * plane};
                size_t cell = pos[0] + pos[1] + pos[2];
                for (int axis = 0; axis < 3; ++axis) {
                    size_t right = (cell - pos[axis]) + high[axis];
                    double s[face_sites] = {input[cell], input[right]};
                    int i = 2;
                    for (int t = 0; t < 3; ++t) {
                        if (t == axis) continue;
                        size_t left_base = cell - pos[t];
                        size_t right_base = right - pos[t];
                        s[i++] = input[left_base + low[t]];
                        s[i++] = input[left_base + high[t]];
                        s[i++] = input[right_base + low[t]];
                        s[i++] = input[right_base + high[t]];
                    }
                    double transfer = net(ctx, axis, s) * ctx->scale;
                    delta[cell] += transfer;
                    delta[right] -= transfer;
                }
            }
}

static int offset_index(const int p[3])
{
    return (p[2] + 1) * 9 + (p[1] + 1) * 3 + p[0] + 1;
}

static double take_impulse(const int p[3], const int impulse[3])
{
    return p[0] == impulse[0] && p[1] == impulse[1] && p[2] == impulse[2] ? 1.0 : 0.0;
}

static void impulse_face(int axis, int left_shift, const int impulse[3], double *values)
{
    int p[3] = {0, 0, 0};
    p[axis] = left_shift;
    values[0] = take_impulse(p, impulse);
    ++p[axis];
    values[1] = take_impulse(p, impulse);
    int site = 2;
    for (int tangent = 0; tangent < 3; ++tangent) {
        if (tangent == axis)
            continue;
        for (int side = 0; side < 2; ++side) {
            p[axis] = left_shift + side;
            p[tangent] = -1;
            values[site++] = take_impulse(p, impulse);
            p[tangent] = 1;
            values[site++] = take_impulse(p, impulse);
        }
        p[tangent] = 0;
    }
}

static ck_ad3_status probe_row(const ck_ad3_config *cfg, ck_ad3_row *row, void *accounting)
{
    if (!compatible_shape(cfg))
        return CK_AD3_TENSOR;
    const public_context ctx = prepare(cfg);
    if (!PIN(parameters_valid)(&ctx.parameters))
        return CK_AD3_TENSOR;
    size_t *impulses = accounting;
    double response[27], magnitude = 0.0, constant = 0.0;
    for (int z = -1; z <= 1; ++z)
        for (int y = -1; y <= 1; ++y)
            for (int x = -1; x <= 1; ++x) {
                const int impulse[3] = {x, y, z};
                double sum = 0.0;
                for (int axis = 0; axis < 3; ++axis) {
                    double l[face_sites], r[face_sites];
                    impulse_face(axis, -1, impulse, l);
                    impulse_face(axis, 0, impulse, r);
                    sum += net(&ctx, axis, r) - net(&ctx, axis, l);
                }
                double value = sum * ctx.scale;
                if (impulses)
                    ++*impulses;
                if (!isfinite(value))
                    return CK_AD3_NONFINITE;
                if (x && y && z && value != 0.0)
                    return CK_AD3_INVALID;
                response[offset_index(impulse)] = value;
                magnitude += fabs(value);
                constant += value;
            }
    double slack = 64.0 * DBL_EPSILON * magnitude;
    if (!isfinite(magnitude) || fabs(constant) > slack)
        return CK_AD3_INVALID;
    row->center = response[13];
    for (int i = 0; i < 3; ++i) {
        int p[3] = {0, 0, 0};
        p[i] = -1;
        row->minus[i] = response[offset_index(p)];
        p[i] = 1;
        row->plus[i] = response[offset_index(p)];
    }
    int cross = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = i + 1; j < 3; ++j) {
            int p[3] = {0, 0, 0};
            p[i] = p[j] = 1;
            double pp = response[offset_index(p)];
            p[j] = -1;
            double pm = response[offset_index(p)];
            p[i] = -1;
            double mm = response[offset_index(p)];
            p[j] = 1;
            double mp = response[offset_index(p)];
            if (fabs(pp - mm) > slack || fabs(pp + pm) > slack || fabs(pp + mp) > slack)
                return CK_AD3_INVALID;
            row->cross[cross++] = 0.25 * ((pp + mm) - (pm + mp));
        }
    return CK_AD3_OK;
}

ck_ad3_status PUBLIC(probe)(const ck_ad3_config *cfg, ck_ad3_row *row, size_t *impulses)
{
    if (impulses)
        *impulses = 0;
    if (!cfg || !row || cfg->n < 4)
        return CK_AD3_INVALID;
    return probe_row(cfg, row, impulses);
}

ck_ad3_status PUBLIC(raw_delta)(const ck_ad3_config *cfg, const double *input, double *delta)
{
    if (!cfg || !input || !delta || cfg->n < 4 || cfg->n > 256)
        return CK_AD3_INVALID;
    if (!compatible_shape(cfg))
        return CK_AD3_TENSOR;
    public_context ctx = prepare(cfg);
    raw_rhs(cfg, input, delta, &ctx);
    size_t cells = cfg->n * cfg->n * cfg->n;
    for (size_t i = 0; i < cells; ++i)
        if (!isfinite(delta[i]))
            return CK_AD3_NONFINITE;
    return CK_AD3_OK;
}

ck_ad3_status PUBLIC(raw_solve)(const ck_ad3_config *cfg, const double *input, double *out, ck_ad3_stats *stats)
{
    if (!cfg || cfg->n < 4)
        return CK_AD3_INVALID;
    if (!compatible_shape(cfg))
        return CK_AD3_TENSOR;
    public_context ctx = prepare(cfg);
    return ck_ad3_solve_repeated_with(cfg, input, out, stats, raw_rhs, &ctx);
}

ck_ad3_status PUBLIC(solve_counted)(const ck_ad3_config *cfg, const double *input, double *out,
                                    ck_ad3_stats *stats, size_t *impulses)
{
    if (impulses)
        *impulses = 0;
    return ck_ad3_solve_repeated_row_with(cfg, input, out, stats, probe_row, impulses);
}

ck_ad3_status PUBLIC(solve)(const ck_ad3_config *cfg, const double *input, double *out, ck_ad3_stats *stats)
{
    return PUBLIC(solve_counted)(cfg, input, out, stats, NULL);
}
#endif
