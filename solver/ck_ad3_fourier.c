#include "ck_ad3_internal.h"

#include <math.h>
#include <stdbool.h>
#include <stdlib.h>

enum { MAX_N = 256, BLOCK = 4 };

typedef struct { double re, im; } complex_value;
typedef struct { double sine, half_squared; } wave;
typedef struct {
    complex_value roots[MAX_N / 2];
    wave modes[MAX_N];
    size_t reversal[MAX_N];
} basis;

static inline complex_value multiply(complex_value a, complex_value b)
{
    return (complex_value){a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}

static void prepare_basis(size_t n, basis *b)
{
    const size_t half = n / 2, quarter = n / 4;
    const double turns = 0x1.921fb54442d18p+2 / (double)n;
    b->roots[0] = (complex_value){1, 0};
    b->roots[quarter] = (complex_value){0, -1};
    b->modes[0] = (wave){0, 0};
    b->modes[quarter] = (wave){1, 0.5};
    b->modes[half] = (wave){0, 1};
    b->modes[3 * quarter] = (wave){-1, 0.5};
    for (size_t k = 1; k < quarter; ++k) {
        const double angle = turns * (double)k;
        const double re = cos(angle), im = sin(angle);
        const double low = 0.5 * (1 - re);
        b->roots[k] = (complex_value){re, -im};
        b->roots[half - k] = (complex_value){-re, -im};
        b->modes[k] = (wave){im, low};
        b->modes[n - k] = (wave){-im, low};
        b->modes[half - k] = (wave){im, 1 - low};
        b->modes[half + k] = (wave){-im, 1 - low};
    }
    b->reversal[0] = 0;
    for (size_t k = 1; k < n; ++k) {
        b->reversal[k] = (b->reversal[k >> 1] >> 1) | ((k & 1) * half);
    }
}

static void fft_line(size_t n, const basis *b, complex_value *line, bool inverse)
{
    for (size_t i = 0; i < n; ++i) {
        const size_t other = b->reversal[i];
        if (other > i) {
            const complex_value old = line[i];
            line[i] = line[other];
            line[other] = old;
        }
    }
    const double sign = inverse ? -1 : 1;
    for (size_t half = 1; half < n; half *= 2) {
        const size_t length = 2 * half, stride = n / length;
        for (size_t base = 0; base < n; base += length) {
            const complex_value even = line[base], odd = line[base + half];
            line[base] = (complex_value){even.re + odd.re, even.im + odd.im};
            line[base + half] = (complex_value){even.re - odd.re, even.im - odd.im};
            for (size_t t = 1; t < half; ++t) {
                const size_t i = base + t, j = i + half;
                const complex_value a = line[i];
                complex_value root = b->roots[t * stride];
                root.im *= sign;
                const complex_value rotated = multiply(root, line[j]);
                line[i] = (complex_value){a.re + rotated.re, a.im + rotated.im};
                line[j] = (complex_value){a.re - rotated.re, a.im - rotated.im};
            }
        }
    }
}

static void fft_strided(size_t n, const basis *b, size_t stride, complex_value *data,
                        size_t columns, bool inverse)
{
    complex_value line[BLOCK][MAX_N];
    for (size_t at = 0; at < columns; at += BLOCK) {
        for (size_t i = 0; i < n; ++i) {
            for (size_t lane = 0; lane < BLOCK; ++lane) {
                line[lane][i] = data[at + i * stride + lane];
            }
        }
        for (size_t lane = 0; lane < BLOCK; ++lane) {
            fft_line(n, b, line[lane], inverse);
        }
        for (size_t i = 0; i < n; ++i) {
            for (size_t lane = 0; lane < BLOCK; ++lane) {
                data[at + i * stride + lane] = line[lane][i];
            }
        }
    }
}

static void fft_cube(size_t n, size_t cells, const basis *b, complex_value *data, bool inverse)
{
    const size_t plane = n * n;
    for (size_t at = 0; at < cells; at += n) {
        fft_line(n, b, data + at, inverse);
    }
    for (size_t at = 0; at < cells; at += plane) {
        fft_strided(n, b, n, data + at, n, inverse);
    }
    fft_strided(n, b, plane, data, plane, inverse);
}

static inline complex_value rk3(complex_value z)
{
    const complex_value inner = {0.5 + z.re / 6, z.im / 6};
    complex_value middle = multiply(z, inner);
    middle.re += 1;
    complex_value value = multiply(z, middle);
    value.re += 1;
    return value;
}

static inline complex_value binary_power(complex_value base, size_t exponent)
{
    complex_value product = {1, 0};
    while (exponent > 1) {
        if (exponent & 1) {
            product = multiply(product, base);
        }
        base = multiply(base, base);
        exponent >>= 1;
    }
    return multiply(product, base);
}

static void scale_modes(size_t n, size_t steps, double normalization, const basis *b, const ck_ad3_scaled *s,
                        complex_value *data)
{
    for (size_t z = 0; z < n; ++z) {
        const wave wz = b->modes[z];
        for (size_t y = 0; y < n; ++y) {
            const wave wy = b->modes[y];
            const double yz_diff = 4 * (s->diffusion[1] * wy.half_squared + s->diffusion[2] * wz.half_squared) +
                                   s->mixed[2] * wy.sine * wz.sine;
            const double xy_xz = s->mixed[0] * wy.sine + s->mixed[1] * wz.sine;
            const double yz_adv = s->advection[1] * wy.sine + s->advection[2] * wz.sine;
            complex_value *line = data + (z * n + y) * n;
            for (size_t x = 0; x < n; ++x) {
                const wave wx = b->modes[x];
                const double re = -(yz_diff + 4 * s->diffusion[0] * wx.half_squared + xy_xz * wx.sine);
                const double im = -(yz_adv + s->advection[0] * wx.sine);
                const complex_value gain = binary_power(rk3((complex_value){re, im}), steps);
                const complex_value mode = multiply(line[x], gain);
                line[x] = (complex_value){normalization * mode.re, normalization * mode.im};
            }
        }
    }
}

ck_ad3_status ck_ad3_run_fourier(const ck_ad3_config *config, size_t cells, const ck_ad3_scaled *scaled,
                                const double *initial, double *out, ck_ad3_stats *stats)
{
    complex_value *data = malloc(cells * sizeof(*data));
    if (data == NULL) {
        return CK_AD3_ALLOC;
    }
    stats->executed = CK_AD3_FOURIER;
    basis b;
    prepare_basis(config->n, &b);
    for (size_t i = 0; i < cells; ++i) {
        data[i] = (complex_value){initial[i], 0};
    }
    fft_cube(config->n, cells, &b, data, false);
    ++stats->forward_ffts;
    scale_modes(config->n, config->steps, 1.0 / (double)cells, &b, scaled, data);
    stats->powered_modes = cells;
    fft_cube(config->n, cells, &b, data, true);
    ++stats->inverse_ffts;
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(data[i].re) || !isfinite(data[i].im)) {
            free(data);
            return CK_AD3_NONFINITE;
        }
    }
    for (size_t i = 0; i < cells; ++i) {
        out[i] = data[i].re;
    }
    free(data);
    stats->steps = config->steps;
    return CK_AD3_OK;
}
