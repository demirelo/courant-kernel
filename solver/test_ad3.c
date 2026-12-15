#ifdef NDEBUG
#error "This test requires assertions"
#endif

#include "ck_ad3_internal.h"

#include <assert.h>
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { N = 8, CELLS = N * N * N };
static const double two_pi = 0x1.921fb54442d18p+2;

static ck_ad3_config configuration(size_t n, size_t steps)
{
    return (ck_ad3_config){
        n, steps, 0.001, {0.73, -0.21, 0.13},
        {0.10, 0.015, -0.015, 0.005, 0.12, 0.012, -0.003, 0.010, 0.08},
    };
}

static double complex amplification(const ck_ad3_config *cfg, const int k[3])
{
    const double n = (double)cfg->n;
    double sine[3], real = 0, imag = 0;
    for (size_t i = 0; i < 3; ++i) {
        const double angle = two_pi * k[i] / n;
        sine[i] = sin(angle);
        real += 2 * n * n * cfg->D[4 * i] * (cos(angle) - 1);
        imag -= n * cfg->a[i] * sine[i];
    }
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = i + 1; j < 3; ++j) {
            real -= n * n * (cfg->D[3 * i + j] + cfg->D[3 * j + i]) * sine[i] * sine[j];
        }
    }
    const double complex z = cfg->dt * (real + I * imag);
    const double complex r = 1 + z + z * z / 2 + z * z * z / 6;
    double complex result = 1;
    for (size_t step = 0; step < cfg->steps; ++step) {
        result *= r;
    }
    return result;
}

static void mode_case(ck_ad3_config cfg, unsigned mask, const int wave[3], double magnitude)
{
    if (!(mask & 1)) {
        cfg.D[1] = cfg.D[3] = 0;
    }
    if (!(mask & 2)) {
        cfg.D[2] = cfg.D[6] = 0;
    }
    if (!(mask & 4)) {
        cfg.D[5] = cfg.D[7] = 0;
    }
    double initial[CELLS], repeated[CELLS], fft[CELLS], expected[CELLS];
    const double complex factor = amplification(&cfg, wave);
    for (size_t z = 0; z < N; ++z) {
        for (size_t y = 0; y < N; ++y) {
            for (size_t x = 0; x < N; ++x) {
                const size_t at = (z * N + y) * N + x;
                const double phase = two_pi * ((double)x * wave[0] + (double)y * wave[1] + (double)z * wave[2]) / N;
                initial[at] = magnitude * (0.375 + cos(phase));
                expected[at] = magnitude * (0.375 + creal(factor) * cos(phase) - cimag(factor) * sin(phase));
            }
        }
    }
    ck_ad3_stats direct, spectral;
    assert(ck_ad3_solve(&cfg, CK_AD3_REPEAT, initial, repeated, &direct) == CK_AD3_OK);
    assert(ck_ad3_solve(&cfg, CK_AD3_FOURIER, initial, fft, &spectral) == CK_AD3_OK);
    assert(direct.steps == cfg.steps && direct.executed == CK_AD3_REPEAT && direct.dt == cfg.dt);
    assert(direct.rhs_evaluations == 3 * cfg.steps && direct.forward_ffts == 0 && direct.inverse_ffts == 0);
    assert(spectral.steps == cfg.steps && spectral.executed == CK_AD3_FOURIER && spectral.dt == cfg.dt);
    assert(spectral.rhs_evaluations == 0 && spectral.forward_ffts == 1 && spectral.inverse_ffts == 1);
    assert(spectral.powered_modes == CELLS && direct.powered_modes == 0);
    for (size_t i = 0; i < CELLS; ++i) {
        assert(fabs((expected[i] - repeated[i]) / magnitude) < 1e-12);
        assert(fabs((expected[i] - fft[i]) / magnitude) < 1e-12);
    }
}

static void overlap_and_policy(void)
{
    ck_ad3_config cfg = configuration(N, 4);
    double initial[CELLS], overlap[CELLS + 1], expected[CELLS], automatic[CELLS];
    ck_ad3_stats stats;
    for (size_t i = 0; i < CELLS; ++i) {
        initial[i] = ((double)((i * 113) % 181) - 90.0) / 90;
    }
    for (ck_ad3_policy policy = CK_AD3_REPEAT; policy <= CK_AD3_FOURIER; ++policy) {
        assert(ck_ad3_solve(&cfg, policy, initial, expected, &stats) == CK_AD3_OK);
        memcpy(overlap, initial, sizeof(initial));
        assert(ck_ad3_solve(&cfg, policy, overlap, overlap, &stats) == CK_AD3_OK);
        assert(memcmp(overlap, expected, sizeof(expected)) == 0);
        memcpy(overlap, initial, sizeof(initial));
        assert(ck_ad3_solve(&cfg, policy, overlap, overlap + 1, &stats) == CK_AD3_OK);
        assert(memcmp(overlap + 1, expected, sizeof(expected)) == 0);
        memcpy(overlap + 1, initial, sizeof(initial));
        assert(ck_ad3_solve(&cfg, policy, overlap + 1, overlap, &stats) == CK_AD3_OK);
        assert(memcmp(overlap, expected, sizeof(expected)) == 0);
    }
    assert(ck_ad3_solve(&cfg, CK_AD3_AUTO, initial, automatic, &stats) == CK_AD3_OK);
    assert(stats.executed == CK_AD3_REPEAT && stats.reason == CK_AD3_REASON_COST && stats.auto_threshold == 30);
    assert(ck_ad3_solve(&cfg, CK_AD3_REPEAT, initial, expected, &stats) == CK_AD3_OK);
    assert(memcmp(automatic, expected, sizeof(expected)) == 0);
    cfg.steps = 64;
    assert(ck_ad3_solve(&cfg, CK_AD3_AUTO, initial, automatic, &stats) == CK_AD3_OK);
    assert(stats.executed == CK_AD3_FOURIER && stats.reason == CK_AD3_REASON_AUTO_FOURIER);
    assert(ck_ad3_solve(&cfg, CK_AD3_FOURIER, initial, expected, &stats) == CK_AD3_OK);
    assert(memcmp(automatic, expected, sizeof(expected)) == 0);
    cfg.n = 5;
    assert(ck_ad3_solve(&cfg, CK_AD3_AUTO, initial, automatic, &stats) == CK_AD3_OK);
    assert(stats.executed == CK_AD3_REPEAT && stats.reason == CK_AD3_REASON_GRID);
    assert(ck_ad3_solve(&cfg, CK_AD3_FOURIER, initial, expected, &stats) == CK_AD3_INELIGIBLE);
    assert(stats.reason == CK_AD3_REASON_GRID);
}

static void rejection(void)
{
    double initial[CELLS] = {0}, output[CELLS];
    for (size_t i = 0; i < CELLS; ++i) {
        output[i] = -27;
    }
    ck_ad3_stats stats;
    const ck_ad3_config valid = configuration(N, 3);
    assert(ck_ad3_solve(NULL, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_INVALID);
    assert(ck_ad3_solve(&valid, CK_AD3_REPEAT, NULL, output, &stats) == CK_AD3_INVALID);
    assert(ck_ad3_solve(&valid, CK_AD3_REPEAT, initial, NULL, &stats) == CK_AD3_INVALID);
    assert(ck_ad3_solve(&valid, CK_AD3_REPEAT, initial, output, NULL) == CK_AD3_INVALID);
    assert(ck_ad3_solve(&valid, (ck_ad3_policy)9, initial, output, &stats) == CK_AD3_INVALID);
    ck_ad3_config bad = valid;
    bad.n = 3;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_INVALID);
    bad.n = SIZE_MAX;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_OVERFLOW);
    bad.n = 257;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_WORK_LIMIT);
    bad = valid;
    bad.steps = 0;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_INVALID);
    bad.steps = SIZE_MAX;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_OVERFLOW);
    bad.steps = (UINT32_C(1) << 24) + 1;
    assert(ck_ad3_solve(&bad, CK_AD3_FOURIER, initial, output, &stats) == CK_AD3_WORK_LIMIT);
    bad.steps -= 1;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_WORK_LIMIT);
    bad = valid;
    bad.D[0] = -0.1;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_TENSOR);
    bad = valid;
    bad.D[1] = 1;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_TENSOR);
    bad = valid;
    bad.D[8] = NAN;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_NONFINITE);
    bad = valid;
    bad.dt = 1;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_STABILITY);
    bad.dt = INFINITY;
    assert(ck_ad3_solve(&bad, CK_AD3_REPEAT, initial, output, &stats) == CK_AD3_NONFINITE);
    for (ck_ad3_policy policy = CK_AD3_AUTO; policy <= CK_AD3_FOURIER; ++policy) {
        initial[0] = DBL_MAX;
        assert(ck_ad3_solve(&valid, policy, initial, output, &stats) == CK_AD3_NONFINITE);
        initial[0] = NAN;
        assert(ck_ad3_solve(&valid, policy, initial, output, &stats) == CK_AD3_NONFINITE);
    }
    for (size_t i = 0; i < CELLS; ++i) {
        assert(output[i] == -27);
    }
}

static void injected_rhs(const ck_ad3_config *config, const double *input, double *delta, void *context)
{
    (void)input;
    ++*(size_t *)context;
    const size_t cells = config->n * config->n * config->n;
    for (size_t i = 0; i < cells; ++i) {
        delta[i] = NAN;
    }
}

static ck_ad3_status build_ref(const ck_ad3_config *config, ck_ad3_row *row, void *context)
{
    ++*(size_t *)context;
    const double n = (double)config->n;
    const unsigned xpair[3] = {1, 2, 5}, ypair[3] = {3, 6, 7};
    for (size_t i = 0; i < 3; ++i) {
        const double diffusion = config->dt * config->D[4 * i] * n * n;
        const double advection = config->dt * config->a[i] * n * 0.5;
        row->center -= 2 * diffusion;
        row->minus[i] = diffusion + advection;
        row->plus[i] = diffusion - advection;
        row->cross[i] = config->dt * (config->D[xpair[i]] + config->D[ypair[i]]) * n * n * 0.25;
    }
    return CK_AD3_OK;
}

static void alternate_callbacks(void)
{
    ck_ad3_stats stats;
    ck_ad3_config cfg = configuration(4, 5);
    double initial[64] = {0}, expected[64], result[64];
    initial[0] = 1;
    assert(ck_ad3_solve(&cfg, CK_AD3_REPEAT, initial, expected, &stats) == CK_AD3_OK);
    size_t calls = 0;
    assert(ck_ad3_solve_repeated_row_with(&cfg, initial, result, &stats, build_ref, &calls) == CK_AD3_OK);
    assert(calls == 1 && stats.rhs_evaluations == 3 * cfg.steps);
    for (size_t i = 0; i < 64; ++i) {
        assert(fabs(result[i] - expected[i]) < 1e-14);
        result[i] = -23;
    }
    calls = 0;
    assert(ck_ad3_solve_repeated_with(&cfg, initial, result, &stats, injected_rhs, &calls) == CK_AD3_NONFINITE);
    assert(calls == 3 * cfg.steps && stats.rhs_evaluations == calls);
    for (size_t i = 0; i < 64; ++i) {
        assert(result[i] == -23);
    }
}

int main(void)
{
    const int mixed[3] = {1, -2, 3}, high[3] = {4, 4, -3};
    for (unsigned mask = 0; mask < 8; ++mask) {
        mode_case(configuration(N, 37), mask, mixed, 1);
    }
    mode_case(configuration(N, 1), 7, mixed, 1);
    mode_case(configuration(N, 32), 7, high, 1);
    mode_case(configuration(N, 8), 7, mixed, DBL_MAX / 1e6);
    overlap_and_policy();
    rejection();
    alternate_callbacks();
    puts("PASS AD3 C11 modes, policy, limits, aliasing and callbacks");
    return 0;
}
