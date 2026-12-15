#include "mx2_internal.h"

#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(double) == sizeof(uint64_t) && FLT_RADIX == 2 && DBL_MANT_DIG == 53,
               "Trace capture requires binary64");
_Static_assert(sizeof(ck_mx2_state) == CK_MX2_COMPONENTS * sizeof(double), "Unexpected state padding");

typedef struct {
    FILE *file;
    size_t cells, next_step, steps;
    const ck_mx2_state *last;
    int good;
} capture;

static uint64_t bits(double value)
{
    uint64_t word;
    memcpy(&word, &value, sizeof(word));
    return word;
}

static int write_word(FILE *out, uint64_t word)
{
    unsigned char bytes[8];
    for (unsigned i = 0; i < 8; ++i)
        bytes[i] = (unsigned char)(word >> (8 * i));
    return fwrite(bytes, sizeof(bytes), 1, out) == 1;
}

static int read_state(FILE *in, ck_mx2_state *field, size_t cells)
{
    for (size_t i = 0; i < cells; ++i) {
        for (size_t j = 0; j < CK_MX2_COMPONENTS; ++j) {
            unsigned char bytes[8];
            if (fread(bytes, sizeof(bytes), 1, in) != 1)
                return 0;
            uint64_t word = 0;
            for (unsigned k = 0; k < 8; ++k)
                word |= (uint64_t)bytes[k] << (8 * k);
            memcpy(&field[i].v[j], &word, sizeof(word));
            if (!isfinite(field[i].v[j]))
                return 0;
        }
    }
    return fgetc(in) == EOF && !ferror(in);
}

static void observe(size_t step, const ck_mx2_state *field, size_t cells, void *context)
{
    capture *trace = context;
    if (!trace->good || cells != trace->cells || step != trace->next_step || step > trace->steps ||
        !write_word(trace->file, (uint64_t)step)) {
        trace->good = 0;
        return;
    }
    for (size_t i = 0; i < cells; ++i) {
        for (size_t j = 0; j < CK_MX2_COMPONENTS; ++j) {
            const double value = field[i].v[j];
            if (!isfinite(value) || !write_word(trace->file, bits(value))) {
                trace->good = 0;
                return;
            }
        }
    }
    trace->last = field;
    ++trace->next_step;
}

static int parse_number(const char *text, double *result)
{
    char *end;
    errno = 0;
    *result = strtod(text, &end);
    return !errno && end != text && !*end && isfinite(*result) && *result > 0.0;
}

int main(int argc, char **argv)
{
    if (argc != 6) {
        fputs("Usage: maxwell-capture N T CFL INPUT TRACE\n", stderr);
        return 2;
    }
    double time, cfl;
    char *end;
    errno = 0;
    const uintmax_t parsed_n = strtoumax(argv[1], &end, 10);
    if (errno || argv[1][0] < '0' || argv[1][0] > '9' || *end || parsed_n > SIZE_MAX ||
        !parse_number(argv[2], &time) || !parse_number(argv[3], &cfl)) {
        fputs("Invalid Maxwell capture arguments\n", stderr);
        return 2;
    }

    ck_mx2_plan *plan = NULL;
    if (ck_mx2_plan_create((size_t)parsed_n, time, cfl, &plan) != CK_MX2_OK) {
        fputs("Maxwell plan rejected the requested schedule\n", stderr);
        return 2;
    }
    ck_mx2_state *initial = NULL, *saved = NULL, *observed = NULL, *plain = NULL;
    FILE *input = NULL, *output = NULL;
    const ck_mx2_info info = ck_mx2_plan_info(plan);
    const size_t bytes = plan->cells * sizeof(*initial);
    int rc = 1;

    initial = malloc(bytes);
    saved = malloc(bytes);
    observed = malloc(bytes);
    plain = malloc(bytes);
    input = fopen(argv[4], "rb");
    if (!initial || !saved || !observed || !plain || !input || !read_state(input, initial, plan->cells)) {
        fputs("Could not read a complete finite Maxwell field\n", stderr);
        goto cleanup;
    }
    memcpy(saved, initial, bytes);
    output = fopen(argv[5], "wbx");
    if (!output) {
        fputs("Could not create a new Maxwell trace\n", stderr);
        goto cleanup;
    }
    capture trace = {.file = output, .cells = plan->cells, .steps = info.steps, .good = 1};
    if (ck_mx2_solve_observed(plan, initial, observed, observe, &trace) != CK_MX2_OK || !trace.good ||
        trace.next_step != info.steps + 1 || memcmp(trace.last, observed, bytes) ||
        ck_mx2_solve(plan, initial, plain) != CK_MX2_OK || memcmp(plain, observed, bytes) ||
        memcmp(saved, initial, bytes)) {
        fputs("Maxwell capture or observer cross-check failed\n", stderr);
        goto cleanup;
    }
    printf("{\"n\":%zu,\"steps\":%zu,\"observer_frames\":%zu,\"dt_bits\":\"%016" PRIx64
           "\",\"scale_bits\":\"%016" PRIx64 "\",\"cfl_bits\":\"%016" PRIx64
           "\",\"time_bits\":\"%016" PRIx64 "\",\"cfl_limit_bits\":\"%016" PRIx64 "\"}\n",
           info.n, info.steps, trace.next_step, bits(info.dt), bits(plan->scale), bits(info.cfl), bits(time), bits(cfl));
    rc = 0;
cleanup:
    if (input)
        fclose(input);
    if (output && fclose(output) != 0)
        rc = 1;
    free(plain);
    free(observed);
    free(saved);
    free(initial);
    ck_mx2_plan_destroy(plan);
    return rc;
}
