#include "burgers_internal.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t bits(double q)
{
    uint64_t value;
    memcpy(&value, &q, sizeof(value));
    return value;
}

static int put_word(FILE *file, uint64_t word)
{
    unsigned char bytes[8];
    for (unsigned i = 0; i < 8; ++i) {
        bytes[i] = (unsigned char)(word >> (8 * i));
    }
    return fwrite(bytes, 1, sizeof(bytes), file) == sizeof(bytes);
}

static int read_field(const char *path, double *field, size_t n, double bound)
{
    FILE *file = fopen(path, "rb");
    if (!file) {
        return 0;
    }
    unsigned char bytes[8];
    int ok = 1;
    for (size_t i = 0; i < n; ++i) {
        if (fread(bytes, 1, sizeof(bytes), file) != sizeof(bytes)) {
            ok = 0;
            break;
        }
        uint64_t word = 0;
        for (unsigned j = 0; j < 8; ++j) {
            word |= (uint64_t)bytes[j] << (8 * j);
        }
        memcpy(&field[i], &word, sizeof(word));
        if (!isfinite(field[i]) || fabs(field[i]) > bound) {
            ok = 0;
            break;
        }
    }
    ok = ok && fgetc(file) == EOF && !ferror(file);
    return fclose(file) == 0 && ok;
}

static int record(FILE *file, size_t step, double transfer, double total,
                  const double *field, size_t n)
{
    if (!put_word(file, step) || !put_word(file, bits(transfer)) || !put_word(file, bits(total))) {
        return 0;
    }
    for (size_t i = 0; i < n; ++i) {
        if (!put_word(file, bits(field[i]))) {
            return 0;
        }
    }
    return 1;
}

static int parse_double(const char *str, double *value)
{
    char *end;
    errno = 0;
    *value = strtod(str, &end);
    return !errno && end != str && !*end && isfinite(*value);
}

static int parse_config(char **argv, ck_burgers_config *cfg)
{
    char *end;
    errno = 0;
    uintmax_t n = strtoumax(argv[1], &end, 10);
    if (errno || end == argv[1] || *end || n < 3 || n > 1048576) {
        return 0;
    }
    cfg->cells = (size_t)n;
    if (strcmp(argv[6], "0") && strcmp(argv[6], "1")) {
        return 0;
    }
    cfg->periodic = argv[6][0] == '1';
    return parse_double(argv[2], &cfg->length) && parse_double(argv[3], &cfg->speed_bound) &&
           parse_double(argv[4], &cfg->final_time) && parse_double(argv[5], &cfg->cfl);
}

static int rejects_without_mutation(ck_burgers_plan *plan, double *input, double *out,
                                    const double *expected, size_t n, uint64_t transfer_bits)
{
    const double samples[] = {NAN, INFINITY, nextafter(plan->speed_bound, INFINITY),
                              -nextafter(plan->speed_bound, INFINITY)};
    const ck_burgers_status status[] = {CK_BURGERS_NONFINITE, CK_BURGERS_NONFINITE,
                                        CK_BURGERS_INVALID, CK_BURGERS_INVALID};
    double saved = input[n / 2];
    for (size_t i = 0; i < sizeof(samples) / sizeof(*samples); ++i) {
        input[n / 2] = samples[i];
        if (ck_burgers_step(plan, input, out) != status[i] ||
            memcmp(out, expected, n * sizeof(*out)) ||
            bits(ck_burgers_boundary_mass(plan)) != transfer_bits ||
            ck_burgers_solve(plan, input, out) != status[i] ||
            memcmp(out, expected, n * sizeof(*out)) ||
            bits(ck_burgers_boundary_mass(plan)) != transfer_bits) {
            return 0;
        }
    }
    input[n / 2] = saved;
    return 1;
}

static int capture(const ck_burgers_config *cfg, ck_burgers_plan *plan, const char *input_path,
                   const char *trace_path, double *initial, double *field, double *whole)
{
    size_t n = cfg->cells;
    ck_burgers_info info = ck_burgers_plan_info(plan);
    if (!read_field(input_path, initial, n, cfg->speed_bound)) {
        fputs("wrong input length or value outside finite speed bound\n", stderr);
        return 0;
    }
    FILE *trace = fopen(trace_path, "wbx");
    if (!trace) {
        fputs("could not create new trace\n", stderr);
        return 0;
    }
    memcpy(field, initial, n * sizeof(*field));
    double total = 0.0;
    int ok = record(trace, 0, 0.0, total, field, n);
    for (size_t step = 1; ok && step <= info.steps; ++step) {
        ok = ck_burgers_step(plan, field, field) == CK_BURGERS_OK;
        double transfer = ck_burgers_boundary_mass(plan);
        total += transfer;
        ok = ok && record(trace, step, transfer, total, field, n);
    }
    ok = fclose(trace) == 0 && ok;
    if (!ok || ck_burgers_solve(plan, initial, whole) != CK_BURGERS_OK ||
        memcmp(field, whole, n * sizeof(*field)) || bits(total) != bits(ck_burgers_boundary_mass(plan))) {
        fputs("capture failed or repeated steps differ from full native solve\n", stderr);
        return 0;
    }
    if (!rejects_without_mutation(plan, initial, whole, field, n, bits(total))) {
        fputs("native rejection did not preserve output and boundary transfer\n", stderr);
        return 0;
    }
    printf("{\"cells\":%zu,\"steps\":%zu,\"periodic\":%d,"
           "\"length_bits\":\"%016" PRIx64 "\",\"speed_bound_bits\":\"%016" PRIx64 "\","
           "\"time_bits\":\"%016" PRIx64 "\",\"cfl_bits\":\"%016" PRIx64 "\","
           "\"dx_bits\":\"%016" PRIx64 "\",\"dt_bits\":\"%016" PRIx64 "\","
           "\"scale_bits\":\"%016" PRIx64 "\",\"native_solve_transfer_bits\":\"%016" PRIx64 "\","
           "\"native_rejection_checks\":8}\n",
           n, info.steps, plan->periodic, bits(cfg->length), bits(plan->speed_bound),
           bits(cfg->final_time), bits(cfg->cfl), bits(info.dx), bits(info.dt),
           bits(plan->scale), bits(ck_burgers_boundary_mass(plan)));
    return 1;
}

int main(int argc, char **argv)
{
    ck_burgers_config cfg;
    if (argc != 9 || !parse_config(argv, &cfg)) {
        fputs("usage: burgers-capture N LENGTH SPEED T CFL PERIODIC IN OUT\n", stderr);
        return 1;
    }
    ck_burgers_plan *plan = NULL;
    if (ck_burgers_plan_create(&cfg, &plan) != CK_BURGERS_OK) {
        fputs("native plan rejected configuration\n", stderr);
        return 1;
    }
    double *buffer = malloc(3 * cfg.cells * sizeof(*buffer));
    int ok = buffer && capture(&cfg, plan, argv[7], argv[8], buffer,
                               buffer + cfg.cells, buffer + 2 * cfg.cells);
    free(buffer);
    ck_burgers_plan_destroy(plan);
    return ok ? 0 : 1;
}
