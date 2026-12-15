#include "burgers_internal.h"

#include <fenv.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0 && sizeof(double) == sizeof(uint64_t),
               "Burgers capture requires binary64 operations");

double bg_generated_euler(ck_burgers_plan *, const double *, double *);
double burgers_native_euler(ck_burgers_plan *, const double *, double *);

typedef struct {
    ck_burgers_info schedule;
    double scale, full_transfer;
    size_t euler_calls;
    int dispatch_matches, repeated_matches, plain_matches;
} capture_report;

typedef struct {
    double *rows;
    size_t n, stride, steps, calls;
    burgers_euler target;
} capture;

static _Thread_local capture *active;

/* Each row is step transfer, cumulative transfer, two stage boundary rates,
 * the two Euler fields and the completed field. Row zero stores the initial
 * field and positive zeros for the absent stages and transfers. */
static double record_euler(ck_burgers_plan *p, const double *q, double *out)
{
    capture *task = active;
    const size_t step = 1 + task->calls / 2;
    const size_t phase = task->calls % 2;
    ++task->calls;
    const double rate = task->target(p, q, out);
    if (step <= task->steps) {
        double *row = task->rows + task->stride * step;
        if (phase == 0) {
            memcpy(row - task->n, q, task->n * sizeof(*q));
        }
        row[2 + phase] = rate;
        memcpy(row + 4 + phase * task->n, out, task->n * sizeof(*out));
    }
    return rate;
}

static int same_word(double a, double b)
{
    return memcmp(&a, &b, sizeof(a)) == 0;
}

static int replay_steps(ck_burgers_plan *plan, const double *input, capture *task, double *out,
                        double full_transfer)
{
    double total = 0.0;
    for (size_t step = 1; step <= task->steps; ++step) {
        double *row = task->rows + step * task->stride;
        if (ck_burgers_step(plan, input, out) != CK_BURGERS_OK ||
            memcmp(out, row + 4 + 2 * task->n, task->n * sizeof(*out)) != 0) {
            return 0;
        }
        const double transfer = ck_burgers_boundary_mass(plan);
        const double increment = plan->info.dt * (0.5 * row[2] + 0.5 * row[3]);
        if (!same_word(transfer, 0.0 + increment)) {
            return 0;
        }
        total += increment;
        row[0] = transfer;
        row[1] = total;
        input = out;
    }
    return same_word(total, full_transfer);
}

int bg_capture(const ck_burgers_config *cfg, int generated, const double *initial,
               double *frames, size_t capacity, capture_report *report)
{
    if (active != NULL || initial == NULL || frames == NULL || report == NULL ||
        (generated != 0 && generated != 1) || fegetround() != FE_TONEAREST) {
        return CK_BURGERS_INVALID;
    }
    *report = (capture_report){0};
    ck_burgers_plan *plan;
    const burgers_euler expected = generated ? bg_generated_euler : burgers_native_euler;
#ifdef CK_BG_WRONG_DISPATCH
    const burgers_euler generated_target = burgers_native_euler;
#else
    const burgers_euler generated_target = bg_generated_euler;
#endif
    ck_burgers_status status = generated ? burgers_create(cfg, &plan, generated_target)
                                         : ck_burgers_plan_create(cfg, &plan);
    if (status != CK_BURGERS_OK) {
        return status;
    }
    report->schedule = ck_burgers_plan_info(plan);
    report->scale = plan->scale;
    report->dispatch_matches = plan->euler == expected;
    const size_t n = plan->n;
    const size_t steps = report->schedule.steps;
    const size_t stride = 4 + 3 * n;
    if (steps > (SIZE_MAX - 1) / 2 || capacity != steps + 1 || capacity > SIZE_MAX / sizeof(double) / stride) {
        ck_burgers_plan_destroy(plan);
        return CK_BURGERS_INVALID;
    }
    double *out = malloc(n * sizeof(*out));
    if (out == NULL) {
        ck_burgers_plan_destroy(plan);
        return CK_BURGERS_ALLOC;
    }
    memset(frames, 0, stride * sizeof(*frames));
    capture task = {frames, n, stride, steps, 0, plan->euler};
    active = &task;
    plan->euler = record_euler;
    status = ck_burgers_solve(plan, initial, out);
    plan->euler = task.target;
    active = NULL;
    report->euler_calls = task.calls;
    if (status == CK_BURGERS_OK && task.calls == 2 * steps) {
        report->full_transfer = ck_burgers_boundary_mass(plan);
        double *final = frames + capacity * stride - n;
        memcpy(final, out, n * sizeof(*out));
        status = ck_burgers_solve(plan, initial, out);
        report->plain_matches = status == CK_BURGERS_OK && memcmp(out, final, n * sizeof(*out)) == 0 &&
                                same_word(ck_burgers_boundary_mass(plan), report->full_transfer);
        report->repeated_matches = replay_steps(plan, initial, &task, out, report->full_transfer);
    }
    free(out);
    ck_burgers_plan_destroy(plan);
    return status;
}
