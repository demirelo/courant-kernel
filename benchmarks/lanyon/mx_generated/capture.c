#include "mx2_internal.h"

#include <fenv.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef CK_MX_GENERATED_HEADER
#define CK_MX_GENERATED_HEADER "mx_generated.h"
#endif
#include CK_MX_GENERATED_HEADER

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0 && sizeof(double) == sizeof(uint64_t) &&
                   sizeof(ck_mx2_state) == CK_MX2_COMPONENTS * sizeof(double),
               "Maxwell capture requires packed binary64 fields");

void mx2_native_euler(ck_mx2_plan *, const ck_mx2_state *, ck_mx2_state *);

typedef struct {
    ck_mx2_info schedule;
    double scale;
    size_t frames;
    size_t euler_calls;
    int dispatch_matches;
    int final_matches_plain;
} capture_report;

typedef struct {
    ck_mx2_state *trace;
    size_t capacity;
    size_t cells;
    size_t frames;
    size_t euler_calls;
    int sequence_ok;
    mx2_euler target;
} capture;

static _Thread_local capture *active;

static void record_field(capture *record, const ck_mx2_state *field)
{
    if (record->frames >= record->capacity) {
        record->sequence_ok = 0;
        return;
    }
    memcpy(record->trace + record->frames * record->cells, field,
           record->cells * sizeof(*field));
    ++record->frames;
}

static void record_euler(ck_mx2_plan *plan, const ck_mx2_state *initial, ck_mx2_state *out)
{
    capture *record = active;
    const size_t completed_steps = record->euler_calls / 2;
    record->sequence_ok &= record->frames == 1 + completed_steps + record->euler_calls;
    record->target(plan, initial, out);
    ++record->euler_calls;
    record_field(record, out);
}

static void record_complete(size_t step, const ck_mx2_state *field, size_t cells, void *context)
{
    capture *record = context;
    record->sequence_ok &= cells == record->cells && record->frames == 3 * step &&
                           record->euler_calls == 2 * step;
    record_field(record, field);
}

/* Frames are initial, then first Euler, second Euler and SSPRK2 per step. */
int mx_capture(size_t n, double time, double cfl, int generated, const ck_mx2_state *initial,
               ck_mx2_state *frames, size_t capacity, capture_report *report)
{
    if (active != NULL || initial == NULL || frames == NULL || report == NULL ||
        (generated != 0 && generated != 1) || fegetround() != FE_TONEAREST) {
        return CK_MX2_INVALID;
    }
    *report = (capture_report){0};
    ck_mx2_plan *plan;
    const mx2_euler expected = generated ? mx_generated_euler : mx2_native_euler;
#ifdef CK_MX_WRONG_DISPATCH
    const mx2_euler generated_target = mx2_native_euler;
#else
    const mx2_euler generated_target = mx_generated_euler;
#endif
    ck_mx2_status status = generated ? mx2_create_with_euler(n, time, cfl, generated_target, &plan)
                                     : ck_mx2_plan_create(n, time, cfl, &plan);
    if (status != CK_MX2_OK) {
        return status;
    }
    report->schedule = ck_mx2_plan_info(plan);
    report->scale = plan->scale;
    report->dispatch_matches = plan->euler == expected;
    const size_t steps = report->schedule.steps;
    const size_t cells = plan->cells;
    const size_t field_bytes = cells * sizeof(ck_mx2_state);
    if (steps > (SIZE_MAX - 1) / 3 || capacity != 1 + 3 * steps || capacity > SIZE_MAX / field_bytes) {
        ck_mx2_plan_destroy(plan);
        return CK_MX2_INVALID;
    }
    ck_mx2_state *out = malloc(field_bytes);
    if (out == NULL) {
        ck_mx2_plan_destroy(plan);
        return CK_MX2_ALLOC;
    }
    capture record = {frames, capacity, cells, 0, 0, 1, plan->euler};
    active = &record;
    plan->euler = record_euler;
    status = ck_mx2_solve_observed(plan, initial, out, record_complete, &record);
    plan->euler = record.target;
    active = NULL;
    report->frames = record.frames;
    report->euler_calls = record.euler_calls;
    if (status == CK_MX2_OK) {
        const ck_mx2_state *final = frames + (capacity - 1) * cells;
        if (!record.sequence_ok || record.frames != capacity || record.euler_calls != 2 * steps ||
            memcmp(out, final, field_bytes) != 0) {
            status = CK_MX2_INVALID;
        } else {
            status = ck_mx2_solve(plan, initial, out);
            report->final_matches_plain = status == CK_MX2_OK && memcmp(out, final, field_bytes) == 0;
        }
    }
    free(out);
    ck_mx2_plan_destroy(plan);
    return status;
}
