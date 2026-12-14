#define _POSIX_C_SOURCE 200809L
#include "../../../solver/pec.h"

#include <stdint.h>
#include <time.h>

ck_pec_status pec_upstream_plan_create(size_t n, double final_time, double cfl, ck_pec_plan **out);

static uint64_t pec_now_ns(void)
{
    struct timespec time;
    if (clock_gettime(CLOCK_MONOTONIC, &time) != 0) {
        return 0;
    }
    return (uint64_t)time.tv_sec * UINT64_C(1000000000) + (uint64_t)time.tv_nsec;
}

ck_pec_status pec_timed(int upstream, int reuse, size_t n, double final_time, double cfl,
                       const ck_pec_state *input, const ck_pec_state *warm, ck_pec_state *out,
                       uint64_t *elapsed)
{
    if ((upstream != 0 && upstream != 1) || (reuse != 0 && reuse != 1) || input == NULL ||
        out == NULL || elapsed == NULL || (reuse && warm == NULL)) {
        return CK_PEC_INVALID;
    }
    *elapsed = 0;
    ck_pec_plan *plan = NULL;
    uint64_t begin = pec_now_ns();
    ck_pec_status status = upstream ? pec_upstream_plan_create(n, final_time, cfl, &plan)
                                    : ck_pec_plan_create(n, final_time, cfl, &plan);
    if (status != CK_PEC_OK) {
        return status;
    }
    if (reuse) {
        status = ck_pec_solve(plan, warm, out);
        begin = pec_now_ns();
    }
    if (status == CK_PEC_OK) {
        status = ck_pec_solve(plan, input, out);
    }
    uint64_t end = reuse ? pec_now_ns() : 0;
    ck_pec_plan_destroy(plan);
    if (!reuse) {
        end = pec_now_ns();
    }
    if (status == CK_PEC_OK && (begin == 0 || end <= begin)) {
        return CK_PEC_INVALID;
    }
    if (status == CK_PEC_OK) {
        *elapsed = end - begin;
    }
    return status;
}
