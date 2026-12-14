#define _POSIX_C_SOURCE 200809L
#include "../../../solver/mx2.h"

#include <stdint.h>
#include <time.h>

ck_mx2_status mx2_lanyon_plan_create(size_t n, double final_time, double cfl, ck_mx2_plan **out);

static uint64_t mx2_now_ns(void)
{
    struct timespec time;
    if (clock_gettime(CLOCK_MONOTONIC, &time) != 0) {
        return 0;
    }
    return (uint64_t)time.tv_sec * UINT64_C(1000000000) + (uint64_t)time.tv_nsec;
}

ck_mx2_status mx2_timed_solve(int projected, int reuse, size_t n, double final_time, double cfl,
                             const ck_mx2_state *initial, const ck_mx2_state *warm_input,
                             ck_mx2_state *out, uint64_t *elapsed)
{
    if ((projected != 0 && projected != 1) || (reuse != 0 && reuse != 1) || elapsed == NULL ||
        initial == NULL || out == NULL || (reuse && warm_input == NULL)) {
        return CK_MX2_INVALID;
    }
    *elapsed = 0;
    ck_mx2_plan *plan = NULL;
    uint64_t begin = mx2_now_ns();
    ck_mx2_status status = projected ? mx2_lanyon_plan_create(n, final_time, cfl, &plan)
                                    : ck_mx2_plan_create(n, final_time, cfl, &plan);
    if (status != CK_MX2_OK) {
        return status;
    }
    if (reuse) {
        status = ck_mx2_solve(plan, warm_input, out);
        begin = mx2_now_ns();
    }
    if (status == CK_MX2_OK) {
        status = ck_mx2_solve(plan, initial, out);
    }
    uint64_t end = reuse ? mx2_now_ns() : 0;
    ck_mx2_plan_destroy(plan);
    if (!reuse) {
        end = mx2_now_ns();
    }
    if (status == CK_MX2_OK && (begin == 0 || end <= begin)) {
        return CK_MX2_INVALID;
    }
    if (status == CK_MX2_OK) {
        *elapsed = end - begin;
    }
    return status;
}
