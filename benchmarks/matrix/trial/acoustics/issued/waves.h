#ifndef CK_LINEAR_WAVE_H
#define CK_LINEAR_WAVE_H

#include <stddef.h>

typedef int (*ck_linear_wave_observer)(size_t step, unsigned phase,
                                       const double *field, size_t values, void *context);

enum ck_linear_wave_status {
    CK_LINEAR_WAVE_OK = 0,
    CK_LINEAR_WAVE_INVALID = 1,
    CK_LINEAR_WAVE_ALLOC = 2,
    CK_LINEAR_WAVE_NONFINITE = 3,
    CK_LINEAR_WAVE_ABORT = 4
};

/* Field layout is [y][x][component]. In one dimension use ny=1, sy=0.
 * The nonnegative directional Courant scales must sum to at most 0.5.
 * An observer sees phase 0 at step 0 and phases 1, 2, 3 at steps 1..steps.
 * The field pointer is valid during that call. Return nonzero to abort.
 * Input can alias output. Output changes only on success.
 */
int ck_linear_wave_euler(size_t nx, size_t ny, double sx, double sy, const double *in, double *out);
int ck_linear_wave_solve(size_t nx, size_t ny, size_t steps, double sx, double sy,
                         const double *in, double *out, ck_linear_wave_observer observer, void *context);

#endif
