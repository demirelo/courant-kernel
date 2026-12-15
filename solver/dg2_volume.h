#ifndef CK_DG2_VOLUME_H
#define CK_DG2_VOLUME_H

#include <stddef.h>

/* The normal derivative moments are 0, 2 times mode 0, and 2 times mode 1.
   The transverse Legendre mass contributes 2/(2*k+1). */
static inline void volume(const double *weighted_x, const double *weighted_y,
                          double *volume_x, double *volume_y)
{
    for (size_t k = 0; k < 3; ++k) {
        const double factor = 4.0 / (double)(2 * k + 1);
        volume_x[3 * k] = 0.0;
        volume_x[3 * k + 1] = factor * weighted_x[3 * k];
        volume_x[3 * k + 2] = factor * weighted_x[3 * k + 1];
        volume_y[k] = 0.0;
        volume_y[3 + k] = factor * weighted_y[k];
        volume_y[6 + k] = factor * weighted_y[3 + k];
    }
}

#endif
