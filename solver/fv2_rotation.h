/* Include after defining FV2_ROTATION and the oriented face flux functions. */
void FV2_ROTATION(ck_fv2_plan *p, const double *restrict q, double *restrict next)
{
    const size_t n = p->n;
    double *restrict x_flux = p->x_flux;
    double *restrict y_flux = p->y_flux;
    for (size_t row = 0; row < n; ++row) {
        const size_t base = row * n;
        const size_t below = row == 0 ? p->cells - n : base - n;
        const size_t above = row == n - 1 ? 0 : base + n;
        const size_t far_above = row >= n - 2 ? (row + 2 - n) * n : base + 2*n;
        const double a = -p->speeds[row];

        x_flux[base] = fv2_x_face(p, a, q[base+n-1], q[base], q[base+1], q[base+2]);
        for (size_t x = 1; x < n-2; ++x) {
            const size_t i = base + x;
            x_flux[i] = fv2_x_face(p, a, q[i-1], q[i], q[i+1], q[i+2]);
        }
        x_flux[base+n-2] = fv2_x_face(p, a, q[base+n-3], q[base+n-2], q[base+n-1], q[base]);
        x_flux[base+n-1] = fv2_x_face(p, a, q[base+n-2], q[base+n-1], q[base], q[base+1]);

        for (size_t x = 0; x < n; ++x) {
            y_flux[base+x] = fv2_y_face(p, p->speeds[x], q[below+x], q[base+x],
                                       q[above+x], q[far_above+x]);
        }
    }

    for (size_t row = 0; row < n; ++row) {
        const size_t base = row * n;
        const size_t below = row == 0 ? p->cells - n : base - n;
        const double x_change = x_flux[base] - x_flux[base+n-1];
        const double y_change = y_flux[base] - y_flux[below];
        next[base] = q[base] - p->scale * (x_change + y_change);
        for (size_t x = 1; x < n; ++x) {
            const size_t i = base + x;
            next[i] = q[i] - p->scale * ((x_flux[i] - x_flux[i-1]) +
                                         (y_flux[i] - y_flux[below+x]));
        }
    }
}

#undef FV2_ROTATION
