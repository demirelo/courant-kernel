/* Shared assembly. The including file defines trace, physical_flux, and volume. */

static void multiply_affine(double v0, double v1, const double *state, size_t stride, double *flux)
{
    /* Project (v0 + v1*z) times a Legendre degree-2 expansion onto its first
       three modes. P1*P2 = (2/5) P1 + (3/5) P3. */
    flux[0] = v0 * state[0] + (v1 / 3.0) * state[stride];
    flux[stride] = v0 * state[stride] + v1 * (state[0] + (2.0 / 5.0) * state[2 * stride]);
    flux[2 * stride] = v0 * state[2 * stride] + ((2.0 / 3.0) * v1) * state[stride];
}

static void face_flux(const double *state, bool axis_y, bool positive, double v0, double v1,
                      double *integral)
{
    const double a = 0.77459666924148337704; /* sqrt(3/5) */
    const double lower = physical_flux(axis_y, v0 - a * v1, trace(state, axis_y, positive, -a));
    const double middle = physical_flux(axis_y, v0, trace(state, axis_y, positive, 0.0));
    const double upper = physical_flux(axis_y, v0 + a * v1, trace(state, axis_y, positive, a));
    const double sum = lower + upper;
    integral[0] = (5.0 / 9.0) * sum + (8.0 / 9.0) * middle;
    integral[1] = ((5.0 / 9.0) * a) * (upper - lower);
    integral[2] = (2.0 / 9.0) * sum - (4.0 / 9.0) * middle;
}

static void apply_rhs(size_t side, const double *state, double *slope, double *flux_x, double *flux_y)
{
    const double dx = 1.0 / (double)side;
    const double v1 = dx / 2.0;
    for (size_t y = 0; y < side; ++y) {
        const size_t north = y + 1 == side ? 0 : y + 1;
        const double vx = 0.5 - ((double)y + 0.5) * dx;
        const bool positive_x = y < side / 2;
        for (size_t x = 0; x < side; ++x) {
            const size_t cell = y * side + x;
            const size_t east = x + 1 == side ? 0 : x + 1;
            const double vy = ((double)x + 0.5) * dx - 0.5;
            const bool positive_y = x >= side / 2;
            const size_t upwind_x = positive_x ? cell : y * side + east;
            const size_t upwind_y = positive_y ? cell : north * side + x;
            face_flux(state + CK_DG2_MODES * upwind_x, false, positive_x, vx, -v1,
                      flux_x + CK_DG2_FACE_MODES * cell);
            face_flux(state + CK_DG2_MODES * upwind_y, true, positive_y, vy, v1,
                      flux_y + CK_DG2_FACE_MODES * cell);
        }
    }
    for (size_t y = 0; y < side; ++y) {
        const size_t south = y == 0 ? side - 1 : y - 1;
        const double vx = 0.5 - ((double)y + 0.5) * dx;
        for (size_t x = 0; x < side; ++x) {
            const size_t cell = y * side + x;
            const size_t west = x == 0 ? side - 1 : x - 1;
            const double vy = ((double)x + 0.5) * dx - 0.5;
            const double *modal = state + CK_DG2_MODES * cell;
            double weighted_x[CK_DG2_MODES], weighted_y[CK_DG2_MODES];
            double volume_x[CK_DG2_MODES], volume_y[CK_DG2_MODES];
            for (size_t k = 0; k < 3; ++k) {
                multiply_affine(vx, -v1, modal + k, 3, weighted_x + k);
                multiply_affine(vy, v1, modal + 3 * k, 1, weighted_y + 3 * k);
            }
            volume(weighted_x, weighted_y, volume_x, volume_y);
            const double *east_flux = flux_x + CK_DG2_FACE_MODES * cell;
            const double *west_flux = flux_x + CK_DG2_FACE_MODES * (y * side + west);
            const double *north_flux = flux_y + CK_DG2_FACE_MODES * cell;
            const double *south_flux = flux_y + CK_DG2_FACE_MODES * (south * side + x);
            double *result = slope + CK_DG2_MODES * cell;
            for (size_t j = 0; j < 3; ++j) {
                const double sign_y = j == 1 ? -1.0 : 1.0;
                for (size_t i = 0; i < 3; ++i) {
                    const double sign_x = i == 1 ? -1.0 : 1.0;
                    const size_t k = 3 * j + i;
                    const double factor = 0.5 * (double)((2 * i + 1) * (2 * j + 1)) * (double)side;
                    result[k] = factor * (volume_x[k] + volume_y[k] +
                                          sign_x * west_flux[j] - east_flux[j] +
                                          sign_y * south_flux[i] - north_flux[i]);
                }
            }
        }
    }
}
