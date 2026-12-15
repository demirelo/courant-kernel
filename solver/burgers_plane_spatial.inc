/* Instantiate with BP_STAGE, BP_X/Y_RECONSTRUCT, BP_X/Y_WAVES and BP_X/Y_FLUX.
 * The stage evaluates each reconstruction and each active face once. */
double BP_STAGE(const ck_burgers_plane_config *config, double scale,
                const double *restrict input, double *restrict output, ck_burgers_plane_scratch scratch)
{
    const size_t n = config->n;
    double *restrict left = scratch.left;
    double *restrict right = scratch.right;
    double *restrict minus = scratch.minus;
    double *restrict plus = scratch.plus;
    double influx = 0;

    for (size_t y = 0; y < n; ++y) {
        const size_t row = y * n, end = row + n - 1;
        BP_X_RECONSTRUCT(input[config->periodic_x ? end : row], input[row], input[row + 1],
                         left + row, right + row);
        for (size_t i = row + 1; i < end; ++i) {
            BP_X_RECONSTRUCT(input[i - 1], input[i], input[i + 1], left + i, right + i);
        }
        BP_X_RECONSTRUCT(input[end - 1], input[end], input[config->periodic_x ? row : end],
                         left + end, right + end);

        for (size_t i = row; i < end; ++i) {
            BP_X_WAVES(right[i], left[i + 1], minus + i, plus + i);
        }
        if (config->periodic_x) {
            BP_X_WAVES(right[end], left[row], minus + end, plus + end);
        } else {
            minus[end] = 0;
            plus[end] = 0;
            influx += BP_X_FLUX(left[row]) - BP_X_FLUX(right[end]);
        }

        output[row] = (plus[end] + minus[row]) + (BP_X_FLUX(right[row]) - BP_X_FLUX(left[row]));
        for (size_t i = row + 1; i <= end; ++i) {
            output[i] = (plus[i - 1] + minus[i]) + (BP_X_FLUX(right[i]) - BP_X_FLUX(left[i]));
        }
    }

    for (size_t y = 0; y < n; ++y) {
        const size_t row = y * n;
        const size_t previous = y != 0 ? row - n : config->periodic_y ? n * (n - 1) : row;
        const size_t next = y + 1 != n ? row + n : config->periodic_y ? 0 : row;
        for (size_t x = 0; x < n; ++x) {
            BP_Y_RECONSTRUCT(input[previous + x], input[row + x], input[next + x],
                             left + row + x, right + row + x);
        }
    }

    const size_t last_row = n * (n - 1);
    for (size_t i = 0; i < last_row; ++i) {
        BP_Y_WAVES(right[i], left[i + n], minus + i, plus + i);
    }
    if (config->periodic_y) {
        for (size_t x = 0; x < n; ++x) {
            BP_Y_WAVES(right[last_row + x], left[x], minus + last_row + x, plus + last_row + x);
        }
    } else {
        for (size_t x = 0; x < n; ++x) {
            minus[last_row + x] = 0;
            plus[last_row + x] = 0;
            influx += BP_Y_FLUX(left[x]) - BP_Y_FLUX(right[last_row + x]);
        }
    }

    for (size_t y = 0; y < n; ++y) {
        const size_t row = y * n;
        const size_t previous = y != 0 ? row - n : last_row;
        for (size_t x = 0; x < n; ++x) {
            const size_t i = row + x;
            const double volume = BP_Y_FLUX(right[i]) - BP_Y_FLUX(left[i]);
            const double y_change = (plus[previous + x] + minus[i]) + volume;
            output[i] = input[i] - scale * (output[i] + y_change);
        }
    }
    return influx;
}

#undef BP_STAGE
#undef BP_X_RECONSTRUCT
#undef BP_Y_RECONSTRUCT
#undef BP_X_WAVES
#undef BP_Y_WAVES
#undef BP_X_FLUX
#undef BP_Y_FLUX
