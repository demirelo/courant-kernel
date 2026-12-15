/* Shared interior-wave traversal. Copied endpoints give zero exterior waves. */
static void sweep_x(void *opaque, size_t worker)
{
    sweep *s = opaque;
    const size_t begin = s->ny * worker / s->workers;
    const size_t end = s->ny * (worker + 1) / s->workers;
    worker_stats *stats = &s->stats[worker];
    double speed = 0.0;
    size_t flattened = 0;
    for (size_t y = begin; y < end; ++y) {
        const ck_euler_state *row = s->state + y * s->nx;
        ck_euler_state *rate = s->rate + y * s->nx;
        face_state prev = physical(row[0], false, pressure(&row[0]));
        ck_euler_state carry = {{0}};
        const ck_euler_state boundary = prev.flux;
        speed = fmax(speed, prev.speed);
        for (size_t x = 1; x < s->nx; ++x) {
            face_state minus_trace, plus_trace;
            ck_euler_state minus_wave, plus_wave;
            const size_t right = x + 1 < s->nx ? x + 1 : x;
            traces(row + x - 1, row + x, row + right, false, &minus_trace, &plus_trace, &flattened);
            ew_waves(prev, minus_trace, false, &speed, &minus_wave, &plus_wave);
            for (size_t m = 0; m < VARS; ++m) {
                rate[x - 1].q[m] = ew_directional((double)s->nx, carry.q[m], @X_MINUS@);
                carry.q[m] = ew_carry(@X_PLUS@, @X_INTERNAL@);
            }
            prev = plus_trace;
        }
        speed = fmax(speed, prev.speed);
        for (size_t m = 0; m < VARS; ++m) {
            rate[s->nx - 1].q[m] = ew_directional((double)s->nx, carry.q[m], 0.0);
            stats->boundary[0][m] += boundary.q[m] - prev.flux.q[m];
        }
    }
    stats->speeds[0] = speed;
    stats->flattened = flattened;
}

static void sweep_y(void *opaque, size_t worker)
{
    sweep *s = opaque;
    const size_t begin = s->nx * worker / s->workers;
    const size_t end = s->nx * (worker + 1) / s->workers;
    worker_stats *stats = &s->stats[worker];
    double speed = 0.0;
    size_t flattened = 0;
    for (size_t x = begin; x < end; ++x) {
        const face_state bottom = physical(s->state[x], true, pressure(&s->state[x]));
        s->y_upwind[x] = bottom;
        s->y_inc[x] = (ck_euler_state){{0}};
        speed = fmax(speed, bottom.speed);
        for (size_t m = 0; m < VARS; ++m) {
            stats->boundary[1][m] += bottom.flux.q[m];
        }
    }
    for (size_t y = 1; y < s->ny; ++y) {
        const ck_euler_state *row = s->state + y * s->nx;
        const size_t right = y + 1 < s->ny ? s->nx : 0;
        ck_euler_state *rate = s->rate + (y - 1) * s->nx;
        for (size_t x = begin; x < end; ++x) {
            face_state minus_trace, plus_trace;
            ck_euler_state minus_wave, plus_wave;
            traces(row - s->nx + x, row + x, row + right + x, true, &minus_trace, &plus_trace, &flattened);
            ew_waves(s->y_upwind[x], minus_trace, true, &speed, &minus_wave, &plus_wave);
            for (size_t m = 0; m < VARS; ++m) {
                const double directional = ew_directional((double)s->ny, s->y_inc[x].q[m], @Y_MINUS@);
                rate[x].q[m] = ew_accumulated(rate[x].q[m], directional);
                s->y_inc[x].q[m] = ew_carry(@Y_PLUS@, @Y_INTERNAL@);
            }
            s->y_upwind[x] = plus_trace;
        }
    }
    ck_euler_state *rate = s->rate + (s->ny - 1) * s->nx;
    for (size_t x = begin; x < end; ++x) {
        const face_state top = s->y_upwind[x];
        speed = fmax(speed, top.speed);
        for (size_t m = 0; m < VARS; ++m) {
            const double directional = ew_directional((double)s->ny, s->y_inc[x].q[m], 0.0);
            rate[x].q[m] = ew_accumulated(rate[x].q[m], directional);
            stats->boundary[1][m] -= top.flux.q[m];
        }
    }
    stats->speeds[1] = speed;
    stats->flattened += flattened;
}
