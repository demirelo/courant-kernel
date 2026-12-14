/* Shared spatial loop. Define MX2_EULER, MX2_RECONSTRUCT, MX2_WAVES and
 * MX2_VOLUME before including this file. */
void MX2_EULER(ck_mx2_plan *p, const ck_mx2_state *restrict q, ck_mx2_state *restrict out)
{
    const size_t n = p->info.n;
    for (enum mx2_axis axis = MX2_X; axis <= MX2_Y; ++axis) {
        for (size_t y = 0; y < n; ++y) {
            const size_t row = n * y;
            const size_t previous_row = y == 0 ? n * (n - 1) : row - n;
            const size_t next_row = y + 1 == n ? 0 : row + n;
            for (size_t x = 0; x < n; ++x) {
                const size_t i = row + x;
                const size_t previous = axis == MX2_X ? row + (x == 0 ? n - 1 : x - 1)
                                                      : previous_row + x;
                const size_t next = axis == MX2_X ? row + (x + 1 == n ? 0 : x + 1)
                                                  : next_row + x;
                MX2_RECONSTRUCT(axis, q[previous], q[i], q[next], &p->left[i], &p->right[i]);
            }
        }
        for (size_t y = 0; y < n; ++y) {
            const size_t row = n * y;
            const size_t next_row = y + 1 == n ? 0 : row + n;
            for (size_t x = 0; x < n; ++x) {
                const size_t i = row + x;
                const size_t next = axis == MX2_X ? row + (x + 1 == n ? 0 : x + 1)
                                                  : next_row + x;
                MX2_WAVES(axis, p->right[i], p->left[next], &p->minus[i], &p->plus[i]);
            }
        }
        for (size_t y = 0; y < n; ++y) {
            const size_t row = n * y;
            const size_t previous_row = y == 0 ? n * (n - 1) : row - n;
            for (size_t x = 0; x < n; ++x) {
                const size_t i = row + x;
                const size_t previous = axis == MX2_X ? row + (x == 0 ? n - 1 : x - 1)
                                                      : previous_row + x;
                const ck_mx2_state volume = MX2_VOLUME(axis, p->left[i], p->right[i]);
                for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
                    const double change = (p->plus[previous].v[m] + p->minus[i].v[m]) + volume.v[m];
                    const double start = axis == MX2_X ? q[i].v[m] : out[i].v[m];
                    out[i].v[m] = start - p->scale * change;
                }
            }
        }
    }
}

#undef MX2_EULER
#undef MX2_RECONSTRUCT
#undef MX2_WAVES
#undef MX2_VOLUME
