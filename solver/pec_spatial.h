/* Instantiate the shared SSPRK2 spatial stage with PEC_EULER,
 * PEC_RECONSTRUCT, PEC_WAVES and PEC_VOLUME. */
static void PEC_EULER(ck_pec_plan *plan, const ck_pec_state *restrict q, ck_pec_state *restrict out)
{
    const size_t n = plan->info.n;
    for (enum pec_axis axis = PEC_X; axis <= PEC_Y; ++axis) {
        const size_t stride = axis == PEC_X ? 1 : n;
        for (size_t line = 0; line < n; ++line) {
            const size_t start = axis == PEC_X ? line * n : line;
            for (size_t j = 0; j < n; ++j) {
                const size_t i = start + stride * j;
                const ck_pec_state before = j == 0 ? pec_reflect(axis, q[i]) : q[i - stride];
                const ck_pec_state after = j + 1 == n ? pec_reflect(axis, q[i]) : q[i + stride];
                PEC_RECONSTRUCT(axis, before, q[i], after, &plan->left[j], &plan->right[j]);
            }
            ck_pec_state unused, incoming;
            PEC_WAVES(axis, pec_reflect(axis, plan->left[0]), plan->left[0], &unused, &incoming);
            for (size_t j = 0; j < n; ++j) {
                const size_t i = start + stride * j;
                const ck_pec_state exterior = j + 1 == n ? pec_reflect(axis, plan->right[j])
                                                         : plan->left[j + 1];
                ck_pec_state minus, plus;
                PEC_WAVES(axis, plan->right[j], exterior, &minus, &plus);
                const ck_pec_state volume = PEC_VOLUME(axis, plan->left[j], plan->right[j]);
                for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
                    const double change = (incoming.v[m] + minus.v[m]) + volume.v[m];
                    const double value = axis == PEC_X ? q[i].v[m] : out[i].v[m];
                    out[i].v[m] = value - plan->scale * change;
                }
                incoming = plus;
            }
        }
    }
}

#undef PEC_EULER
#undef PEC_RECONSTRUCT
#undef PEC_WAVES
#undef PEC_VOLUME
