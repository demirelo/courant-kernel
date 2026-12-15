/* This probe is included after the native solver and pinned adapter. */
static double pec_probe_gap(ck_pec_state a, ck_pec_state b)
{
    double worst = 0.0;
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        if (!isfinite(a.v[m]) || !isfinite(b.v[m])) {
            return INFINITY;
        }
        worst = fmax(worst, fabs(a.v[m] - b.v[m]));
    }
    return worst;
}

static ck_pec_state pec_probe_sample(uint64_t *seed)
{
    ck_pec_state q;
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        *seed = *seed * UINT64_C(6364136223846793005) + UINT64_C(1);
        q.v[m] = (double)(*seed >> 11) * 0x1p-52 - 1.0;
    }
    return q;
}

double pec_pinned_probe(void)
{
    double worst = 0.0;
    uint64_t seed = UINT64_C(4137977);
    for (enum pec_axis axis = PEC_X; axis <= PEC_Y; ++axis) {
        for (size_t i = 0; i < 256; ++i) {
            const ck_pec_state a = pec_probe_sample(&seed);
            const ck_pec_state b = i % 2 == 0 ? pec_reflect(axis, a) : pec_probe_sample(&seed);
            const ck_pec_state c = pec_probe_sample(&seed);
            ck_pec_state lm, lp, rm, rp;
            worst = fmax(worst, pec_probe_gap(pec_flux(axis, a), pec_upstream_flux(axis, a)));
            pec_waves(axis, a, b, &lm, &lp);
            pec_upstream_waves(axis, a, b, &rm, &rp);
            worst = fmax(worst, fmax(pec_probe_gap(lm, rm), pec_probe_gap(lp, rp)));
            pec_reconstruct(axis, a, b, c, &lm, &lp);
            pec_upstream_reconstruct(axis, a, b, c, &rm, &rp);
            worst = fmax(worst, fmax(pec_probe_gap(lm, rm), pec_probe_gap(lp, rp)));
            worst = fmax(worst, pec_probe_gap(pec_volume(axis, a, b), pec_upstream_volume(axis, a, b)));
        }
    }
    return worst;
}
