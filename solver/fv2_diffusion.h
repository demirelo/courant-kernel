/* Include after defining FV2_DIFFUSION and fv2_diffusive_face. */
void FV2_DIFFUSION(ck_fv2_plan *p, const double *restrict q, double *restrict next)
{
    const size_t n = p->n;
    double *restrict y_flux = p->y_flux;
    for (size_t row = 0; row < n; ++row) {
        const size_t base = row * n;
        const size_t above = row == n-1 ? 0 : base + n;
        for (size_t x = 0; x < n; ++x) {
            y_flux[base+x] = fv2_diffusive_face(p, q[base+x], q[above+x]);
        }
    }
    for (size_t row = 0; row < n; ++row) {
        const size_t base = row * n;
        const size_t below = row == 0 ? p->cells - n : base - n;
        for (size_t x = 0; x < n; ++x) {
            const size_t i = base + x;
            next[i] = q[i] + p->scale * (y_flux[i] - y_flux[below+x]);
        }
    }
}

#undef FV2_DIFFUSION
