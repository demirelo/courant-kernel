/* Include after defining WAVE1_UPDATE and the three component functions. */
void WAVE1_UPDATE(ck_wave1_plan *p, const double *restrict q, double *restrict next)
{
    const size_t n = p->n;
    double *restrict left = p->left;
    double *restrict right = p->right;
    double *restrict left_wave = p->left_wave;
    double *restrict right_wave = p->right_wave;

    reconstruct(p, q[n-1], q[0], q[1], &left[0], &right[0]);
    for (size_t i = 1; i < n-1; ++i) {
        reconstruct(p, q[i-1], q[i], q[i+1], &left[i], &right[i]);
    }
    reconstruct(p, q[n-2], q[n-1], q[0], &left[n-1], &right[n-1]);
    for (size_t i = 0; i < n-1; ++i) {
        waves(p, right[i], left[i+1], &left_wave[i], &right_wave[i]);
    }
    waves(p, right[n-1], left[0], &left_wave[n-1], &right_wave[n-1]);

    next[0] = q[0] - p->scale * (right_wave[n-1] + left_wave[0] + cell_flux(p, left[0], right[0]));
    for (size_t i = 1; i < n; ++i) {
        next[i] = q[i] - p->scale * (right_wave[i-1] + left_wave[i] + cell_flux(p, left[i], right[i]));
    }
}

#undef WAVE1_UPDATE
