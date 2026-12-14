/* Include after defining FV1_EULER and the spatial component functions. */
void FV1_EULER(ck_fv1_plan *p, const double *restrict q, double *restrict out)
{
    const size_t n = p->cells;
    double *restrict left = p->left;
    double *restrict right = p->right;
    double *restrict left_wave = p->left_wave;
    double *restrict right_wave = p->right_wave;
    double *restrict diffusion_flux = p->diffusion_flux;

    fv1_reconstruct(p, q[n-1], q[0], q[1], &left[0], &right[0]);
    for (size_t i = 1; i < n-1; ++i) {
        fv1_reconstruct(p, q[i-1], q[i], q[i+1], &left[i], &right[i]);
    }
    fv1_reconstruct(p, q[n-2], q[n-1], q[0], &left[n-1], &right[n-1]);

    for (size_t i = 0; i < n-1; ++i) {
        fv1_waves(p, right[i], left[i+1], &left_wave[i], &right_wave[i]);
        diffusion_flux[i] = fv1_diffusion(p, q[i], q[i+1]);
    }
    fv1_waves(p, right[n-1], left[0], &left_wave[n-1], &right_wave[n-1]);
    diffusion_flux[n-1] = fv1_diffusion(p, q[n-1], q[0]);

    const double first_change = right_wave[n-1] + left_wave[0] +
                                fv1_cell_flux(p, left[0], right[0]);
    out[0] = q[0] - p->scale * (first_change - (diffusion_flux[0] - diffusion_flux[n-1]));
    for (size_t i = 1; i < n; ++i) {
        const double change = right_wave[i-1] + left_wave[i] +
                              fv1_cell_flux(p, left[i], right[i]);
        out[i] = q[i] - p->scale * (change - (diffusion_flux[i] - diffusion_flux[i-1]));
    }
}

#undef FV1_EULER
