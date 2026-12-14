/* Include after defining BURGERS_EULER and the spatial components. */
double BURGERS_EULER(ck_burgers_plan *p, const double *restrict q, double *restrict next)
{
    const size_t n = p->n;
    double *restrict left = p->left;
    double *restrict right = p->right;
    double *restrict minus = p->left_wave;
    double *restrict plus = p->right_wave;

    reconstruct(p, q[p->periodic ? n-1 : 0], q[0], q[1], &left[0], &right[0]);
    for (size_t i = 1; i < n-1; ++i) {
        reconstruct(p, q[i-1], q[i], q[i+1], &left[i], &right[i]);
    }
    reconstruct(p, q[n-2], q[n-1], q[p->periodic ? 0 : n-1], &left[n-1], &right[n-1]);

    for (size_t i = 0; i < n-1; ++i) {
        fluctuations(p, right[i], left[i+1], &minus[i], &plus[i]);
    }

    double net_boundary_flux = 0.0;
    if (p->periodic) {
        fluctuations(p, right[n-1], left[0], &minus[n-1], &plus[n-1]);
    } else {
        /* The ghost and interior traces coincide at each open face. */
        minus[n-1] = 0.0;
        plus[n-1] = 0.0;
        net_boundary_flux = physical_flux(p, left[0]) - physical_flux(p, right[n-1]);
    }

    next[0] = q[0] - p->scale * (plus[n-1] + minus[0] +
                                 (physical_flux(p, right[0]) - physical_flux(p, left[0])));
    for (size_t i = 1; i < n; ++i) {
        const double inside = physical_flux(p, right[i]) - physical_flux(p, left[i]);
        next[i] = q[i] - p->scale * (plus[i-1] + minus[i] + inside);
    }
    return net_boundary_flux;
}

#undef BURGERS_EULER
