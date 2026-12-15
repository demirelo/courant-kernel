/* Local coordinates after unwrapping the normal and transverse seams. */
typedef struct {
    PIN(_coordinates) c[2];
    PIN(_state) u[2];
} normal_pair;

typedef struct {
    PIN(_coordinates) c[4];
    PIN(_state) u[4];
} tangent_pairs;

static inline PIN(_coordinates) position(
    size_t axis, double normal, size_t tangent, double transverse)
{
    double xyz[3] = {0.0, 0.0, 0.0};
    xyz[axis] = normal;
    if (tangent < ADAPTER_D) {
        xyz[tangent] = transverse;
    }
#if ADAPTER_D == 2
    return (PIN(_coordinates)){xyz[0], xyz[1]};
#else
    return (PIN(_coordinates)){xyz[0], xyz[1], xyz[2]};
#endif
}

static inline normal_pair normal_cells(
    size_t axis, double dx, const double *field, size_t i, size_t j)
{
    return (normal_pair){{position(axis, 0.0, ADAPTER_D, 0.0), position(axis, dx, ADAPTER_D, 0.0)},
                         {{field[i]}, {field[j]}}};
}

static inline tangent_pairs transverse_cells(
    size_t n, size_t axis, size_t tangent, double dx, const double *field, size_t i, size_t j, int inspect)
{
    const PIN(_coordinates) coords[4] = {
        position(axis, 0.0, tangent, -dx), position(axis, 0.0, tangent, dx),
        position(axis, dx, tangent, -dx), position(axis, dx, tangent, dx),
    };
    size_t im, ip, jm, jp;
#ifdef CK_VG_NORMAL_ONLY
    if (!inspect) {
        /* Diagnostic comparison omits transverse loads. Probe calls still
         * evaluate the true gradient in this image. */
        im = ip = i;
        jm = jp = j;
    } else
#else
    (void)inspect;
#endif
    {
        const size_t stride = ck_vg_stride(n, tangent);
        im = ck_vg_neighbor(i, n, stride, 0);
        ip = ck_vg_neighbor(i, n, stride, 1);
        jm = ck_vg_neighbor(j, n, stride, 0);
        jp = ck_vg_neighbor(j, n, stride, 1);
    }
    return (tangent_pairs){{coords[0], coords[1], coords[2], coords[3]},
                           {{field[im]}, {field[ip]}, {field[jm]}, {field[jp]}}};
}

#define NORMAL(pair) &(pair).c[0], &(pair).c[1], &(pair).u[0], &(pair).u[1]
#define TANGENT(pair) &(pair).c[0], &(pair).c[1], &(pair).c[2], &(pair).c[3], \
    &(pair).u[0], &(pair).u[1], &(pair).u[2], &(pair).u[3]

#if ADAPTER_D == 2
#define VG_X_TANGENTS const tangent_pairs y = transverse_cells(n, 0, 1, dx, field, i, j, probe != NULL);
#define VG_Y_TANGENTS const tangent_pairs x = transverse_cells(n, 1, 0, dx, field, i, j, probe != NULL);
#define VG_X_GRAD_ARGS NORMAL(q), TANGENT(y)
#define VG_Y_GRAD_ARGS TANGENT(x), NORMAL(q)
#define VG_GRADIENT_UPSTREAM(g) (PIN(_gradient)){(g).interface_f_x, (g).interface_f_y}
#define VG_GRADIENT_Z(g) 0.0
#else
#define VG_X_TANGENTS                                                         \
    const tangent_pairs y = transverse_cells(n, 0, 1, dx, field, i, j, probe != NULL); \
    const tangent_pairs z = transverse_cells(n, 0, 2, dx, field, i, j, probe != NULL);
#define VG_Y_TANGENTS                                                         \
    const tangent_pairs x = transverse_cells(n, 1, 0, dx, field, i, j, probe != NULL); \
    const tangent_pairs z = transverse_cells(n, 1, 2, dx, field, i, j, probe != NULL);
#define VG_Z_TANGENTS                                                         \
    const tangent_pairs x = transverse_cells(n, 2, 0, dx, field, i, j, probe != NULL); \
    const tangent_pairs y = transverse_cells(n, 2, 1, dx, field, i, j, probe != NULL);
#define VG_X_GRAD_ARGS NORMAL(q), TANGENT(y), TANGENT(z)
#define VG_Y_GRAD_ARGS TANGENT(x), NORMAL(q), TANGENT(z)
#define VG_Z_GRAD_ARGS TANGENT(x), TANGENT(y), NORMAL(q)
#define VG_GRADIENT_UPSTREAM(g) (PIN(_gradient)){(g).interface_f_x, (g).interface_f_y, (g).interface_f_z}
#define VG_GRADIENT_Z(g) (g).interface_f_z
#endif

#define VG_PINNED_DIFFUSION(axis, index, tangents, args)                                         \
    static inline double public_##axis##_diffusion(                                              \
        size_t n, double dx, double viscosity, const double *field, size_t i, size_t j,          \
        ck_viscous_grids_probe_result *probe)                                                     \
    {                                                                                            \
        const PIN(_parameters) parameters = {viscosity};                                         \
        const normal_pair q = normal_cells(index, dx, field, i, j);                              \
        tangents                                                                                 \
        PIN(_centered_diffusion_interface_state) state;                                          \
        PIN(_centered_diffusion_interface_gradient) gradient;                                    \
        PIN(_centered_diffusion_##axis##_interface_state)(NORMAL(q), &parameters, &state);         \
        PIN(_centered_diffusion_##axis##_interface_gradient)(args, &parameters, &gradient);        \
        const PIN(_coordinates) xf = position(index, 0.5 * dx, ADAPTER_D, 0.0);                    \
        const PIN(_state) face_state = {state.interface_f};                                       \
        PIN(_gradient) face_gradient = VG_GRADIENT_UPSTREAM(gradient);                             \
        PIN(_diffusive_flux) result;                                                             \
        PIN(_##axis##_diffusive_flux)(&xf, &parameters, &face_state, &face_gradient, &result);      \
        if (probe != NULL) {                                                                     \
            probe->interface_state = state.interface_f;                                          \
            probe->gradient[0] = gradient.interface_f_x;                                        \
            probe->gradient[1] = gradient.interface_f_y;                                        \
            probe->gradient[2] = VG_GRADIENT_Z(gradient);                                        \
        }                                                                                        \
        return result.diffusive_flux_f;                                                           \
    }

VG_PINNED_DIFFUSION(x, 0, VG_X_TANGENTS, VG_X_GRAD_ARGS)
VG_PINNED_DIFFUSION(y, 1, VG_Y_TANGENTS, VG_Y_GRAD_ARGS)
#if ADAPTER_D == 3
VG_PINNED_DIFFUSION(z, 2, VG_Z_TANGENTS, VG_Z_GRAD_ARGS)
#endif
#undef VG_PINNED_DIFFUSION
#undef VG_X_TANGENTS
#undef VG_Y_TANGENTS
#undef VG_Z_TANGENTS
#undef VG_X_GRAD_ARGS
#undef VG_Y_GRAD_ARGS
#undef VG_Z_GRAD_ARGS
#undef VG_GRADIENT_UPSTREAM
#undef VG_GRADIENT_Z
#undef NORMAL
#undef TANGENT
