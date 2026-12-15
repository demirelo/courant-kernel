#include "burgers2_internal.h"
#include "burgers2_quadrature.h"
#include "burgers2_volume_generated.h"

#include <math.h>

static const burgers2_node gauss2[2] = {
    {1, {1, -0.57735026918962576, 0}, {0, 1, -1.7320508075688773}},
    {1, {1, 0.57735026918962576, 0}, {0, 1, 1.7320508075688773}},
};

static inline void weak_volume(int width, const double *q, size_t points,
                               const burgers2_node *nodes, double *vx, double *vy)
{
    double qx[4][3];
    for (size_t x = 0; x < points; ++x) {
        for (int j = 0; j < width; ++j) {
            double value = 0;
            for (int i = 0; i < width; ++i) {
                value += q[i + width * j] * nodes[x].basis[i];
            }
            qx[x][j] = value;
        }
    }
    double value_x[4][3] = {{0}}, derivative_x[4][3] = {{0}};
    for (size_t y = 0; y < points; ++y) {
        for (size_t x = 0; x < points; ++x) {
            double value = 0;
            for (int j = 0; j < width; ++j) {
                value += qx[x][j] * nodes[y].basis[j];
            }
            const double flux = (0.5 * value * value) * nodes[x].weight * nodes[y].weight;
            for (int i = 0; i < width; ++i) {
                value_x[y][i] += flux * nodes[x].basis[i];
                derivative_x[y][i] += flux * nodes[x].derivative[i];
            }
        }
    }
    for (int j = 0; j < width; ++j) {
        for (int i = 0; i < width; ++i) {
            double x_volume = 0, y_volume = 0;
            for (size_t y = 0; y < points; ++y) {
                x_volume += derivative_x[y][i] * nodes[y].basis[j];
                y_volume += value_x[y][i] * nodes[y].derivative[j];
            }
            vx[i + width * j] = x_volume;
            vy[i + width * j] = y_volume;
        }
    }
}

static void gauss_p1(const double *q, double *vx, double *vy)
{
    weak_volume(2, q, 2, gauss2, vx, vy);
}

static void gauss_p2(const double *q, double *vx, double *vy)
{
    weak_volume(3, q, 4, burgers2_gauss4, vx, vy);
}

static inline double trace(const double *q, int width, int axis, int side, double tangent)
{
    const int ns = axis == 0 ? 1 : width;
    const int ts = axis == 0 ? width : 1;
    const double basis[3] = {1, tangent, 0.5 * (3 * tangent * tangent - 1)};
    double value = 0;
    for (int j = 0; j < width; ++j) {
        const double *modes = q + j * ts;
        double normal = modes[0] + side * modes[ns];
        if (width == 3) {
            normal += modes[2 * ns];
        }
        value += basis[j] * normal;
    }
    return value;
}

static double trace_p1(const double *q, int axis, int side, double tangent)
{
    return trace(q, 2, axis, side, tangent);
}

static double trace_p2(const double *q, int axis, int side, double tangent)
{
    return trace(q, 3, axis, side, tangent);
}

static double numerical_flux(int axis, double left, double right)
{
    (void)axis;
    const double speed = fmax(fabs(left), fabs(right));
    return 0.5 * ((0.5 * left * left + 0.5 * right * right) - speed * (right - left));
}

const ck_burgers2_components ck_burgers2_ops_generated_p1 = {ck_burgers2_generated_p1, trace_p1, numerical_flux};
const ck_burgers2_components ck_burgers2_ops_generated_p2 = {ck_burgers2_generated_p2, trace_p2, numerical_flux};
const ck_burgers2_components ck_burgers2_ops_gauss_p1 = {gauss_p1, trace_p1, numerical_flux};
const ck_burgers2_components ck_burgers2_ops_gauss_p2 = {gauss_p2, trace_p2, numerical_flux};
