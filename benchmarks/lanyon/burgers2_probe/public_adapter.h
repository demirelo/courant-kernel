#ifndef CK_BURGERS2_PUBLIC_ADAPTER_H
#define CK_BURGERS2_PUBLIC_ADAPTER_H

/* Degree p uses (p + 1)^2 doubles in x-fast mode order.
 * Axis is 0 for x or 1 for y. A trace side of -1 is the lower cell face.
 * Tangent is the other reference coordinate in [-1, 1].
 */
enum {
    CK_BURGERS2_PUBLIC_PHYSICAL_LEFT,
    CK_BURGERS2_PUBLIC_PHYSICAL_RIGHT,
    CK_BURGERS2_PUBLIC_SPEED_MINUS,
    CK_BURGERS2_PUBLIC_SPEED_PLUS,
    CK_BURGERS2_PUBLIC_WAVE_MINUS,
    CK_BURGERS2_PUBLIC_WAVE_PLUS,
    CK_BURGERS2_PUBLIC_FLUCT_MINUS,
    CK_BURGERS2_PUBLIC_FLUCT_PLUS,
    CK_BURGERS2_PUBLIC_RAW_COUNT
};

double ck_burgers2_public_p1_trace(const double *q, int axis, int side, double tangent);
double ck_burgers2_public_p2_trace(const double *q, int axis, int side, double tangent);
double ck_burgers2_public_p1_face_flux(int axis, double left, double right);
double ck_burgers2_public_p2_face_flux(int axis, double left, double right);

void ck_burgers2_public_p1_raw(int axis, double left, double right, double *out);
void ck_burgers2_public_p2_raw(int axis, double left, double right, double *out);
void ck_burgers2_public_p1_volume(int axis, const double *q, double *out);
void ck_burgers2_public_p2_volume(int axis, const double *q, double *out);
double ck_burgers2_public_p1_value(const double *q, double xi, double eta);
double ck_burgers2_public_p2_value(const double *q, double xi, double eta);

#endif
