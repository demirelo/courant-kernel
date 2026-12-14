/* Compile as one translation unit to export the stored, rounded operator. */
#include "../solver/ck_cheb.c"

void ck_export_rows(const ck_cheb_plan *p, double *out)
{
    for (size_t i = 0; i < p->cells; ++i) {
        const struct cell_weights w = p->ad2->weights[i];
        out[5*i] = w.center;
        out[5*i+1] = w.east;
        out[5*i+2] = w.west;
        out[5*i+3] = w.north;
        out[5*i+4] = w.south;
    }
}
