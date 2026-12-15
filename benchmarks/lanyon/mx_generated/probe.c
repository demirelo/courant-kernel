/* Expose both private point operators to the independent dyadic tests. */
#include "mx2.c"
#include "mx_generated.h"
#include <fenv.h>

int ck_mx_probe(int generated, int direction, const ck_mx2_state input[4],
                ck_mx2_state output[7])
{
    if (fegetround() != FE_TONEAREST || (direction != 0 && direction != 1))
        return 1;
    const enum mx2_axis axis = direction == 0 ? MX2_X : MX2_Y;
    const ck_mx2_state a = input[0], b = input[1], c = input[2], d = input[3];
    if (generated) {
        mx_gen_reconstruct(axis, a, b, c, output, output + 1);
        mx_gen_reconstruct(axis, b, c, d, output + 2, output + 3);
        mx_gen_waves(axis, output[1], output[2], output + 4, output + 5);
        output[6] = mx_gen_volume(axis, output[0], output[1]);
    } else {
        mx2_reconstruct(axis, a, b, c, output, output + 1);
        mx2_reconstruct(axis, b, c, d, output + 2, output + 3);
        mx2_waves(axis, output[1], output[2], output + 4, output + 5);
        output[6] = mx2_volume(axis, output[0], output[1]);
    }
    return 0;
}
