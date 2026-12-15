#include "../burgers_dg/adapter.c"

#define ACCESS_(degree) ck_dg_steps_public##degree
#define ACCESS(degree) ACCESS_(degree)

const burgers_dg_components *ACCESS(DEGREE)(void)
{
    return &pinned;
}
