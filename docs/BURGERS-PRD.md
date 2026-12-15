# Nonlinear scalar benchmark

Target the two finite-volume examples in [Lanyon's Burgers note](https://lanyon.ai/research/burgers-equation/).
Use inviscid_burgers_1d.c at dd9b081228ea598daa1a097726a84246f94c075d
from lanyonai/BurgersEquation, Git blob 65d41a190456f818357605918dd62dd8d69457a4.
Pin the received bytes. These are local choices where the prompt is silent.

Use 128 uniform cells on [0,1] with checks at 64, 256, 512. Use exact
cell averages of sin(2πx) with periodic boundaries at t=.08 and .30.
Use an open pulse equal to 1 for .25≤x<.50 and zero elsewhere with
zero-gradient ghost cells, at t=.25 and .75. No interaction with the
boundary in the exact pulse at these times. Reference solutions use the
entropy branch of characteristics on either side of the stationary sine
shock and the analytic fan and shock for the pulse. Integrate each cell,
splitting at discontinuities. Check shock front x=.50+t/2 before .5,
then x=.25+sqrt(t/2). Check the shock to within 3 cells on 128 and up.

Use physical flux q²/2, scalar minmod of backward and forward differences,
local LF speed max(|left|,|right|), both signed fluctuations plus the
within-cell physical flux change, and SSPRK2 with fixed dt=T/ceil(T N/.3)
using the initial speed bound 1. Handle speed zero exactly. No clipping.
Gate complete steps on TV and extrema within 1e−11, and require measured
mass change to agree with the integrated stage-weighted boundary flux
within 1e−11. Report per-step energy increases. Require mean absolute error
below .04 on 128 and up, and L1 orders over 128 to 512 of at least 1.4
before the sine shock and .65 for shocked cases, except if the absolute
error is below 1e−10. Record failures without changing cutoffs.

Use identical drivers, step counts, one thread, equal compiler settings
(-O3 -flto -fno-fast-math -ffp-contract=off), same IO exclusions,
interleaved 10 pairs each order and new input on warmup. Report paired
medians and spread. If components are equivalent require max difference
≤1e−10, otherwise distinguish methods and withhold the speed ratio.
Scope real proofs to active formulas. Make no hosted or generation claim.
