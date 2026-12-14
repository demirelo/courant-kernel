# Burgers benchmark plan

Use the domains, cases, fixed time schedule, numerical method, component pin and gates in [the Burgers benchmark specification](../../../docs/BURGERS-PRD.md). The pin uses local Lax–Friedrichs waves. The article explains Roe averaging separately. [Public article](https://lanyon.ai/research/burgers-equation/) · [Pinned C components](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_1d.c)

- Locate the numerical shock at the interior interface with the largest downward jump in the two adjacent cell averages. On a tie, use the first interface from the left. Use the same rule in all shocked cases. Measure the distance from the analytic shock in units of cell widths.
- Integrate periodic sine cell averages with the entropy characteristic branch on each side of the center. Split cells at the shock. Integrate fan and plateau contributions separately for the open pulse.
- Check an independent conservative-flux stencil on signed, mixed and zero states, with both periodic and open boundaries. Include a case with nonzero boundary mass flux.
- Check periodic or open total variation at every complete SSPRK2 step. Compare measured mass change with accumulated stage-weighted face flux and report the largest single-step energy increase.
- Time the native and adapted components after passing the invariants and absolute error gates. Publish two-order paired medians and measured spread. Use the distinct-input warm-up and fresh/reuse protocol.
