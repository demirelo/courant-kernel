# Recheck the Orszag–Tang vortex with independently rounded input

The original 1024² calculation missed the frozen 10⁻⁷ half-turn
threshold. Keep that result and the earlier reflected initialization
diagnostic unchanged. Add a separate prospective test of a reproducible
initialization method and a separate sensitivity study. No timing or Lanyon parity claim.

Enclose the analytic cell means with outward interval arithmetic
(Arb). Use exact physical constants including γ = 5/3 for initial
means, the same binary64 native solver and its rounded constants
for evolution. For each grid cell, require the lower and upper
enclosures for every conserved field to identify the same nearest
binary64 value (strict midpoint cell or exact zero). Evaluate all
indices directly. Separable one-dimensional factors may be reused.
Never generate one cell from a reflected cell, inspect parity before
rounding to choose a value, or project during evolution. Include a
second independent formulation based on endpoint antiderivatives
for every one-dimensional factor, plus complete-cell witnesses
across axes at all resolutions. Check analytic means, density,
pressure and exact half-turn of the rounded input. Include a one-ULP
rejection control, a wide interval, and a wrong Fourier frequency.

Keep 128, 256, 512 and 1024 squared, same integration and final
time, 8 partitions. Log input and output hashes, build identity,
orders and every original gate. Require all four resolutions pass
the original thresholds (including half-turn ≤10⁻⁷ and mass drift
≤10⁻⁹), finest normalized divergence below 0.1, and decreasing L1
density differences after conservative restriction. Retain raw failed
outcomes. Compare each new input with the direct initialization and
report maximum changes. Limit conclusions to this initial-value
experiment. It cannot repair or replace the failed run.
## Predictions and decisions

Correct rounding is odd. Predict exact initial half-turn symmetry
and zero final half-turn error for the correctly rounded case. This
alone tests the solver on symmetric data. If all four grids pass,
designate the independently rounded initial field as an additional
reference input for future studies with this analytic initial condition.
If any fail, withhold that designation. Do not change the existing
default initialization, primary outcome or any gate.

Run two independent sensitivity cases to t=0.5 at 1024² with PCG64
seeds 2026121503 and 2026121504. For every cell in C order take
one raw uint64. Its low bit selects positive or negative infinity
as the nextafter direction for energy only. Move that component by
exactly one representable value in every cell of a copy of the
rounded input. Keep all other components unchanged. Require a
nonzero initial half-turn defect. Predict nonzero final symmetry
errors above 10⁻¹², amplification between 10⁴ and 10¹¹, but no definite pass
prediction for the 10⁻⁷ threshold. Record whether each exceeds the
gate. Also report maximum and mean absolute component differences
from the rounded run, input versus output half-turn defects and
their ratio. Evaluate all original gates. Only if both cases pass
all gates may the report say the method tolerated both tested
energy perturbations. Otherwise retain an explicit failure for the
affected cases. Make no general robustness claim in either case.
