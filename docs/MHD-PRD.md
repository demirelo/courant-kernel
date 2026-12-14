# Ideal MHD comparison

Use the [published scenarios](https://lanyon.ai/research/ideal-mhd/) and
[public components](https://github.com/lanyonai/IdealMHD/tree/beeff1a31d5b738edb877b08d8a32ce390509cb2/implementations)
ideal_mhd_1d.c and hyperbolic_ideal_mhd_2d.c. Verify their pinned Git
blob hashes in benchmarks/lanyon/upstream.json. The local settings below
fill gaps in the public prompts. No service, generation or proof parity.

Set μ₀ = 1, m=ρu, E=p/(γ−1)+(ρ|u|²+|B|²)/2, P=p+|B|²/2.
In direction i the mass, momentum, induction and energy fluxes are
mᵢ, m uᵢ+P eᵢ−BᵢB, B uᵢ−Bᵢu and (E+P)uᵢ−Bᵢ(u·B).
In 2D add ψ eᵢ to induction and flux c_h² Bᵢ for ψ. Use pure hyperbolic
GLM with c_h=3, no damping, no Powell terms and no cleaning energy.
Use max(|uᵢ|+c_fast,c_h) in 2D and |uᵢ|+c_fast in 1D. Use the standard
fast speed with squared discriminant (a²+vA²)²−4 a² Bᵢ²/ρ. Evaluate
it as (a²−vA²)² + 4 a² |B_transverse|²/ρ. Use conservative minmod,
local LF waves with maximum trace speed, unsplit SSPRK2 and CFL .35
based on the sum of directional maximum speeds divided by cell widths.
Clip the last time step to hit targets. If any reconstructed trace lacks
positive density or pressure, flatten that cell's slope and count it.
Retry the full step at half dt for a nonpositive stage or measured
stage CFL above .45. Hard stop after 12 retries, 200000 steps, nonfinite
values, negative discriminant or 3600 s per run. No pressure floors.

* Brio–Wu. Unit interval, outflow by nearest cell, γ=2, x jump at .5,
  Bx=.75, ρ=(1,.125), p=(1,.1), By=(1,−1), zero other B and velocity.
  Integrate to .1 with 256,512,1024,2048 and 16384 cells. Compare density,
  pressure and By to restricted 16384 conserved averages, requiring lower
  L1 error at 2048 than 256. This is self-convergence. Report wave positions,
  including the compound wave. Require Bx, uz and Bz unchanged and mass
  within 1e−10 of .5625. Check integrated flux balance within 1e−10.
* Orszag–Tang. Unit periodic square to .5 with 128²,256²,512²,1024²,
  γ=5/3, ρ=25/(36π), p=5/(12π), u=(−sin(2πy),sin(2πx),0),
  B=(−sin(2πy),sin(4πx),0)/sqrt(4π), ψ=0. Use analytic cell averages
  of conserved quantities. Require positive states, conserved integral
  errors ≤1e−9 and 180° symmetry errors ≤1e−7. Track energy components,
  centered div B, h mean(|div B|)/mean(|B|), ψ norms and pressure slices
  at y=.3125 and .4277. Require the normalized divergence below .1 at
  1024² and density L1 differences to fall overall on refinement. Save
  density and pressure images and animations. Report the GLM residual.

Probe 256 interface pairs per axis with NumPy default_rng(41793),
ρ,p uniform [.2,2], velocities and field components uniform [−1,1]
except fixed Bx in 1D, ψ uniform [−.1,.1] in 2D. Require flux, speed
and fluctuation differences ≤1e−12 max(1,|reference|) and check nonzero
limiter cases. If the published formulas differ, isolate equivalent
components or report no timing ratio. For any ratio require same
thread policy, compiler flags (-O3 -flto -fno-fast-math -ffp-contract=off),
binary64 inputs, step and retry counts, output work, both orders,
and field differences ≤1e−9. Include all retry work. Use a distinct
warm-up input, no answer reuse. Report any failed gates.

Use the scenario γ for its probes and Bx=.75 for 1D probes.
Allow at most 12 retries per time step. Interpolate pressure linearly
between the two adjacent cell centers at each requested y coordinate.
