# Prove the discrete half-turn prediction

Model real GLM MHD cells with parameters γ and χ, 9 components,
periodic square grid and fixed accepted step scales. Under a half turn,
density, out-of-plane components, total energy and ψ keep their sign.
In-plane momenta and magnetic fields change sign. Prove invariance
of gas pressure, admissibility, and both directional fast-wave speeds.
Prove the physical flux changes by the negative of that same sign
map on each axis. Include the χ² B_n cleaning flux.

Prove that the half turn reverses minmod traces even with the symmetric
positivity fallback. At a face it swaps the endpoints and negates
the transformed Rusanov flux. Prove commutation with divergence, both
SSPRK stages and any list of accepted fixed scales. Hence any exactly
symmetric initial state stays symmetric in this real discrete method.
Use the actual neighbor map (i,j) -> (−1−i,−1−j) modulo n.
Do not infer a bound for asymmetric inputs, controller behavior,
binary64 code, or a continuous solution. Add signature tests, axiom
audit and a sign-error control.
Use the assembled ψ flux. See mhd2_physical at solver/mhd2.c:63–65,
which multiplies the bare normal field by MHD2_CH squared. There is
no damping source. Prove speed invariance for the full
max(χ, |m_n/ρ| + c_fast), using the sum-of-squares discriminant in
mhd2_standard_speed. Keep all conclusions conditional on the real
discrete method with the indicated uniform parameters.
