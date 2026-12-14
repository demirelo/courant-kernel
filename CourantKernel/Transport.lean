import CourantKernel.Stencil
import Mathlib.Tactic.LinearCombination

/-!
# Unsplit signed-upwind transport on periodic grids

The directional Courant numbers are signed. A number `ν = a * dt / dx`
includes the velocity, time step, and cell width on one axis. The update
subtracts all directional upwind flux differences from the same input state.
-/

namespace CourantKernel.Transport

open Stencil

/-- Upwind face flux with the directional time-step factor included. -/
def upwindFlux (ν uLeft uRight : ℚ) : ℚ :=
  ν * (if 0 ≤ ν then uLeft else uRight)

private def upwindOffset (n : ℕ) [NeZero n] (ν : ℚ) : Fin n :=
  if 0 ≤ ν then -1 else 1

/-- Taps for simultaneous upwind transport along two periodic axes. -/
def upwind2D (nx ny : ℕ) [NeZero nx] [NeZero ny] (νx νy : ℚ) :
    List (ℚ × (Fin nx × Fin ny)) :=
  [(1 - (|νx| + |νy|), 0),
   (|νx|, (upwindOffset nx νx, 0)),
   (|νy|, (0, upwindOffset ny νy))]

/-- Taps for simultaneous upwind transport along three periodic axes. -/
def upwind3D (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz] (νx νy νz : ℚ) :
    List (ℚ × (Fin nx × Fin ny × Fin nz)) :=
  [(1 - (|νx| + |νy| + |νz|), 0),
   (|νx|, (upwindOffset nx νx, 0, 0)),
   (|νy|, (0, upwindOffset ny νy, 0)),
   (|νz|, (0, 0, upwindOffset nz νz))]

/-- The 2D tap list is valid exactly under the sum CFL bound. -/
theorem upwind2D_valid_iff (nx ny : ℕ) [NeZero nx] [NeZero ny] (νx νy : ℚ) :
    Valid (upwind2D nx ny νx νy) ↔ |νx| + |νy| ≤ 1 := by
  constructor
  · intro h
    exact sub_nonneg.mp (h.1 (1 - (|νx| + |νy|), 0) (by simp [upwind2D]))
  · intro h
    refine ⟨?_, ?_⟩
    · simp [upwind2D, sub_nonneg, h]
    · simp [weightSum, upwind2D]

/-- The 3D tap list is valid exactly under the sum CFL bound. -/
theorem upwind3D_valid_iff (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz] (νx νy νz : ℚ) :
    Valid (upwind3D nx ny nz νx νy νz) ↔ |νx| + |νy| + |νz| ≤ 1 := by
  constructor
  · intro h
    exact sub_nonneg.mp (h.1 (1 - (|νx| + |νy| + |νz|), 0) (by simp [upwind3D]))
  · intro h
    refine ⟨?_, ?_⟩
    · simp [upwind3D, sub_nonneg, h]
    · simp [weightSum, upwind3D]
      ring

private theorem abs_courant (a dt dx : ℚ) (hdt : 0 ≤ dt) (hdx : 0 < dx) :
    |a * dt / dx| = dt * (|a| / dx) := by
  rw [abs_div, abs_mul, abs_of_nonneg hdt, abs_of_pos hdx]
  ring

/-- The 2D CFL bound in terms of physical velocities and cell widths. -/
theorem upwind2D_physical_valid_iff (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (ax ay dt dx dy : ℚ) (hdt : 0 ≤ dt) (hdx : 0 < dx) (hdy : 0 < dy) :
    Valid (upwind2D nx ny (ax * dt / dx) (ay * dt / dy)) ↔
      dt * (|ax| / dx + |ay| / dy) ≤ 1 := by
  rw [upwind2D_valid_iff, abs_courant ax dt dx hdt hdx, abs_courant ay dt dy hdt hdy, mul_add]

/-- The 3D CFL bound in terms of physical velocities and cell widths. -/
theorem upwind3D_physical_valid_iff (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (ax ay az dt dx dy dz : ℚ) (hdt : 0 ≤ dt) (hdx : 0 < dx) (hdy : 0 < dy) (hdz : 0 < dz) :
    Valid (upwind3D nx ny nz (ax * dt / dx) (ay * dt / dy) (az * dt / dz)) ↔
      dt * (|ax| / dx + |ay| / dy + |az| / dz) ≤ 1 := by
  rw [upwind3D_valid_iff, abs_courant ax dt dx hdt hdx,
    abs_courant ay dt dy hdt hdy, abs_courant az dt dz hdt hdz, mul_add, mul_add]

private theorem sample_upwind (n : ℕ) [NeZero n] (ν : ℚ) (j : Fin n) (f : Fin n → ℚ) :
    f (j + upwindOffset n ν) = (if 0 ≤ ν then f (j - 1) else f (j + 1)) := by
  by_cases h : 0 ≤ ν <;> simp [upwindOffset, h, sub_eq_add_neg]

private theorem weighted_flux (ν uLeft uCenter uRight : ℚ) :
    |ν| * (if 0 ≤ ν then uLeft else uRight) - |ν| * uCenter =
      -(upwindFlux ν uCenter uRight - upwindFlux ν uLeft uCenter) := by
  by_cases h : 0 ≤ ν
  · simp [upwindFlux, h, abs_of_nonneg h]
  · simp [upwindFlux, h, abs_of_neg (lt_of_not_ge h)]
    ring

/-- The 2D stencil equals the unsplit conservative flux update for either velocity sign. -/
theorem upwind2D_formula (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (u : Fin nx × Fin ny → ℚ) (i : Fin nx × Fin ny) :
    step (upwind2D nx ny νx νy) u i =
      u i -
        (upwindFlux νx (u i) (u (i.1 + 1, i.2)) - upwindFlux νx (u (i.1 - 1, i.2)) (u i)) -
        (upwindFlux νy (u i) (u (i.1, i.2 + 1)) - upwindFlux νy (u (i.1, i.2 - 1)) (u i)) := by
  rcases i with ⟨ix, iy⟩
  have hx : u ((ix, iy) + (upwindOffset nx νx, 0)) =
      (if 0 ≤ νx then u (ix - 1, iy) else u (ix + 1, iy)) := by
    simpa only [Prod.mk_add_mk, add_zero] using sample_upwind nx νx ix (fun j => u (j, iy))
  have hy : u ((ix, iy) + (0, upwindOffset ny νy)) =
      (if 0 ≤ νy then u (ix, iy - 1) else u (ix, iy + 1)) := by
    simpa only [Prod.mk_add_mk, add_zero] using sample_upwind ny νy iy (fun j => u (ix, j))
  simp only [step, upwind2D, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero,
    hx, hy]
  linear_combination weighted_flux νx (u (ix - 1, iy)) (u (ix, iy)) (u (ix + 1, iy)) +
    weighted_flux νy (u (ix, iy - 1)) (u (ix, iy)) (u (ix, iy + 1))

/-- The 3D stencil equals the unsplit conservative flux update for either velocity sign. -/
theorem upwind3D_formula (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (u : Fin nx × Fin ny × Fin nz → ℚ) (i : Fin nx × Fin ny × Fin nz) :
    step (upwind3D nx ny nz νx νy νz) u i =
      u i -
        (upwindFlux νx (u i) (u (i.1 + 1, i.2.1, i.2.2)) -
          upwindFlux νx (u (i.1 - 1, i.2.1, i.2.2)) (u i)) -
        (upwindFlux νy (u i) (u (i.1, i.2.1 + 1, i.2.2)) -
          upwindFlux νy (u (i.1, i.2.1 - 1, i.2.2)) (u i)) -
        (upwindFlux νz (u i) (u (i.1, i.2.1, i.2.2 + 1)) -
          upwindFlux νz (u (i.1, i.2.1, i.2.2 - 1)) (u i)) := by
  rcases i with ⟨ix, iy, iz⟩
  have hx : u ((ix, iy, iz) + (upwindOffset nx νx, 0, 0)) =
      (if 0 ≤ νx then u (ix - 1, iy, iz) else u (ix + 1, iy, iz)) := by
    simpa only [Prod.mk_add_mk, add_zero] using sample_upwind nx νx ix (fun j => u (j, iy, iz))
  have hy : u ((ix, iy, iz) + (0, upwindOffset ny νy, 0)) =
      (if 0 ≤ νy then u (ix, iy - 1, iz) else u (ix, iy + 1, iz)) := by
    simpa only [Prod.mk_add_mk, add_zero] using sample_upwind ny νy iy (fun j => u (ix, j, iz))
  have hz : u ((ix, iy, iz) + (0, 0, upwindOffset nz νz)) =
      (if 0 ≤ νz then u (ix, iy, iz - 1) else u (ix, iy, iz + 1)) := by
    simpa only [Prod.mk_add_mk, add_zero] using sample_upwind nz νz iz (fun j => u (ix, iy, j))
  simp only [step, upwind3D, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero,
    hx, hy, hz]
  linear_combination
    weighted_flux νx (u (ix - 1, iy, iz)) (u (ix, iy, iz)) (u (ix + 1, iy, iz)) +
    weighted_flux νy (u (ix, iy - 1, iz)) (u (ix, iy, iz)) (u (ix, iy + 1, iz)) +
    weighted_flux νz (u (ix, iy, iz - 1)) (u (ix, iy, iz)) (u (ix, iy, iz + 1))

theorem upwind2D_mass (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (hCFL : |νx| + |νy| ≤ 1) (u : Fin nx × Fin ny → ℚ) :
    (∑ i, step (upwind2D nx ny νx νy) u i) = ∑ i, u i := by
  exact step_mass ((upwind2D_valid_iff nx ny νx νy).mpr hCFL) u

theorem upwind3D_mass (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (hCFL : |νx| + |νy| + |νz| ≤ 1) (u : Fin nx × Fin ny × Fin nz → ℚ) :
    (∑ i, step (upwind3D nx ny nz νx νy νz) u i) = ∑ i, u i := by
  exact step_mass ((upwind3D_valid_iff nx ny nz νx νy νz).mpr hCFL) u

theorem upwind2D_range (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (hCFL : |νx| + |νy| ≤ 1) (u : Fin nx × Fin ny → ℚ)
    (lo hi : ℚ) (hlo : ∀ i, lo ≤ u i) (hhi : ∀ i, u i ≤ hi) (i : Fin nx × Fin ny) :
    lo ≤ step (upwind2D nx ny νx νy) u i ∧ step (upwind2D nx ny νx νy) u i ≤ hi := by
  exact step_range ((upwind2D_valid_iff nx ny νx νy).mpr hCFL) hlo hhi i

theorem upwind3D_range (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (hCFL : |νx| + |νy| + |νz| ≤ 1) (u : Fin nx × Fin ny × Fin nz → ℚ)
    (lo hi : ℚ) (hlo : ∀ i, lo ≤ u i) (hhi : ∀ i, u i ≤ hi) (i : Fin nx × Fin ny × Fin nz) :
    lo ≤ step (upwind3D nx ny nz νx νy νz) u i ∧ step (upwind3D nx ny nz νx νy νz) u i ≤ hi := by
  exact step_range ((upwind3D_valid_iff nx ny nz νx νy νz).mpr hCFL) hlo hhi i

theorem upwind2D_sup_diff (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (hCFL : |νx| + |νy| ≤ 1) (u v : Fin nx × Fin ny → ℚ)
    (bound : ℚ) (h : ∀ i, |u i - v i| ≤ bound) (i : Fin nx × Fin ny) :
    |step (upwind2D nx ny νx νy) u i - step (upwind2D nx ny νx νy) v i| ≤ bound := by
  exact step_sup_diff ((upwind2D_valid_iff nx ny νx νy).mpr hCFL) h i

theorem upwind3D_sup_diff (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (hCFL : |νx| + |νy| + |νz| ≤ 1) (u v : Fin nx × Fin ny × Fin nz → ℚ)
    (bound : ℚ) (h : ∀ i, |u i - v i| ≤ bound) (i : Fin nx × Fin ny × Fin nz) :
    |step (upwind3D nx ny nz νx νy νz) u i - step (upwind3D nx ny nz νx νy νz) v i| ≤ bound := by
  exact step_sup_diff ((upwind3D_valid_iff nx ny nz νx νy νz).mpr hCFL) h i

end CourantKernel.Transport
