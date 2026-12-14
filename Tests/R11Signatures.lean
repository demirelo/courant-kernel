import CourantKernel.Transport
import CourantKernel.Trace
import CourantKernel.Surrogate

namespace CourantKernel.Stencil

example : ∀ {I : Type*} [Add I] {s : List (ℚ × I)}
    (_hweights : ∀ t ∈ s, 0 ≤ t.1) {u v : I → ℚ}
    (_huv : ∀ j, u j ≤ v j) (i : I), step s u i ≤ step s v i :=
  @step_order

example : ∀ {I : Type*} [Add I] {s : List (ℚ × I)} (_hs : Valid s) (c : ℚ) (i : I),
    step s (fun _ => c) i = c :=
  @step_const

example : ∀ {I : Type*} [Add I] {s : List (ℚ × I)} (_hs : Valid s)
    {u : I → ℚ} {lo hi : ℚ}
    (_hlo : ∀ j, lo ≤ u j) (_hhi : ∀ j, u j ≤ hi) (i : I),
    lo ≤ step s u i ∧ step s u i ≤ hi :=
  @step_range

example : ∀ {I : Type*} [Add I] {s : List (ℚ × I)} (_hs : Valid s)
    {u : I → ℚ} (_hu : ∀ j, 0 ≤ u j) (i : I), 0 ≤ step s u i :=
  @step_nonneg

example : ∀ {I : Type*} [AddGroup I] [Fintype I] {s : List (ℚ × I)}
    (_hs : Valid s) (u : I → ℚ),
    (∑ i, step s u i) = ∑ i, u i :=
  @step_mass

example : ∀ {I : Type*} [Add I] {s : List (ℚ × I)} (_hs : Valid s)
    {u v : I → ℚ} {bound : ℚ} (_h : ∀ j, |u j - v j| ≤ bound) (i : I),
    |step s u i - step s v i| ≤ bound :=
  @step_sup_diff

example : ∀ {I : Type*} [Add I] (s : List (ℚ × I)) (u : I → ℚ) (i : I),
    (step s u i : ℝ) = stepReal s (fun j => (u j : ℝ)) i :=
  @step_cast

example : ∀ {I : Type*} [Add I] {n : ℕ} (index : I ≃ Fin n)
    (s : List (ℚ × I)) (values : Vector ℚ n) (i : I),
    (stepVector index s values).get (index i) =
      step s (fun j => values.get (index j)) i :=
  @stepVector_get

example : ∀ {I : Type*} [Add I] {n : ℕ} (index : I ≃ Fin n) (s : List (ℚ × I))
    (steps : ℕ) (values : Vector ℚ n) (i : I),
    (run index s steps values).get (index i) =
      ((step s)^[steps] (fun j => values.get (index j))) i :=
  @run_get

example : ∀ {G : PeriodicGrid} (a dt dx : ℚ)
    (_hstep : SignedUpwind.StepAdmissible (dt : ℝ) (dx : ℝ))
    (u : G.Cell → ℚ) (i : G.Cell),
    (step (signedUpwindTaps (G := G) a dt dx) u i : ℝ) =
      SignedUpwind.update (a : ℝ) (dt : ℝ) (dx : ℝ) (fun j => (u j : ℝ)) i :=
  @signedUpwindTaps_cast

end CourantKernel.Stencil

namespace CourantKernel.Surrogate

example : ∀ {I : Type*} [Add I] {n : ℕ} (layout : I ≃ Fin n) (net : List (Layer I))
    (x : Vector ℚ n) (i : I),
    (evaluate layout net x).get (layout i) = predict net (fun j => x.get (layout j)) i :=
  @evaluate_get

example : ∀ {I : Type*} [Add I] {net : List (Layer I)} (_h : Valid net)
    {u v : I → ℚ} {ε : ℚ} (_huv : ∀ j, |u j - v j| ≤ ε) (i : I),
    |predict net u i - predict net v i| ≤ ε :=
  @predict_stable

example : ∀ {I : Type*} [Add I] {net : List (Layer I)} (_h : Valid net)
    {u : I → ℚ} {lo hi : ℚ} (_hz : 0 ≤ hi)
    (_hl : ∀ j, lo ≤ u j) (_hh : ∀ j, u j ≤ hi) (i : I),
    lo ≤ predict net u i ∧ predict net u i ≤ hi :=
  @predict_range

example : ∀ {I : Type*} [Add I] {net : List (Layer I)} (_h : Valid net)
    (_linear : ∀ l ∈ net, l.relu = false) {u : I → ℚ} {lo hi : ℚ}
    (_hl : ∀ j, lo ≤ u j) (_hh : ∀ j, u j ≤ hi) (i : I),
    lo ≤ predict net u i ∧ predict net u i ≤ hi :=
  @predict_range_linear

example : ∀ {I : Type*} [AddGroup I] [Fintype I] {net : List (Layer I)} (_h : Valid net)
    (_linear : ∀ l ∈ net, l.relu = false) (u : I → ℚ),
    (∑ i, predict net u i) = ∑ i, u i :=
  @predict_mass

example : ∀ {I : Type*} [AddGroup I] [Fintype I] {net : List (Layer I)} (_h : Valid net)
    {u : I → ℚ} (_hu : ∀ i, 0 ≤ u i), (∑ i, predict net u i) = ∑ i, u i :=
  @predict_mass_nonneg

example : ∀ {I : Type*} [Add I] {net : List (Layer I)} (_h : Valid net)
    (v : I → ℚ) (w : ℕ → I → ℚ) (ε δ : ℚ)
    (_hi : ∀ j, |v j - w 0 j| ≤ ε)
    (_hd : ∀ k j, |predict net (w k) j - w (k+1) j| ≤ δ)
    (n : ℕ) (i : I), |(predict net)^[n] v i - w n i| ≤ ε + n * δ :=
  @rollout_error

end CourantKernel.Surrogate

namespace CourantKernel.Transport

open Stencil

example : ∀ (nx ny : ℕ) [NeZero nx] [NeZero ny] (νx νy : ℚ),
    Valid (upwind2D nx ny νx νy) ↔ |νx| + |νy| ≤ 1 :=
  @upwind2D_valid_iff

example : ∀ (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz] (νx νy νz : ℚ),
    Valid (upwind3D nx ny nz νx νy νz) ↔ |νx| + |νy| + |νz| ≤ 1 :=
  @upwind3D_valid_iff

example : ∀ (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (ax ay dt dx dy : ℚ) (_hdt : 0 ≤ dt) (_hdx : 0 < dx) (_hdy : 0 < dy),
    Valid (upwind2D nx ny (ax * dt / dx) (ay * dt / dy)) ↔
      dt * (|ax| / dx + |ay| / dy) ≤ 1 :=
  @upwind2D_physical_valid_iff

example : ∀ (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (ax ay az dt dx dy dz : ℚ) (_hdt : 0 ≤ dt) (_hdx : 0 < dx) (_hdy : 0 < dy) (_hdz : 0 < dz),
    Valid (upwind3D nx ny nz (ax * dt / dx) (ay * dt / dy) (az * dt / dz)) ↔
      dt * (|ax| / dx + |ay| / dy + |az| / dz) ≤ 1 :=
  @upwind3D_physical_valid_iff

example : ∀ (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (u : Fin nx × Fin ny → ℚ) (i : Fin nx × Fin ny),
    step (upwind2D nx ny νx νy) u i =
      u i -
        (upwindFlux νx (u i) (u (i.1 + 1, i.2)) - upwindFlux νx (u (i.1 - 1, i.2)) (u i)) -
        (upwindFlux νy (u i) (u (i.1, i.2 + 1)) - upwindFlux νy (u (i.1, i.2 - 1)) (u i)) :=
  @upwind2D_formula

example : ∀ (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (u : Fin nx × Fin ny × Fin nz → ℚ) (i : Fin nx × Fin ny × Fin nz),
    step (upwind3D nx ny nz νx νy νz) u i =
      u i -
        (upwindFlux νx (u i) (u (i.1 + 1, i.2.1, i.2.2)) -
          upwindFlux νx (u (i.1 - 1, i.2.1, i.2.2)) (u i)) -
        (upwindFlux νy (u i) (u (i.1, i.2.1 + 1, i.2.2)) -
          upwindFlux νy (u (i.1, i.2.1 - 1, i.2.2)) (u i)) -
        (upwindFlux νz (u i) (u (i.1, i.2.1, i.2.2 + 1)) -
          upwindFlux νz (u (i.1, i.2.1, i.2.2 - 1)) (u i)) :=
  @upwind3D_formula

example : ∀ (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (_hCFL : |νx| + |νy| ≤ 1) (u : Fin nx × Fin ny → ℚ),
    (∑ i, step (upwind2D nx ny νx νy) u i) = ∑ i, u i :=
  @upwind2D_mass

example : ∀ (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (_hCFL : |νx| + |νy| + |νz| ≤ 1) (u : Fin nx × Fin ny × Fin nz → ℚ),
    (∑ i, step (upwind3D nx ny nz νx νy νz) u i) = ∑ i, u i :=
  @upwind3D_mass

example : ∀ (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (_hCFL : |νx| + |νy| ≤ 1) (u : Fin nx × Fin ny → ℚ)
    (lo hi : ℚ) (_hlo : ∀ i, lo ≤ u i) (_hhi : ∀ i, u i ≤ hi) (i : Fin nx × Fin ny),
    lo ≤ step (upwind2D nx ny νx νy) u i ∧ step (upwind2D nx ny νx νy) u i ≤ hi :=
  @upwind2D_range

example : ∀ (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (_hCFL : |νx| + |νy| + |νz| ≤ 1) (u : Fin nx × Fin ny × Fin nz → ℚ)
    (lo hi : ℚ) (_hlo : ∀ i, lo ≤ u i) (_hhi : ∀ i, u i ≤ hi) (i : Fin nx × Fin ny × Fin nz),
    lo ≤ step (upwind3D nx ny nz νx νy νz) u i ∧ step (upwind3D nx ny nz νx νy νz) u i ≤ hi :=
  @upwind3D_range

example : ∀ (nx ny : ℕ) [NeZero nx] [NeZero ny]
    (νx νy : ℚ) (_hCFL : |νx| + |νy| ≤ 1) (u v : Fin nx × Fin ny → ℚ)
    (bound : ℚ) (_h : ∀ i, |u i - v i| ≤ bound) (i : Fin nx × Fin ny),
    |step (upwind2D nx ny νx νy) u i - step (upwind2D nx ny νx νy) v i| ≤ bound :=
  @upwind2D_sup_diff

example : ∀ (nx ny nz : ℕ) [NeZero nx] [NeZero ny] [NeZero nz]
    (νx νy νz : ℚ) (_hCFL : |νx| + |νy| + |νz| ≤ 1) (u v : Fin nx × Fin ny × Fin nz → ℚ)
    (bound : ℚ) (_h : ∀ i, |u i - v i| ≤ bound) (i : Fin nx × Fin ny × Fin nz),
    |step (upwind3D nx ny nz νx νy νz) u i - step (upwind3D nx ny nz νx νy νz) v i| ≤ bound :=
  @upwind3D_sup_diff

end CourantKernel.Transport

namespace CourantKernel.Binary64

example : ∀ (rs : List Term) (acc : ℕ) (_h : check acc rs = true),
    finite (result acc rs) = true :=
  @result_finite

example : ∀ (rs : List Term) (acc : ℕ),
    |units (result acc rs) * scale - (units acc * scale + exactDot rs)| ≤ budget acc rs :=
  @dot_error_le

example :  StrictMono magnitude :=
  @magnitude_strictMono

example : ∀ (m : ℕ), 0 ≤ magnitude m :=
  @magnitude_nonneg

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true), finite b = true :=
  @rounds_finite

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true),
    signBit ≤ b ↔ x < 0 ∨ (x = 0 ∧ negZero = true) :=
  @rounds_sign

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true)
    (_hmid : (magnitude (b % signBit) + magnitude (b % signBit + 1)) * scale = 2 * |x|),
    b % signBit % 2 = 0 :=
  @rounds_even_at_upper_midpoint

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true) (_hnonzero : b % signBit ≠ 0)
    (_hmid : (magnitude (b % signBit - 1) + magnitude (b % signBit)) * scale = 2 * |x|),
    b % signBit % 2 = 0 :=
  @rounds_even_at_lower_midpoint

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true),
    let m := b % signBit
    (magnitude (m - 1) + magnitude m) * scale ≤ 2 * |x| ∧
      2 * |x| ≤ (magnitude m + magnitude (m + 1)) * scale :=
  @rounds_midpoints

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true),
    let m := b % signBit
    let err := magnitude m * scale - |x|
    (-((magnitude (m + 1) - magnitude m) * scale) ≤ 2 * err) ∧
      2 * err ≤ (magnitude m - magnitude (m - 1)) * scale :=
  @rounds_local_error

example : ∀ {x : ℤ} {negZero : Bool} {b : ℕ}
    (_h : rounds x negZero b = true) (c : ℕ),
    |units b * scale - x| ≤ |units c * scale - x| :=
  @rounds_nearest

example : ∀ (acc : ℕ) (rs : List Term) (_h : check acc rs = true),
    NearestTrace acc rs :=
  @check_nearest

example : ∀ {I : Type*} [Add I] (s : List (ℚ × I)) (u : I → ℚ) (i : I)
    (rs : List Term) (_h : operands rs = samples s u i),
    |decode (result 0 rs) - Stencil.step s u i| ≤ (budget 0 rs : ℚ) / (scale : ℚ)^2 :=
  @trace_error_le

end CourantKernel.Binary64
