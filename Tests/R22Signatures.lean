import CourantKernel.TensorStep

namespace CourantKernel.TensorStep
open Spectral

example : ∀ (z : ℂ) (_hx : z.re ≤ 0) (_hr : ‖z‖ ≤ 1),
    ‖response z‖ ≤ 1 :=
  @contractive

example : ∀ (xx yy zz xy xz yz sx sy sz tx ty tz : ℝ)
    (_hx : |xy| + |xz| ≤ 2*xx) (_hy : |xy| + |yz| ≤ 2*yy) (_hz : |xz| + |yz| ≤ 2*zz)
    (_hsx : sx^2 ≤ tx) (_hsy : sy^2 ≤ ty) (_hsz : sz^2 ≤ tz),
    0 ≤ xx*tx + yy*ty + zz*tz + xy*sx*sy + xz*sx*sz + yz*sy*sz :=
  @dissipative

example : ∀ (θ : ℝ), Real.sin θ ^ 2 ≤ 4 * Real.sin (θ/2) ^ 2 :=
  @trig_bound

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (u : I → ℂ) (j : I),
    first x (first y u) j = cross x y u j :=
  @mixed

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (a b : ℂ) (u : I → ℂ) (j : I),
    a * first x (first y u) j + b * first y (first x u) j =
      (a+b) * cross x y u j :=
  @skew_cancel

example : ∀ {I : Type*} [AddCommGroup I] (x y z : I) (d b c a : ℂ) (u : I → ℂ) (j : I),
    difference x y z d b c a u j = d * second x u j +
      b * first x (first y u) j + c * first x (first z u) j - a * first x u j :=
  @directional

example : ∀ {I : Type*} [AddCommGroup I] (x y z : I) (a b c xx yy zz xy yx xz zx yz zy : ℂ)
    (u : I → ℂ) (j : I),
    difference x y z xx xy xz a u j + difference y x z yy yx yz b u j +
      difference z x y zz zx zy c u j =
    row ⟨x, y, z, a, b, c, xx, yy, zz, xy+yx, xz+zx, yz+zy⟩ u j :=
  @face_row

example : ∀ {I : Type*} [AddCommGroup I] (r : Row I) (χ : AddChar I ℂ) (x y z : ℝ)
    (_hx : phase χ r.x x) (_hy : phase χ r.y y) (_hz : phase χ r.z z),
    symbol r χ =
      -4 * (r.xx * (Real.sin (x/2) : ℂ)^2 + r.yy * (Real.sin (y/2) : ℂ)^2 +
        r.zz * (Real.sin (z/2) : ℂ)^2 +
        r.xy * Real.sin x * Real.sin y + r.xz * Real.sin x * Real.sin z +
        r.yz * Real.sin y * Real.sin z) -
      2 * (r.ax * Real.sin x + r.ay * Real.sin y + r.az * Real.sin z) * Complex.I :=
  @symbol_phase

example : ∀ {I : Type*} [AddCommGroup I] (r : Row I) (χ : AddChar I ℂ) (x y z : ℝ)
    (_hx : phase χ r.x x) (_hy : phase χ r.y y) (_hz : phase χ r.z z),
    ‖symbol r χ‖ ≤
      4 * (‖r.xx‖ + ‖r.yy‖ + ‖r.zz‖ + ‖r.xy‖ + ‖r.xz‖ + ‖r.yz‖) +
      2 * (‖r.ax‖ + ‖r.ay‖ + ‖r.az‖) :=
  @symbol_bound

example : ∀ {I : Type*} [AddCommGroup I] (x y z : I) (a b c xx yy zz xy xz yz : ℝ) (χ : AddChar I ℂ)
    (p q t : ℝ) (_hp : phase χ x p) (_hq : phase χ y q) (_ht : phase χ z t)
    (_hx : |xy| + |xz| ≤ 2*xx) (_hy : |xy| + |yz| ≤ 2*yy) (_hz : |xz| + |yz| ≤ 2*zz)
    (_hb : 4*(|xx|+|yy|+|zz|) + |xy|+|xz|+|yz| + |a|+|b|+|c| ≤ 1),
    ‖response (symbol (scaled x y z a b c xx yy zz xy xz yz) χ)‖ ≤ 1 :=
  @stable_mode

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (r : Row I) (c : AddChar I ℂ → ℂ),
    row r (inverse c) = inverse (fun χ => symbol r χ * c χ) :=
  @diagonal

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (r : Row I) (c : AddChar I ℂ → ℂ),
    step r (inverse c) = inverse (fun χ => response (symbol r χ) * c χ) :=
  @diagonal_step

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (r : Row I) (k : ℕ) (u : I → ℂ),
    synthesize r k u = (step r)^[k] u :=
  @synthesize_eq

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (r : Row I) (k : ℕ) (u : I → ℂ),
    ∑ j, synthesize r k u j = ∑ j, u j :=
  @mass

end CourantKernel.TensorStep
