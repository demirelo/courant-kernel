import CourantKernel.WaveSystems

namespace CourantKernel.WaveSystems
open PeriodicGrid

example : ∀ (a T dx f n : ℝ) (_ht : 0 ≤ T) (_hx : 0 < dx)
    (_hf : f ≤ 1) (_hn : 0 < n) (_hs : T * (|a| / dx) ≤ n*f),
    SignedUpwind.CFL a (T/n) dx :=
  @wave_plan_cfl

example : ∀ (s l r fl fr : ℝ),
    minus s l r fl fr + plus s l r fl fr = fr - fl :=
  @interface

example : ∀ (a b p l r q fp fl fr fq : ℝ),
    plus a p l fp fl + minus b r q fr fq + (fr-fl) =
      face b r q fr fq - face a p l fp fl :=
  @cell_change

example : ∀ {G : PeriodicGrid} (s l r fl fr : State G),
    (∑ i : Cell G, (plus (s (i-1)) (r (i-1)) (l i) (fr (i-1)) (fl i) +
      minus (s i) (r i) (l (i+1)) (fr i) (fl (i+1)) + (fr i-fl i))) = 0 :=
  @periodic_sum

example : ∀ (m0 m1 m2 dt net0 net1 : ℝ) (_h1 : m1 = m0+dt*net0)
    (_h2 : m2 = m1+dt*net1),
    (m0+m2)/2 - m0 = dt/2*(net0+net1) :=
  @rk_balance

example : ∀ (l r : ℝ),
    burgers r - burgers l = (r+l)/2*(r-l) :=
  @burgers_shock

example : ∀ (l r : ℝ), |(r+l)/2| ≤ max |l| |r| :=
  @burgers_speed

example : ∀ (s e b : ℝ) (_hs : s = 1 ∨ s = -1),
    decode s (modes s e b).1 (modes s e b).2 = (e,b) :=
  @invert

example : ∀ (s e b : ℝ) (_hs : s = 1 ∨ s = -1),
    modes s (flux s e b).1 (flux s e b).2 = ((modes s e b).1,-(modes s e b).2) :=
  @eigen

example : ∀ (l r fl fr : ℝ),
    -(1/2)*((r-l)-(fr-fl)) = minus 1 l r fl fr ∧
    (1/2)*((r-l)+(fr-fl)) = plus 1 l r fl fr :=
  @maxwell_split

end CourantKernel.WaveSystems
