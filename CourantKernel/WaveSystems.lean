import CourantKernel.WaveFV

/-! Flux identities apply component by component, with the same speed
at both sides of each interface. Maxwell uses speed one on transverse
traces. Burgers uses max |q| and Euler uses a common signal speed. -/
namespace CourantKernel.WaveSystems
open PeriodicGrid
noncomputable section

theorem wave_plan_cfl (a T dx f n : ℝ) (ht : 0 ≤ T) (hx : 0 < dx)
    (hf : f ≤ 1) (hn : 0 < n) (hs : T * (|a| / dx) ≤ n*f) :
    SignedUpwind.CFL a (T/n) dx := by
  refine ⟨⟨div_nonneg ht hn.le,hx⟩, ?_⟩
  have h := hs.trans (mul_le_of_le_one_right hn.le hf)
  unfold SignedUpwind.courant
  field_simp at h ⊢
  linarith

def minus (s l r fl fr : ℝ) := (fr-fl-s*(r-l))/2
def plus (s l r fl fr : ℝ) := (fr-fl+s*(r-l))/2
def face (s l r fl fr : ℝ) := (fl+fr-s*(r-l))/2

theorem interface (s l r fl fr : ℝ) :
    minus s l r fl fr + plus s l r fl fr = fr - fl := by
  unfold minus plus
  ring

theorem cell_change (a b p l r q fp fl fr fq : ℝ) :
    plus a p l fp fl + minus b r q fr fq + (fr-fl) =
      face b r q fr fq - face a p l fp fl := by
  unfold plus minus face
  ring

theorem periodic_sum {G : PeriodicGrid} (s l r fl fr : State G) :
    (∑ i : Cell G, (plus (s (i-1)) (r (i-1)) (l i) (fr (i-1)) (fl i) +
      minus (s i) (r i) (l (i+1)) (fr i) (fl (i+1)) + (fr i-fl i))) = 0 := by
  let f := fun i => face (s i) (r i) (l (i+1)) (fr i) (fl (i+1))
  have eq (i : Cell G) : face (s (i-1)) (r (i-1)) (l i) (fr (i-1)) (fl i) =
      f (i-1) := by simp only [f, sub_add_cancel]
  simp only [cell_change, eq]
  rw [Finset.sum_sub_distrib]
  have shift : (∑ i, f (i-1)) = ∑ i, f i := by
    simpa [sub_eq_add_neg] using sum_cyclicShift f (-1 : Cell G)
  rw [shift]
  exact sub_self _

theorem rk_balance (m0 m1 m2 dt net0 net1 : ℝ) (h1 : m1 = m0+dt*net0)
    (h2 : m2 = m1+dt*net1) :
    (m0+m2)/2 - m0 = dt/2*(net0+net1) := by
  rw [h2,h1]
  ring

def burgers (x : ℝ) := x^2/2

theorem burgers_shock (l r : ℝ) :
    burgers r - burgers l = (r+l)/2*(r-l) := by
  unfold burgers
  ring

theorem burgers_speed (l r : ℝ) : |(r+l)/2| ≤ max |l| |r| := by
  rw [abs_div, abs_of_pos (by norm_num : (0:ℝ)<2)]
  linarith [abs_add_le r l, le_max_left |l| |r|, le_max_right |l| |r|]

/- Each Maxwell axis has two transverse pairs (e,b). The sign s is
+1 for (Ey,Bz) in x and (Ez,Bx) in y. It is −1 for the other two pairs. -/
def modes (s e b : ℝ) := (e+s*b,e-s*b)
def decode (s p n : ℝ) := ((p+n)/2,s*(p-n)/2)
def flux (s e b : ℝ) := (s*b,s*e)

theorem invert (s e b : ℝ) (hs : s = 1 ∨ s = -1) :
    decode s (modes s e b).1 (modes s e b).2 = (e,b) := by
  rcases hs with rfl|rfl <;> simp only [decode,modes,Prod.mk.injEq] <;> constructor <;> ring

theorem eigen (s e b : ℝ) (hs : s = 1 ∨ s = -1) :
    modes s (flux s e b).1 (flux s e b).2 = ((modes s e b).1,-(modes s e b).2) := by
  rcases hs with rfl|rfl <;> simp only [flux,modes,Prod.mk.injEq] <;> constructor <;> ring

theorem maxwell_split (l r fl fr : ℝ) :
    -(1/2)*((r-l)-(fr-fl)) = minus 1 l r fl fr ∧
    (1/2)*((r-l)+(fr-fl)) = plus 1 l r fl fr := by
  unfold minus plus
  constructor <;> ring

end
end CourantKernel.WaveSystems
