import Mathlib.Analysis.Normed.Field.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Analysis.Normed.Group.Constructions
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
# Periodic-grid operators — the reusable spine

This module is Courant Kernel's public foundation. Downstream users work with
these types and predicates directly.

## Public surface
* `PeriodicGrid`, `PeriodicGrid.Cell`, `PeriodicGrid.State`
* `GridOperator` and the property predicates `GridOperator.OrderPreserving`,
  `TranslationEquivariant`, `SupNormNonexpansive`, `MassPreserving`
* `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant`

## How it composes
A concrete one-step scheme is a `GridOperator`. Prove it `OrderPreserving` and
`TranslationEquivariant` and its sup-norm stability follows for free from the
theorem above. Conservation is `MassPreserving`. The scheme modules in this
library are instances of exactly this pattern.
-/

namespace CourantKernel

noncomputable section

/-- A finite periodic grid with a strictly positive number of cells. -/
structure PeriodicGrid where
  cells : ℕ
  positive : 0 < cells

namespace PeriodicGrid

instance (G : PeriodicGrid) : NeZero G.cells :=
  ⟨Nat.ne_of_gt G.positive⟩

/-- Cell indices on a positive periodic grid. -/
abbrev Cell (G : PeriodicGrid) := ZMod G.cells

/-- Real-valued cell averages on a periodic grid. -/
abbrev State (G : PeriodicGrid) := Cell G → ℝ

end PeriodicGrid

/-- A one-step operator on real periodic-grid states. -/
abbrev GridOperator (G : PeriodicGrid) :=
  PeriodicGrid.State G → PeriodicGrid.State G

namespace GridOperator

/-- Add the same real constant to every cell. -/
def translate {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (c : ℝ) : PeriodicGrid.State G :=
  fun i => u i + c

/-- The finite-function sup norm supplied by Mathlib's Pi norm. -/
def supNorm {G : PeriodicGrid} (u : PeriodicGrid.State G) : ℝ :=
  ‖u‖

/-- Periodic discrete mass. -/
def mass {G : PeriodicGrid} (u : PeriodicGrid.State G) : ℝ :=
  ∑ i, u i

/-- Coordinatewise order preservation. -/
def OrderPreserving {G : PeriodicGrid} (U : GridOperator G) : Prop :=
  ∀ ⦃u v⦄, (∀ i, u i ≤ v i) → ∀ i, U u i ≤ U v i

/-- Constant-addition equivariance of a grid operator. -/
def TranslationEquivariant {G : PeriodicGrid} (U : GridOperator G) : Prop :=
  ∀ u c, U (translate u c) = translate (U u) c

/-- Two-state nonexpansiveness in the finite-function sup norm. -/
def SupNormNonexpansive {G : PeriodicGrid} (U : GridOperator G) : Prop :=
  ∀ u v, supNorm (U u - U v) ≤ supNorm (u - v)

/-- Preservation of periodic discrete mass. -/
def MassPreserving {G : PeriodicGrid} (U : GridOperator G) : Prop :=
  ∀ u, mass (U u) = mass u

/-- A monotone, constant-addition-equivariant grid operator is nonexpansive in the sup norm. -/
theorem supNormNonexpansive_of_orderPreserving_of_translationEquivariant
    {G : PeriodicGrid} (U : GridOperator G)
    (horder : OrderPreserving U)
    (htranslation : TranslationEquivariant U) :
    SupNormNonexpansive U := by
  intro u v
  unfold supNorm
  apply (pi_norm_le_iff_of_nonneg (norm_nonneg (u - v))).2
  intro i
  rw [Real.norm_eq_abs]
  have hinput (j : PeriodicGrid.Cell G) :
      |u j - v j| ≤ ‖u - v‖ := by
    simpa only [Pi.sub_apply, Real.norm_eq_abs] using
      (norm_le_pi_norm (f := u - v) j)
  have hlower : ∀ j, translate v (-‖u - v‖) j ≤ u j := by
    intro j
    have h := (abs_le.mp (hinput j)).1
    simp only [translate]
    linarith
  have hupper : ∀ j, u j ≤ translate v ‖u - v‖ j := by
    intro j
    have h := (abs_le.mp (hinput j)).2
    simp only [translate]
    linarith
  have houtLower := horder hlower i
  have houtUpper := horder hupper i
  rw [htranslation v (-‖u - v‖)] at houtLower
  rw [htranslation v ‖u - v‖] at houtUpper
  simp only [translate] at houtLower houtUpper
  apply abs_le.mpr
  constructor <;> simp only [Pi.sub_apply] <;> linarith

end GridOperator

end


end CourantKernel
