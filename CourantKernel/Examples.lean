import CourantKernel.Grid

/-!
# Worked example: extending Courant Kernel

A downstream user's operator that is not part of the certified schemes. It shows
the reuse pattern: prove `OrderPreserving` + `TranslationEquivariant`, then get
`SupNormNonexpansive` for free from the spine theorem
`GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant`.

The operator here — a periodic forward shift `u ↦ u(· - 1)` — is deliberately not
one of the library's certified schemes, so its stability is genuinely *derived*
from the reusable spine rather than reproved from scratch.
-/

namespace CourantKernel
namespace Examples

noncomputable section

/-- Periodic forward shift by one cell: `shiftForward u i = u (i - 1)`. -/
def shiftForward {G : PeriodicGrid} : GridOperator G := fun u i => u (i - 1)

/-- The forward shift is coordinatewise order preserving: it merely relabels cells. -/
theorem shiftForward_orderPreserving {G : PeriodicGrid} :
    GridOperator.OrderPreserving (shiftForward (G := G)) := by
  intro u v h i
  exact h (i - 1)

/-- The forward shift commutes with adding a constant to every cell. -/
theorem shiftForward_translationEquivariant {G : PeriodicGrid} :
    GridOperator.TranslationEquivariant (shiftForward (G := G)) := by
  intro u c
  rfl

/-- Sup-norm nonexpansiveness of the forward shift, obtained **for free** by applying
the library's spine theorem to the two hypotheses above. -/
theorem shiftForward_supNormNonexpansive {G : PeriodicGrid} :
    GridOperator.SupNormNonexpansive (shiftForward (G := G)) :=
  GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
    _ shiftForward_orderPreserving shiftForward_translationEquivariant

end

end Examples
end CourantKernel
