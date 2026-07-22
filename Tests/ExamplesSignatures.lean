import CourantKernel.Examples

open CourantKernel

noncomputable section

-- A downstream user defines their own operator and gets stability for free.
example : ∀ {G : PeriodicGrid}, GridOperator G := @Examples.shiftForward
example : ∀ {G : PeriodicGrid},
    GridOperator.OrderPreserving (Examples.shiftForward (G := G)) :=
  @Examples.shiftForward_orderPreserving
example : ∀ {G : PeriodicGrid},
    GridOperator.TranslationEquivariant (Examples.shiftForward (G := G)) :=
  @Examples.shiftForward_translationEquivariant
example : ∀ {G : PeriodicGrid},
    GridOperator.SupNormNonexpansive (Examples.shiftForward (G := G)) :=
  @Examples.shiftForward_supNormNonexpansive

end
