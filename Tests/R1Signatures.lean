import CertifiedNumerics.ConvexUpdate

open CertifiedNumerics
open scoped BigOperators

noncomputable section

-- Exact public definition types from the signed R1 v1 bundle.
example : ∀ {G : PeriodicGrid}, PeriodicGrid.State G → ℝ → PeriodicGrid.State G :=
  @GridOperator.translate
example : ∀ {G : PeriodicGrid}, PeriodicGrid.State G → ℝ := @GridOperator.supNorm
example : ∀ {G : PeriodicGrid}, PeriodicGrid.State G → ℝ := @GridOperator.mass
example : ∀ {G : PeriodicGrid}, GridOperator G → Prop := @GridOperator.OrderPreserving
example : ∀ {G : PeriodicGrid}, GridOperator G → Prop := @GridOperator.TranslationEquivariant
example : ∀ {G : PeriodicGrid}, GridOperator G → Prop := @GridOperator.SupNormNonexpansive
example : ∀ {G : PeriodicGrid}, GridOperator G → Prop := @GridOperator.MassPreserving
example : ∀ (G : PeriodicGrid) (K : Type*), ShiftFamily G K → K →
    PeriodicGrid.Cell G ≃ PeriodicGrid.Cell G :=
  @ShiftFamily.shiftEquiv
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K}, StateDependentStencil G K S → GridOperator G :=
  @StateDependentStencil.update
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K}, StateDependentStencil G K S →
      PeriodicGrid.State G → Matrix (PeriodicGrid.Cell G) (PeriodicGrid.Cell G) ℝ :=
  @StateDependentStencil.coefficientMatrix
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K}, StateDependentStencil G K S → Prop :=
  @StateDependentStencil.InducedColumnStochastic
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K}, FixedStencil G K S → GridOperator G :=
  @FixedStencil.update
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K}, FixedStencil G K S → StateDependentStencil G K S :=
  @FixedStencil.toStateDependent

-- Definition bodies are frozen separately from their theorem statements.
example {G : PeriodicGrid} (u : PeriodicGrid.State G) (c : ℝ) :
    GridOperator.translate u c = fun i => u i + c := rfl
example {G : PeriodicGrid} (u : PeriodicGrid.State G) :
    GridOperator.supNorm u = ‖u‖ := rfl
example {G : PeriodicGrid} (u : PeriodicGrid.State G) :
    GridOperator.mass u = ∑ i, u i := rfl
example {G : PeriodicGrid} {K : Type*} (S : ShiftFamily G K) (k : K) :
    S.shiftEquiv k = Equiv.addRight (S.offset k) := rfl
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    W.update u j = ∑ k, W.weight u j k * u (j + S.offset k) := rfl
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) :
    W.coefficientMatrix u = fun j i => ∑ k, if j + S.offset k = i then W.weight u j k else 0 := rfl
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (A : FixedStencil G K S)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    A.update u j = ∑ k, A.weight k * u (j + S.offset k) := rfl

-- Exact theorem-type pins for all signed R1 targets.
example : ∀ {G : PeriodicGrid} (U : GridOperator G),
    GridOperator.OrderPreserving U → GridOperator.TranslationEquivariant U →
      GridOperator.SupNormNonexpansive U :=
  @GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) (lower upper : ℝ),
    (∀ k, lower ≤ u (j + S.offset k)) → (∀ k, u (j + S.offset k) ≤ upper) →
      lower ≤ W.update u j ∧ W.update u j ≤ upper :=
  @StateDependentStencil.update_local_range
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) (lower upper : ℝ),
    (∀ i, lower ≤ u i) → (∀ i, u i ≤ upper) →
      ∀ j, lower ≤ W.update u j ∧ W.update u j ≤ upper :=
  @StateDependentStencil.update_global_range
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G), (∀ i, 0 ≤ u i) → ∀ j, 0 ≤ W.update u j :=
  @StateDependentStencil.update_nonnegative
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    W.update u j = ∑ i, W.coefficientMatrix u j i * u i :=
  @StateDependentStencil.update_eq_coefficientMatrix
example : ∀ {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    ∑ i, W.coefficientMatrix u j i = 1 :=
  @StateDependentStencil.coefficientMatrix_rowStochastic
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (W : StateDependentStencil G K S)
    (hcolumn : StateDependentStencil.InducedColumnStochastic W) :
      GridOperator.MassPreserving W.update :=
  StateDependentStencil.update_massPreserving_of_inducedColumnStochastic W hcolumn
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (A : FixedStencil G K S) :
      GridOperator.OrderPreserving A.update := FixedStencil.update_orderPreserving A
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (A : FixedStencil G K S) :
      GridOperator.TranslationEquivariant A.update := FixedStencil.update_translationEquivariant A
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (A : FixedStencil G K S) :
      GridOperator.SupNormNonexpansive A.update := FixedStencil.update_supNormNonexpansive A
example {G : PeriodicGrid} {K : Type*} [Fintype K] [Nonempty K]
    {S : ShiftFamily G K} (A : FixedStencil G K S) :
      GridOperator.MassPreserving A.update := FixedStencil.update_massPreserving A
example : ∃ W : StateDependentStencil StateDependentNegativeControl.grid Bool
      StateDependentNegativeControl.shifts,
    StateDependentNegativeControl.IsSwitchingStencil W ∧
      ¬ GridOperator.OrderPreserving W.update ∧
      ¬ GridOperator.TranslationEquivariant W.update ∧
      ¬ GridOperator.SupNormNonexpansive W.update ∧
      ¬ GridOperator.MassPreserving W.update :=
  StateDependentNegativeControl.exists_switchingStencil_with_contract_failures
