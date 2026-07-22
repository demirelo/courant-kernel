import CourantKernel.FloatBridge

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.FloatBridge

noncomputable section

/-! ## Non-vacuity witness: the identity rounding oracle

The R8 theorems quantify over an abstract `RoundingModel` whose `round_spec` is an *assumed*
`(1+δ)` contract. To guard against vacuity — a hypothesis no model can satisfy — we exhibit a
genuine inhabitant: the identity oracle `fl = id`, which rounds every argument with `δ = 0` and
therefore satisfies Higham's relative-error contract at the binary64 unit roundoff `2⁻⁵³`. It
is the sharpest possible witness (zero rounding error), and it makes the headline theorems
concrete: they apply to a real `RoundingModel`, at a concrete grid, state, and cell. -/

/-- The identity rounding oracle: `fl = id`, `u = 2⁻⁵³`, with `δ = 0` witnessing `round_spec`. -/
def Rid : RoundingModel where
  fl := id
  unitRoundoff := binary64UnitRoundoff
  unitRoundoff_pos := binary64UnitRoundoff_pos
  round_spec := fun x => ⟨0, by rw [abs_zero]; exact binary64UnitRoundoff_pos.le, by simp⟩

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

/-- A concrete admissible constant state on `gridTwo`: `v ≡ 1`, so `‖v‖∞ ≤ U = 1`. -/
private def onesTwo : PeriodicGrid.State gridTwo := fun _ => 1

private theorem onesTwo_le_one : ∀ i, |onesTwo i| ≤ 1 := fun _ => by norm_num [onesTwo]

-- Concrete admissible advection data: `a = 2 > 0`, `dt = 1`, `dx = 4`, so `ν = 1/2 ∈ [0,1]`.
private theorem cfl_two_one_four : CFL 2 1 4 :=
  ⟨⟨by norm_num, by norm_num⟩, by norm_num [courant]⟩

/-- **Non-vacuity of the headline**: `flUpdate_error_le_update` applied to the identity oracle
at concrete data. The computed prepared-weight step matches the certified `SignedUpwind.update`
to within `γ₂(2⁻⁵³)·1`. -/
example :
    |flUpdate Rid (courant 2 1 4) onesTwo 0 - update 2 1 4 onesTwo 0|
      ≤ gamma 2 Rid.unitRoundoff * 1 :=
  flUpdate_error_le_update Rid 2 1 4 (courant 2 1 4) 1
    (by norm_num) cfl_two_one_four rfl binary64_two_mul_lt_one onesTwo onesTwo_le_one 0

/-- The runtime-`1−ν` variant `flUpdateRoundedW0_error_le_update` on the same concrete data,
bounded by `γ₃(2⁻⁵³)·1`. -/
example :
    |flUpdateRoundedW0 Rid (courant 2 1 4) onesTwo 0 - update 2 1 4 onesTwo 0|
      ≤ gamma 3 Rid.unitRoundoff * 1 :=
  flUpdateRoundedW0_error_le_update Rid 2 1 4 (courant 2 1 4) 1
    (by norm_num) cfl_two_one_four rfl binary64_three_mul_lt_one onesTwo onesTwo_le_one 0

end
