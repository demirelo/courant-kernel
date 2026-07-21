import CertifiedNumerics.ConvexUpdate

open CertifiedNumerics

#check PeriodicGrid.positive
#check ShiftFamily.shiftEquiv

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩
private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

private def twoShifts : ShiftFamily gridTwo Bool :=
  ⟨fun k => if k then 1 else 0⟩

example : 0 < gridOne.cells := gridOne.positive
example : 0 < gridTwo.cells := gridTwo.positive

example : twoShifts.shiftEquiv false (0 : PeriodicGrid.Cell gridTwo) = 0 := by
  norm_num [twoShifts, ShiftFamily.shiftEquiv]

example : twoShifts.shiftEquiv true (0 : PeriodicGrid.Cell gridTwo) = 1 := by
  norm_num [twoShifts, ShiftFamily.shiftEquiv]
