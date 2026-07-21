import CertifiedNumerics.Minmod

open CertifiedNumerics
open CertifiedNumerics.Minmod

noncomputable section

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩

private instance : Subsingleton (PeriodicGrid.Cell gridOne) := by
  change Subsingleton (ZMod 1)
  exact ZMod.subsingleton_iff.mpr rfl

example : sourceMinmod 2 3 = 2 := by
  norm_num [sourceMinmod, Lanyon.LinearAdvection1D.minmod]

example : sourceMinmod (-2) (-3) = -2 := by
  norm_num [sourceMinmod, Lanyon.LinearAdvection1D.minmod]

example : sourceMinmod (-2) 3 = 0 := by
  norm_num [sourceMinmod, Lanyon.LinearAdvection1D.minmod]

example :
    Lanyon.LinearAdvection1D.leftReconstruction 3 5 7 = 4 ∧
      Lanyon.LinearAdvection1D.rightReconstruction 3 5 7 = 6 := by
  norm_num [Lanyon.LinearAdvection1D.leftReconstruction,
    Lanyon.LinearAdvection1D.rightReconstruction,
    Lanyon.LinearAdvection1D.minmod]

example (j : PeriodicGrid.Cell gridOne) :
    slope (fun _ : PeriodicGrid.Cell gridOne => (7 : ℝ)) j = 0 := by
  norm_num [CertifiedNumerics.Minmod.slope, Lanyon.LinearAdvection1D.minmod]

example (a dt dx : ℝ) (hstep : SignedUpwind.StepAdmissible dt dx)
    (c : ℝ) :
    update a dt dx (fun _ : PeriodicGrid.Cell gridOne => c) =
      fun _ : PeriodicGrid.Cell gridOne => c :=
  update_constant a dt dx c hstep

example (a dt dx : ℝ) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State gridOne) :
    update a dt dx u = u := by
  let c := u 0
  have hu : u = fun _ : PeriodicGrid.Cell gridOne => c := by
    funext j
    exact congrArg u (Subsingleton.elim j 0)
  rw [hu]
  exact update_constant a dt dx c hstep

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux 2 u j = 2 * rightReconstruction u j := by
  exact numericalFlux_of_nonnegativeVelocity 2 (by norm_num) u j

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux (-2) u j = -2 * leftReconstruction u (j + 1) := by
  exact numericalFlux_of_negativeVelocity (-2) (by norm_num) u j

example {G : PeriodicGrid} : update (G := G) 0 7 3 = id :=
  update_zeroVelocity 7 3 (by norm_num [SignedUpwind.StepAdmissible])

example {G : PeriodicGrid} : update (G := G) 5 0 3 = id :=
  update_zeroTime 5 3 (by norm_num)

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update 2 1 3 u j =
      u j - SignedUpwind.courant 2 1 3 *
        (rightReconstruction u j - rightReconstruction u (j - 1)) :=
  update_of_nonnegativeVelocity 2 1 3 (by norm_num)
    (by norm_num [SignedUpwind.StepAdmissible]) u j

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update (-2) 1 3 u j =
      u j + SignedUpwind.courant (-2) 1 3 *
        (leftReconstruction u (j + 1) - leftReconstruction u j) :=
  update_of_negativeVelocity (-2) 1 3 (by norm_num)
    (by norm_num [SignedUpwind.StepAdmissible]) u j
