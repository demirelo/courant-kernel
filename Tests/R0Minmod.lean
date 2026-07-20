import CertifiedNumerics

open CertifiedNumerics.Lanyon.LinearAdvection1D

#check @CertifiedNumerics.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity

example :
    (∀ (u d : ℝ),
      leftReconstruction (u - d) u (u + d) = u - ((1 : ℝ) / 2) * d ∧
      rightReconstruction (u - d) u (u + d) = u + ((1 : ℝ) / 2) * d) :=
  @CertifiedNumerics.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity

example : leftReconstruction ((3 : ℝ) - 2) 3 (3 + 2) =
    3 - ((1 : ℝ) / 2) * 2 := by
  exact (minmod_reconstruction_linearity 3 2).1

example : rightReconstruction ((3 : ℝ) - 2) 3 (3 + 2) =
    3 + ((1 : ℝ) / 2) * 2 := by
  exact (minmod_reconstruction_linearity 3 2).2

example : leftReconstruction ((3 : ℝ) - (-2)) 3 (3 + (-2)) =
    3 - ((1 : ℝ) / 2) * (-2) := by
  exact (minmod_reconstruction_linearity 3 (-2)).1

example : rightReconstruction ((3 : ℝ) - (-2)) 3 (3 + (-2)) =
    3 + ((1 : ℝ) / 2) * (-2) := by
  exact (minmod_reconstruction_linearity 3 (-2)).2

example : leftReconstruction ((3 : ℝ) - 0) 3 (3 + 0) =
    3 - ((1 : ℝ) / 2) * 0 := by
  exact (minmod_reconstruction_linearity 3 0).1

example : rightReconstruction ((3 : ℝ) - 0) 3 (3 + 0) =
    3 + ((1 : ℝ) / 2) * 0 := by
  exact (minmod_reconstruction_linearity 3 0).2
