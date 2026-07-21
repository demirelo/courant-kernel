import CertifiedNumerics.Upwind

open CertifiedNumerics
open CertifiedNumerics.SignedUpwind

#check @rusanovFlux_eq_numericalFlux
#check @rusanovFlux_eq_fluctuationFluxes

example : rusanovFlux 2 3 7 = 6 := by
  rw [rusanovFlux_eq_numericalFlux]
  norm_num [numericalFlux]

example : rusanovFlux (-2) 3 7 = -14 := by
  rw [rusanovFlux_eq_numericalFlux]
  norm_num [numericalFlux]

example : rusanovFlux 0 3 7 = 0 := by
  rw [rusanovFlux_eq_numericalFlux]
  norm_num [numericalFlux]

example :
    rusanovFlux 2 3 7 =
        Lanyon.LinearAdvection1D.physicalFlux 2 3 +
          Lanyon.LinearAdvection1D.leftFluctuation 2 3 7 ∧
      rusanovFlux 2 3 7 =
        Lanyon.LinearAdvection1D.physicalFlux 2 7 -
          Lanyon.LinearAdvection1D.rightFluctuation 2 3 7 :=
  rusanovFlux_eq_fluctuationFluxes 2 3 7 (by norm_num)

example :
    rusanovFlux (-2) 3 7 =
        Lanyon.LinearAdvection1D.physicalFlux (-2) 3 +
          Lanyon.LinearAdvection1D.leftFluctuation (-2) 3 7 ∧
      rusanovFlux (-2) 3 7 =
        Lanyon.LinearAdvection1D.physicalFlux (-2) 7 -
          Lanyon.LinearAdvection1D.rightFluctuation (-2) 3 7 :=
  rusanovFlux_eq_fluctuationFluxes (-2) 3 7 (by norm_num)

example : True := by
  fail_if_success
    exact rusanovFlux_eq_fluctuationFluxes 0 3 7 (by norm_num)
  trivial
