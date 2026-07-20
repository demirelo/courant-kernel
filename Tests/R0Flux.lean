import CertifiedNumerics

open CertifiedNumerics.Lanyon.LinearAdvection1D

#check @CertifiedNumerics.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum

example :
    (∀ (a uL uR : ℝ), a ≠ 0 →
      fluxJump a uL uR = leftFluctuation a uL uR + rightFluctuation a uL uR) :=
  @CertifiedNumerics.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum

example : fluxJump (2 : ℝ) 3 7 =
    leftFluctuation 2 3 7 + rightFluctuation 2 3 7 := by
  exact fluxJump_eq_fluctuationSum 2 3 7 (by norm_num)

example : fluxJump (-2 : ℝ) 3 7 =
    leftFluctuation (-2) 3 7 + rightFluctuation (-2) 3 7 := by
  exact fluxJump_eq_fluctuationSum (-2) 3 7 (by norm_num)

example : fluxJump (3 : ℝ) 5 5 =
    leftFluctuation 3 5 5 + rightFluctuation 3 5 5 := by
  exact fluxJump_eq_fluctuationSum 3 5 5 (by norm_num)

-- The published wave-decomposition theorem cannot be instantiated at zero velocity.
example : True := by
  fail_if_success
    exact fluxJump_eq_fluctuationSum 0 3 7 (by norm_num)
  trivial
