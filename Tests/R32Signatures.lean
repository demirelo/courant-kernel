import CourantKernel.ColeHopf

namespace CourantKernel.ColeHopf

example : ∀ (ν b t x : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t),
    1 / 2 ≤ phi ν b t x :=
  @phi_half_le

example : ∀ (ν b t x : ℝ),
    HasDerivAt (phi ν b t) (phiX ν b t x) x :=
  @hasDerivAt_phi_space

example : ∀ (ν b t x : ℝ),
    HasDerivAt (phiX ν b t) (phiXX ν b t x) x :=
  @hasDerivAt_phiX_space

example : ∀ (ν b t x : ℝ),
    HasDerivAt (phiXX ν b t) (phiXXX ν b t x) x :=
  @hasDerivAt_phiXX_space

example : ∀ (ν b t x : ℝ),
    HasDerivAt (fun s => phi ν b s x) (ν * phiXX ν b t x - b * phiX ν b t x) t :=
  @hasDerivAt_phi_time

example : ∀ (ν b t x : ℝ),
    HasDerivAt (fun s => phiX ν b s x) (ν * phiXXX ν b t x - b * phiXX ν b t x) t :=
  @hasDerivAt_phiX_time

example : ∀ (ν b t x : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t),
    |deriv (phi ν b t) x| ≤ Real.pi :=
  @phi_spatialDerivative_bound

example : ∀ (ν b t : ℝ),
    Function.Periodic (phi ν b t) 1 :=
  @phi_periodic

example : ∀ (ν b t x : ℝ),
    u ν b t x = b - 2 * ν * (deriv (phi ν b t) x / phi ν b t x) :=
  @u_eq_phi_deriv

example : ∀ (ν b t : ℝ),
    Function.Periodic (u ν b t) 1 :=
  @u_periodic

example : ∀ (ν b t x : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t),
    HasDerivAt (u ν b t) (-2 * ν * ratioX ν b t x) x :=
  @hasDerivAt_u_space

example : ∀ (ν b t x : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t),
    HasDerivAt (deriv (u ν b t)) (-2 * ν * ratioXX ν b t x) x :=
  @hasDerivAt_deriv_u_space

example : ∀ (ν b t x : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t),
    HasDerivAt (fun s => u ν b s x) (-2 * ν * ratioT ν b t x) t :=
  @hasDerivAt_u_time

example : ∀ (ν b t x : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t),
    deriv (fun s => u ν b s x) t + u ν b t x * deriv (u ν b t) x =
      ν * deriv (deriv (u ν b t)) x :=
  @viscous_burgers

example : ∀ (ν b t left right : ℝ) (_hν : 0 < ν) (_ht : 0 ≤ t)
    (_hcell : left < right),
    cellAverage ν b t left right =
      b - 2 * ν * (Real.log (phi ν b t right) - Real.log (phi ν b t left)) / (right - left) :=
  @cellAverage_eq_log_difference

example : ∀ (b t x : ℝ) (_ht : 0 ≤ t),
    |u (1 / 64) b t x - b| ≤ Real.pi / 16 :=
  @field_speed_deviation

example : Real.pi / 16 < 1 / 4 :=
  @pi_div_sixteen_lt_quarter

example : ∀ (b t left right : ℝ) (_ht : 0 ≤ t) (_hcell : left < right),
    |cellAverage (1 / 64) b t left right - b| ≤ Real.pi / 16 :=
  @cell_average_speed_deviation

example : ∀ (G : PeriodicGrid) (b : ℝ),
    BurgersLine.bounded (|b| + 1 / 4) (initialCellAverages G b) :=
  @initial_speed_bound

-- The ambient derivative identity applies at the initial time.
example (b x : ℝ) :
    deriv (fun s => u (1 / 64) b s x) 0 + u (1 / 64) b 0 x * deriv (u (1 / 64) b 0) x =
      (1 / 64) * deriv (deriv (u (1 / 64) b 0)) x :=
  viscous_burgers (1 / 64) b 0 x (by norm_num) (by norm_num)

-- The cell average over one full period is the background velocity.
example (ν b t : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) : cellAverage ν b t 0 1 = b := by
  rw [cellAverage_eq_log_difference ν b t 0 1 hν ht (by norm_num)]
  have h : phi ν b t 1 = phi ν b t 0 := by simpa only [zero_add] using phi_periodic ν b t 0
  simp [h]

end CourantKernel.ColeHopf
