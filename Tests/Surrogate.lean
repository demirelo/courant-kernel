import CourantKernel.Surrogate

namespace CourantKernel.Surrogate

private def model : List (Layer (Fin 4)) :=
  [⟨[(13/16, 0), (3/16, -1)], true⟩, ⟨[(1/2, 0), (1/2, -1)], false⟩]

private theorem valid : Valid model := by decide +kernel

example (u v : Fin 4 → ℚ) (ε : ℚ) (h : ∀ j, |u j - v j| ≤ ε) (i : Fin 4) :
    |predict model u i - predict model v i| ≤ ε := predict_stable valid h i

example (u : Fin 4 → ℚ) (h : ∀ j, 0 ≤ u j) :
    (∑ i, predict model u i) = ∑ i, u i := predict_mass_nonneg valid h

-- A negative constant loses mass under rectification.
example : predict model (fun _ => -1) 0 = 0 := by decide +kernel
example : ¬ Valid ([⟨[(1, 0)], false⟩, ⟨[(1/2, 0)], true⟩] :
    List (Layer (Fin 1))) := by decide +kernel

-- Two offsets that coincide on the one-cell grid still carry both weights.
example : evaluate (Equiv.refl (Fin 1)) [⟨[(1/3, 0), (2/3, 1)], false⟩] #v[7] =
    #v[7] := by decide +kernel

end CourantKernel.Surrogate
