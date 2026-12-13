import Mathlib

/-! Candidate elementary arithmetic lemmas for SHTUKA-TENSOR-05.
This file is staged without a local Lean compiler. It does not formalize
the geometric or tensor uniqueness hypotheses in the report. -/

namespace ShtukaTensor05

/-- The all-ones source term forces the two-place persistent lower bound,
once its matched target weight and both local inequalities are supplied. -/
theorem twoPlaceLower (N s j ct cq : ℤ)
    (ht : (N - j) * s ≤ ct)
    (hq : (N + j) * s ≤ cq) :
    2 * N * s ≤ ct + cq := by
  calc
    2 * N * s = (N - j) * s + (N + j) * s := by ring
    _ ≤ ct + cq := add_le_add ht hq

/-- The nearest multiple of three leaves a signed residual of size at most one. -/
theorem nearestThree (n : ℕ) :
    3 * ((n + 1) / 3) ≤ n + 1 ∧
    n ≤ 3 * ((n + 1) / 3) + 1 := by
  omega

/-- A finite sum of independently optimal local costs bounds a common
choice, given the pointwise inequalities. -/
theorem localSumLower {ι : Type*} (S : Finset ι)
    (c actual : ι → ℤ)
    (h : ∀ i ∈ S, c i ≤ actual i) :
    ∑ i ∈ S, c i ≤ ∑ i ∈ S, actual i := by
  exact Finset.sum_le_sum h

#print axioms twoPlaceLower
#print axioms nearestThree
#print axioms localSumLower

end ShtukaTensor05
