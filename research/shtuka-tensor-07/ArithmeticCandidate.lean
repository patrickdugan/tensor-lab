import Mathlib

/-! Conditional support and degree lemmas for SHTUKA-TENSOR-07.
    Uncompiled candidate. The reduced polynomial basis theorem and
    actual evaluation identities must be established separately. -/

namespace ShtukaTensor07

open scoped BigOperators

/-- The all-high tensor term is forced if every other term vanishes. -/
theorem forcedCoefficient {ι K : Type*} [Fintype ι] [Field K]
    (j : ι) (f e : ι → K)
    (hz : ∀ i, i ≠ j → e i = 0)
    (hn : (∑ i, f i * e i) ≠ 0) :
    f j ≠ 0 := by
  intro h
  apply hn
  apply Finset.sum_eq_zero
  intro i hi
  by_cases he : i = j
  · subst i
    simp [h]
  · simp [hz i he]

/-- The degree constraint for the all-high term supplies its entire
    N-copy cost, given a nonnegative polynomial coefficient degree. -/
theorem allHighDegree (N d2 coeffDegree height : ℕ)
    (h : coeffDegree + N * d2 ≤ height) :
    N * d2 ≤ height := by
  omega

/-- Each term in a reduced tensor basis has degree at least N*d1
    when its site degrees are at least d1. -/
theorem sumDegreeLower (N d1 : ℕ) (d : Fin N → ℕ)
    (h : ∀ i, d1 ≤ d i) :
    N * d1 ≤ ∑ i, d i := by
  calc
    N * d1 = ∑ _i : Fin N, d1 := by simp
    _ ≤ ∑ i, d i := Finset.sum_le_sum (fun i _ => h i)

#print axioms forcedCoefficient
#print axioms allHighDegree
#print axioms sumDegreeLower

end ShtukaTensor07
