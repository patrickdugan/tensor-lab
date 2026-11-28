import Mathlib

/-!
# Bell support: algebraic core (draft)
No hardware or complex Hilbert-space API is required for these lemmas.
Compilation against tensor-lab's pinned Mathlib remains to be performed.
-/

namespace HiddenPhase
open scoped BigOperators

def sgn (b : Bool) : ℤ := if b then -1 else 1

theorem sgn_xor (a b : Bool) :
    sgn (Bool.xor a b) = sgn a * sgn b := by
  cases a <;> cases b <;> decide

theorem opposite_parity_cancel (a b : Bool) (h : a ≠ b) :
    sgn a + sgn b = 0 := by
  cases a <;> cases b <;> simp_all [sgn]

/-- Sum cancellation under any bijective reindexing. -/
theorem sum_zero_of_antisymmetry {ι : Type*} [Fintype ι]
    (e : ι ≃ ι) (A : ι → ℤ)
    (h : ∀ x, A (e x) = -A x) : ∑ x, A x = 0 := by
  classical
  have he : (∑ x, A (e x)) = ∑ x, A x :=
    Fintype.sum_equiv e (fun x => A (e x)) A (fun _ => rfl)
  have hn : (∑ x, A (e x)) = -(∑ x, A x) := by
    simp_rw [h]
    simp
  omega

/-- The two interfering Fourier summands have opposite signs when the
measured parity disagrees with the secret parity. -/
theorem bell_support {ι : Type*} [Fintype ι]
    (e : ι ≃ ι) (A : ι → ℤ) (c w : Bool)
    (h : ∀ x, A (e x) = (sgn c * sgn w) * A x)
    (bad : c ≠ w) : ∑ x, A x = 0 := by
  apply sum_zero_of_antisymmetry e A
  intro x
  rw [h x]
  cases c <;> cases w <;> simp_all [sgn]

#print axioms sgn_xor
#print axioms opposite_parity_cancel
#print axioms sum_zero_of_antisymmetry
#print axioms bell_support

end HiddenPhase
