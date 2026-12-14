import Mathlib

/-! SHTUKA-TENSOR-13: elementary finite invariant model.
The geometric identification of the ordinary elliptic endomorphism
bundle with the regular representation and its Picard twist is a
separate mathematical proof in README.md. -/

namespace ShtukaTensor13

def pairInvariant (K ι : Type*) [Field K] :
    Submodule K (Bool × ι → K) where
  carrier := { f | ∀ i, f (false, i) = f (true, i) }
  zero_mem' := by intro i; rfl
  add_mem' := by
    intro a b ha hb i
    exact congrArg₂ (fun x y : K => x + y) (ha i) (hb i)
  smul_mem' := by
    intro c f hf i
    exact congrArg (fun x : K => c * x) (hf i)

/-- A function fixed by a free pair-swap is determined by one value
per two-element orbit, over any field, including characteristic two. -/
def pairInvariantEquiv (K ι : Type*) [Field K] :
    pairInvariant K ι ≃ₗ[K] (ι → K) where
  toFun := fun f i => (f : Bool × ι → K) (false, i)
  invFun := fun f => ⟨fun p => f p.2, by intro i; rfl⟩
  left_inv := by
    intro f
    apply Subtype.ext
    funext p
    rcases p with ⟨b, i⟩
    cases b
    · rfl
    · exact f.property i
  right_inv := by intro f; rfl
  map_add' := by intro f g; rfl
  map_smul' := by intro a f; rfl

theorem pairInvariantDim (K ι : Type*) [Field K] [Fintype ι] :
    Module.finrank K (pairInvariant K ι) = Fintype.card ι := by
  rw [(pairInvariantEquiv K ι).finrank_eq, Module.finrank_fintype_fun_eq_card]

/-- The two permissible rational classes for the integral slope under
the doubled Picard constraint, with the class of Q as generator. -/
theorem doubledPicard (t : ZMod 4) :
    2 * t = 0 ↔ t = 0 ∨ t = 2 := by
  revert t
  decide

/-- Multiplicities for the two Picard classes when m paired sites
have two choices and the regular representation on the same number
of binary words has two-element orbits. -/
theorem pairedMultiplicity (m : ℕ) :
    (2^m : ℕ) * 2^m = 2^(2*m) := by
  rw [← pow_add]
  congr 1
  omega

#print axioms pairInvariantEquiv
#print axioms pairInvariantDim
#print axioms doubledPicard
#print axioms pairedMultiplicity

end ShtukaTensor13
