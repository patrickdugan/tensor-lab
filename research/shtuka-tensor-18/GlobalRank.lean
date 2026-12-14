import Mathlib

/-! SHTUKA-TENSOR-18: exact containment counts and residual null directions.
The full finite rank certificates in the standard-subset coordinates
are independently replayed by replay.mjs. These theorems establish
the universal parity identities used for the analytic upper bound. -/

namespace ShtukaTensor18

open scoped BigOperators

/-- Sum the containment indicator of U over the l-subsets of S. -/
def containmentMoment {α : Type*} [DecidableEq α]
    (U S : Finset α) (l : ℕ) : ZMod 2 :=
  ∑ T ∈ S.powersetCard l, if U ⊆ T then 1 else 0

theorem containmentMoment_formula {α : Type*} [DecidableEq α]
    (U S : Finset α) (l : ℕ) (hl : U.card ≤ l) :
    containmentMoment U S l =
      if U ⊆ S then (Nat.choose (S.card-U.card) (l-U.card) : ZMod 2) else 0 := by
  classical
  by_cases hs : U ⊆ S
  · rw [if_pos hs, containmentMoment, ← Finset.natCast_card_filter,
      Finset.card_filter_powersetCard_subset U S l hs hl]
  · rw [if_neg hs, containmentMoment]
    apply Finset.sum_eq_zero
    intro T hT
    exact if_neg (fun h => hs (h.trans (Finset.mem_powersetCard.mp hT).1))

/-- Pair lift is zero on the separate six-set triple and quad generators. -/
theorem pairNullSix {α : Type*} [DecidableEq α]
    (U S : Finset α) (hU : U.card = 2) (hS : S.card = 6) :
    containmentMoment U S 3 = 0 ∧ containmentMoment U S 4 = 0 := by
  rw [containmentMoment_formula U S 3 (by omega),
    containmentMoment_formula U S 4 (by omega), hU, hS]
  by_cases h : U ⊆ S <;> simp [h] <;> decide

/-- The two pair lifts have equal sums on the five-set mixed generator. -/
theorem pairNullFive {α : Type*} [DecidableEq α]
    (U S : Finset α) (hU : U.card = 2) (hS : S.card = 5) :
    containmentMoment U S 3 + containmentMoment U S 4 = 0 := by
  rw [containmentMoment_formula U S 3 (by omega),
    containmentMoment_formula U S 4 (by omega), hU, hS]
  by_cases h : U ⊆ S <;> simp [h] <;> decide

/-- Singleton lifts on either residual level vanish individually
on every five- or six-set generator. -/
theorem singletonNull {α : Type*} [DecidableEq α]
    (U S : Finset α) (hU : U.card = 1)
    (hS : S.card = 5 ∨ S.card = 6) :
    containmentMoment U S 3 = 0 ∧ containmentMoment U S 4 = 0 := by
  rw [containmentMoment_formula U S 3 (by omega),
    containmentMoment_formula U S 4 (by omega), hU]
  rcases hS with hS | hS <;> rw [hS] <;>
    by_cases h : U ⊆ S <;> simp [h] <;> decide

/-- A lower rank certificate and independent annihilators give equality
when their dimensions sum to the ambient dimension. -/
theorem rankSandwich (d r lo nullity : ℕ)
    (hlo : lo ≤ r) (hhi : r + nullity ≤ d)
    (h : lo + nullity = d) : r = lo := by omega

/-- Arithmetic of the two equal residual defects. -/
theorem residualDimensions :
    (20 : ℕ).choose 3 - (20 : ℕ).choose 2 = 950 ∧
    (20 : ℕ).choose 4 - (20 : ℕ).choose 3 = 3705 ∧
    170 + (18 : ℕ) = 188 ∧
    4467 + (188 : ℕ) = 950 + 3705 := by decide

/-- Exact effective rank and uniform multiplicity arithmetic. -/
theorem globalArithmetic :
    1 + 190 + 4657 + 38760 + 38572 + (11628 : ℕ) = 93808 ∧
    94184 - (93808 : ℕ) = 376 ∧
    262144 - (93808 : ℕ) = 168336 ∧
    93808 - (5 : ℕ) = 93803 := by decide

#print axioms containmentMoment_formula
#print axioms pairNullSix
#print axioms pairNullFive
#print axioms singletonNull
#print axioms rankSandwich
#print axioms residualDimensions
#print axioms globalArithmetic

/-- The actual weight evaluations have the same joint kernel as the
count maps when the sole nonzero relation has nonzero common diagonal
and the repeated relation target is impossible. -/
theorem jointKernel_eq {K V W D U ι : Type*}
    [Field K] [AddCommGroup V] [Module K V]
    [AddCommGroup W] [Module K W] [AddCommGroup D] [Module K D]
    [AddCommGroup U] [Module K U]
    (c : ι → V →ₗ[K] W) (π : W →ₗ[K] U) (δ : W →ₗ[K] D) (R : W)
    (hker : ∀ w, π w = 0 ↔ w = 0 ∨ w = R)
    (hdiag : δ R ≠ 0)
    (hcommon : ∀ i j v, δ (c i v) = δ (c j v))
    (hnot : ∀ v, ¬ (∀ i, c i v = R)) (v : V) :
    (∀ i, π (c i v) = 0) ↔ ∀ i, c i v = 0 := by
  constructor
  · intro h i
    rcases (hker (c i v)).mp (h i) with hi | hi
    · exact hi
    · exfalso
      apply hnot v
      intro j
      rcases (hker (c j v)).mp (h j) with hj | hj
      · exfalso
        apply hdiag
        have he := hcommon i j v
        rw [hi, hj, map_zero] at he
        exact he
      · exact hj
  · intro h i
    rw [h i, map_zero]

#print axioms jointKernel_eq

end ShtukaTensor18
