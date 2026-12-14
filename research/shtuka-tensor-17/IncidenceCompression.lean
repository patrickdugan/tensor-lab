import Mathlib

/-! SHTUKA-TENSOR-17: subset moments, uniform finite linear compression,
and exact arithmetic for the cube rank and count results. The geometric
input and the slice interpolation argument using the classical Bier
basis are separate mathematical proofs in README.md. -/

namespace ShtukaTensor17

open scoped BigOperators

/-- The incidence moment counts the l-subsets of the intersection. -/
theorem intersectionMoment {α : Type*} [DecidableEq α]
    (A B : Finset α) (l : ℕ) :
    ((B.powersetCard l).filter (fun T => T ⊆ A)).card =
      (A ∩ B).card.choose l := by
  classical
  have h : (B.powersetCard l).filter (fun T => T ⊆ A) =
      (A ∩ B).powersetCard l := by
    ext T
    simp only [Finset.mem_filter, Finset.mem_powersetCard, Finset.subset_inter_iff]
    tauto
  rw [h, Finset.card_powersetCard]

/-- Binary moment basis of the middle folded slice. -/
def h1 (j : ℕ) : ZMod 2 := 1 + j.choose 1
def h3 (j : ℕ) : ZMod 2 := (j.choose 1 : ℤ) + (j.choose 3 : ℤ)
def h5 (j : ℕ) : ZMod 2 :=
  (j.choose 2 : ℤ) + (j.choose 3 : ℤ) + (j.choose 4 : ℤ) + (j.choose 5 : ℤ)

theorem middleSymmetry :
    ∀ j : Fin 7, h1 j.val = h1 (6-j.val) ∧
      h3 j.val = h3 (6-j.val) ∧ h5 j.val = h5 (6-j.val) := by decide

theorem middleCenter : h1 3 = 0 ∧ h3 3 = 0 ∧ h5 3 = 0 := by decide

theorem middleBasisValues :
    h1 0 = 1 ∧ h3 0 = 0 ∧ h5 0 = 0 ∧
    h1 1 = 0 ∧ h3 1 = 1 ∧ h5 1 = 0 ∧
    h1 2 = 1 ∧ h3 2 = 0 ∧ h5 2 = 1 := by decide

/-- Cardinality of a finite binary vector space. -/
theorem binaryCard (V : Type*) [AddCommGroup V] [Module (ZMod 2) V]
    [FiniteDimensional (ZMod 2) V] [Fintype V] :
    Fintype.card V = 2 ^ Module.finrank (ZMod 2) V := by
  classical
  calc
    Fintype.card V = Fintype.card (Fin (Module.finrank (ZMod 2) V) → ZMod 2) :=
      Fintype.card_congr (Module.finBasis (ZMod 2) V).equivFun.toEquiv
    _ = 2 ^ Module.finrank (ZMod 2) V := by simp

/-- Uniform fibers of a surjective linear compression preserve every
predicate of the compressed value, with the exact binary multiplicity. -/
theorem uniformPullback {V U : Type*}
    [AddCommGroup V] [Module (ZMod 2) V]
    [FiniteDimensional (ZMod 2) V] [Fintype V]
    [AddCommGroup U] [Module (ZMod 2) U]
    [FiniteDimensional (ZMod 2) U] [Fintype U]
    (q : V →ₗ[ZMod 2] U) (hq : Function.Surjective q) (P : U → Prop) :
    Nat.card {v : V // P (q v)} =
      Nat.card {u : U // P u} *
      2 ^ (Module.finrank (ZMod 2) V - Module.finrank (ZMod 2) U) := by
  classical
  let s : U → V := fun u => Classical.choose (hq u)
  have hs (u : U) : q (s u) = u := Classical.choose_spec (hq u)
  let e : {v : V // P (q v)} ≃ ({u : U // P u} × q.ker) := {
    toFun := fun v => (⟨q v.1, v.2⟩, ⟨v.1 - s (q v.1), LinearMap.mem_ker.mpr (by
      rw [map_sub, hs, sub_self])⟩)
    invFun := fun a => ⟨(a.2 : V) + s a.1.1, by
      rw [map_add, LinearMap.mem_ker.mp a.2.property, hs, zero_add]
      exact a.1.2⟩
    left_inv := by
      intro v
      apply Subtype.ext
      exact sub_add_cancel v.1 (s (q v.1))
    right_inv := by
      intro a
      have he : q ((a.2 : V) + s a.1.1) = a.1.1 := by
        rw [map_add, LinearMap.mem_ker.mp a.2.property, hs, zero_add]
      apply Prod.ext
      · apply Subtype.ext
        exact he
      · apply Subtype.ext
        change (a.2 : V) + s a.1.1 - s (q ((a.2 : V) + s a.1.1)) = (a.2 : V)
        rw [he, add_sub_cancel_right]
  }
  rw [Nat.card_congr e, Nat.card_prod]
  have hkcard : Nat.card q.ker = 2 ^ Module.finrank (ZMod 2) q.ker := by
    rw [Nat.card_eq_fintype_card, binaryCard]
  rw [hkcard]
  have hr := LinearMap.finrank_range_add_finrank_ker q
  rw [LinearMap.range_eq_top.mpr hq, finrank_top] at hr
  have hk : Module.finrank (ZMod 2) q.ker =
      Module.finrank (ZMod 2) V - Module.finrank (ZMod 2) U := by omega
  rw [hk]

/-- Exact size of the universal sample in the N=20 calculation. -/
theorem sampleArithmetic :
    (20 : ℕ).choose 0 + (20 : ℕ).choose 2 + (20 : ℕ).choose 4 + (20 : ℕ).choose 6 +
      (20 : ℕ).choose 6 + (19 : ℕ).choose 5 = 94184 ∧
    262144 - (94184 : ℕ) = 167960 := by decide

/-- Dimension of the binary degree-at-most-l polynomial code on t bits. -/
def rmDim (t l : ℕ) : ℕ :=
  ((List.range (l+1)).map fun j => t.choose j).sum

def cubeRank (t : ℕ) : ℕ :=
  5 * rmDim t 0 + 5 * rmDim t 1 + 4 * rmDim t 2 +
  4 * rmDim t 3 + 3 * rmDim t 4 + 3 * rmDim t 5 + 2 * rmDim t 6

theorem cubeRankTable :
    (List.range 7).map cubeRank = [26,47,84,149,262,456,784] := by decide

theorem higherDegreeDefects :
    16*8+5*4+5-cubeRank 3 = 4 ∧
    16*16+5*5+5-cubeRank 4 = 24 ∧
    16*32+5*6+5-cubeRank 5 = 91 ∧
    16*64+5*7+5-cubeRank 6 = 280 := by decide

#print axioms intersectionMoment
#print axioms middleSymmetry
#print axioms middleCenter
#print axioms middleBasisValues
#print axioms binaryCard
#print axioms uniformPullback
#print axioms sampleArithmetic
#print axioms cubeRankTable
#print axioms higherDegreeDefects

end ShtukaTensor17
