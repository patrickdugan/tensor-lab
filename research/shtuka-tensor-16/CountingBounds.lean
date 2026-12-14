import Mathlib

/-! SHTUKA-TENSOR-16: abstract finite counting theorems and exact
arithmetic receipts for the four-event Bonferroni interval.
The orbit rank certificates and geometric section identification are
separately justified in README.md and checked in rank_replay.mjs. -/

namespace ShtukaTensor16

open scoped BigOperators

def hit (k : ℕ) : ℤ := if k = 0 then 0 else 1

def upper (k : ℕ) : ℤ :=
  (k : ℤ) - (k.choose 2 : ℤ) + (k.choose 3 : ℤ)

def lower (k : ℕ) : ℤ := upper k - (k.choose 4 : ℤ)

/-- Pointwise Bonferroni bounds, for an arbitrary number of events hit. -/
theorem bonferroni_pointwise (k : ℕ) :
    lower k ≤ hit k ∧ hit k ≤ upper k := by
  cases k with
  | zero => decide
  | succ n =>
    have h2 : (n+1).choose 2 = n + n.choose 2 := by
      rw [Nat.choose_succ_succ' n 1, Nat.choose_one_right]
    have h3 : (n+1).choose 3 = n.choose 2 + n.choose 3 :=
      Nat.choose_succ_succ' n 2
    have h4 : (n+1).choose 4 = n.choose 3 + n.choose 4 :=
      Nat.choose_succ_succ' n 3
    simp only [lower, upper, hit, Nat.succ_ne_zero, if_false]
    rw [Nat.succ_eq_add_one, h2, h3, h4]
    omega

/-- Summing the pointwise inequalities over a finite sample space. -/
theorem bonferroni_finite {Ω : Type*} [Fintype Ω] (k : Ω → ℕ) :
    (∑ x, lower (k x)) ≤ (∑ x, hit (k x)) ∧
    (∑ x, hit (k x)) ≤ (∑ x, upper (k x)) := by
  constructor
  · exact Finset.sum_le_sum (fun x _ => (bonferroni_pointwise (k x)).1)
  · exact Finset.sum_le_sum (fun x _ => (bonferroni_pointwise (k x)).2)

/-- The jth intersection sum equals the sum of the binomial coefficient
of the number of events hit by each sample. -/
theorem moment_double_count {Ω ι : Type*} [Fintype Ω] [DecidableEq ι]
    (U : Finset ι) (E : Ω → Finset ι) (hE : ∀ x, E x ⊆ U) (j : ℕ) :
    (∑ x, (E x).card.choose j) =
      ∑ J ∈ U.powersetCard j, (Finset.univ.filter (fun x => J ⊆ E x)).card := by
  classical
  have hf (x : Ω) :
      (U.powersetCard j).filter (fun J => J ⊆ E x) = (E x).powersetCard j := by
    ext J
    simp only [Finset.mem_filter, Finset.mem_powersetCard]
    constructor
    · rintro ⟨⟨_, hc⟩, hs⟩
      exact ⟨hs, hc⟩
    · rintro ⟨hs, hc⟩
      exact ⟨⟨hs.trans (hE x), hc⟩, hs⟩
  calc
    _ = ∑ x, ((U.powersetCard j).filter (fun J => J ⊆ E x)).card := by
      simp [hf, Finset.card_powersetCard]
    _ = ∑ x : Ω, ∑ J ∈ U.powersetCard j, if J ⊆ E x then (1 : ℕ) else 0 := by
      apply Finset.sum_congr rfl
      intro x hx
      rw [Finset.card_eq_sum_ones, Finset.sum_filter]
    _ = ∑ J ∈ U.powersetCard j, ∑ x : Ω, if J ⊆ E x then (1 : ℕ) else 0 :=
      Finset.sum_comm
    _ = _ := by
      apply Finset.sum_congr rfl
      intro J hJ
      rw [Finset.card_eq_sum_ones, Finset.sum_filter]

/-- Cardinality of a finite binary vector space. -/
theorem binaryCard (V : Type*) [AddCommGroup V] [Module (ZMod 2) V]
    [FiniteDimensional (ZMod 2) V] [Fintype V] :
    Fintype.card V = 2 ^ Module.finrank (ZMod 2) V := by
  classical
  calc
    Fintype.card V = Fintype.card (Fin (Module.finrank (ZMod 2) V) → ZMod 2) :=
      Fintype.card_congr (Module.finBasis (ZMod 2) V).equivFun.toEquiv
    _ = 2 ^ Module.finrank (ZMod 2) V := by simp [Fintype.card_fun]

/-- An attainable fiber of a linear map is a translate of its kernel.
This justifies all nonempty affine intersection cardinalities. -/
theorem affineFiberCard {V W : Type*} [AddCommGroup V] [Module (ZMod 2) V]
    [FiniteDimensional (ZMod 2) V] [Fintype V]
    [AddCommGroup W] [Module (ZMod 2) W]
    (f : V →ₗ[ZMod 2] W) (y : W) (x : V) (hx : f x = y) :
    Nat.card {v : V // f v = y} =
      2 ^ (Module.finrank (ZMod 2) V - Module.finrank (ZMod 2) f.range) := by
  classical
  let e : {v : V // f v = y} ≃ f.ker := {
    toFun := fun v => ⟨v.1 - x, LinearMap.mem_ker.mpr (by
      rw [map_sub, v.2, hx, sub_self])⟩
    invFun := fun v => ⟨(v : V) + x, by
      rw [map_add, LinearMap.mem_ker.mp v.property, hx, zero_add]⟩
    left_inv := by intro v; apply Subtype.ext; exact sub_add_cancel v.1 x
    right_inv := by intro v; apply Subtype.ext; exact add_sub_cancel_right (v : V) x
  }
  rw [Nat.card_congr e, Nat.card_eq_fintype_card, binaryCard f.ker]
  have hr := LinearMap.finrank_range_add_finrank_ker f
  have hk : Module.finrank (ZMod 2) f.ker =
      Module.finrank (ZMod 2) V - Module.finrank (ZMod 2) f.range := by omega
  rw [hk]

/-- Exact arithmetic underlying the exceptional triple/quad census.
These integer products are checks on the separately verified orbit counts. -/
theorem familyArithmetic :
    2 * (751149420 : ℕ) = 38760 * 38759 ∧
    6 * (9704349740120 : ℕ) = 38760 * 38759 * 38758 ∧
    24 * (94027870719457710 : ℕ) = 38760 * 38759 * 38758 * 38757 ∧
    6 * (47028800 : ℕ) = 38760 * 20 * 364 ∧
    47028800 * (38757 : ℕ) = 1822695201600 ∧
    9704302711320 + (47028800 : ℕ) = 9704349740120 ∧
    94025677061375640 + 277263875070 + 93699005400 +
      (1822695201600 : ℕ) = 94027870719457710 := by decide

def S1 : ℤ := 38760 * 2^63
def S2 : ℤ := 751149420 * 2^42
def S3 : ℤ := 9704302711320 * 2^21
def S4 : ℤ := 94025677061375640 + (277263875070 + 93699005400) * 2^5
def den : ℤ := 2^89

theorem exactMoments :
    S1 = 357497900148491110318080 ∧
    S2 = 3303590085948793159680 ∧
    S3 = 20351397839650160640 ∧
    S4 = 94037547873550680 := by decide

theorem exactInterval :
    S1-S2+S3-S4 = 354214567422834093768360 ∧
    S1-S2+S3 = 354214661460381967319040 ∧
    31*2^84-(S1-S2+S3) = 599272991867395688686944256 ∧
    31*2^84-(S1-S2+S3-S4) = 599272991961433236560494936 := by decide

/-- Certified outward rounding for the full-weight fraction and width. -/
theorem decimalEnclosure :
    (9681777353503 : ℚ) / 10^13 ≤
      (599272991867395688686944256 : ℚ) / 2^89 ∧
    (599272991961433236560494936 : ℚ) / 2^89 ≤
      (9681777355023 : ℚ) / 10^13 ∧
    (94037547873550680 : ℚ) / 2^89 < (152 : ℚ) / 10^12 := by
  norm_num

#print axioms bonferroni_pointwise
#print axioms bonferroni_finite
#print axioms moment_double_count
#print axioms binaryCard
#print axioms affineFiberCard
#print axioms familyArithmetic
#print axioms exactMoments
#print axioms exactInterval
#print axioms decimalEnclosure

end ShtukaTensor16
