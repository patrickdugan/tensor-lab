import Mathlib

/-! SHTUKA-TENSOR-19. Generic finite algebra supporting conditional
high-moment codes, exact Bonferroni control, and character sums.
The actual slice code identities and distance argument are separate
mathematical proofs in README.md with exact computational receipts. -/

namespace ShtukaTensor19

open scoped BigOperators

/-- A contracting chain pair makes the image equal to the kernel.
This is the abstract step behind the standard-set boundary ranks. -/
theorem contractingExact {K U V W : Type*} [Field K]
    [AddCommGroup U] [Module K U] [AddCommGroup V] [Module K V]
    [AddCommGroup W] [Module K W]
    (d : V →ₗ[K] W) (e : U →ₗ[K] V)
    (h : V →ₗ[K] U) (j : W →ₗ[K] V)
    (hsq : ∀ u, d (e u) = 0)
    (hcontract : ∀ v, e (h v) + j (d v) = v) :
    e.range = d.ker := by
  ext v
  constructor
  · intro hv
    rcases LinearMap.mem_range.mp hv with ⟨u, hu⟩
    exact LinearMap.mem_ker.mpr (hu ▸ hsq u)
  · intro hv
    have hz := LinearMap.mem_ker.mp hv
    have he := hcontract v
    rw [hz, map_zero, add_zero] at he
    exact LinearMap.mem_range.mpr ⟨h v, he⟩

/-- In finite coordinate spaces, absence of a nonzero annihilating
dot-product row implies surjectivity. In the application, a relation
on a puncture would extend by zero to a sparse dual word. -/
theorem surjective_of_no_dot_relation {K V ι : Type*} [Field K]
    [AddCommGroup V] [Module K V] [Fintype ι]
    (f : V →ₗ[K] (ι → K))
    (h : ∀ a : ι → K, (∀ v, (∑ i, a i * f v i) = 0) → a = 0) :
    Function.Surjective f := by
  classical
  by_contra hn
  have hr : f.range < ⊤ := lt_top_iff_ne_top.mpr
    (fun he => hn (LinearMap.range_eq_top.mp he))
  obtain ⟨g, hg, hgm⟩ := Submodule.exists_dual_map_eq_bot_of_lt_top hr inferInstance
  let a : ι → K := fun i => g (Pi.single i 1)
  have hrepr (w : ι → K) : g w = ∑ i, a i * w i := by
    have hw : (∑ i, w i • (Pi.single i (1 : K) : ι → K)) = w := by
      ext j
      rw [Finset.sum_apply, Finset.sum_eq_single j]
      · simp
      · intro b hb hne
        simp [Pi.single_apply, hne, Ne.symm hne]
      · simp
    calc
      g w = g (∑ i, w i • (Pi.single i (1 : K) : ι → K)) := congrArg g hw.symm
      _ = ∑ i, a i * w i := by simp [a, map_sum, map_smul, mul_comm]
  have hzero (v : V) : g (f v) = 0 := by
    have hv : g (f v) ∈ f.range.map g :=
      Submodule.mem_map.mpr ⟨f v, LinearMap.mem_range.mpr ⟨v, rfl⟩, rfl⟩
    rw [hgm] at hv
    exact Submodule.mem_bot.mp hv
  have ha : a = 0 := h a (fun v => (hrepr (f v)).symm.trans (hzero v))
  apply hg
  ext w
  rw [hrepr, ha]
  simp

/-- The signed partial binomial sum. -/
def alt (k j : ℕ) : ℤ :=
  ∑ i ∈ Finset.range (j+1), (-1 : ℤ)^i * (k.choose i : ℤ)

/-- Pascal cancellation at every truncation order. -/
theorem altSucc (n j : ℕ) :
    alt (n+1) j = (-1 : ℤ)^j * (n.choose j : ℤ) := by
  induction j with
  | zero => simp [alt]
  | succ j ih =>
    have he : alt (n+1) (j+1) =
        alt (n+1) j + (-1 : ℤ)^(j+1) * ((n+1).choose (j+1) : ℤ) := by
      unfold alt
      rw [Finset.sum_range_succ]
    rw [Nat.succ_eq_add_one, he, ih, Nat.choose_succ_succ', Nat.cast_add, pow_succ]
    ring

def bonf (k j : ℕ) : ℤ := 1 - alt k j
def hit (k : ℕ) : ℤ := if k=0 then 0 else 1

theorem bonf14_15 (k : ℕ) :
    bonf k 14 ≤ hit k ∧ hit k ≤ bonf k 15 := by
  cases k with
  | zero => decide
  | succ n =>
    change bonf (n+1) 14 ≤ hit (n+1) ∧ hit (n+1) ≤ bonf (n+1) 15
    unfold bonf hit
    rw [altSucc, altSucc]
    norm_num
    omega

theorem bonfWidth (k : ℕ) :
    bonf k 15 - bonf k 14 = (k.choose 15 : ℤ) := by
  have h : alt k 15 = alt k 14 + (-1 : ℤ)^15 * (k.choose 15 : ℤ) := by
    unfold alt
    rw [Finset.sum_range_succ]
  unfold bonf
  rw [h]
  norm_num
  ring

/-- Single-site Fourier identity for excluding the binary pair (0,0).
The character product is taken over the finite output positions. -/
def sign (x : ZMod 2) : ℤ := if x=0 then 1 else -1
def good (x y : ZMod 2) : ℤ := if x=0 ∧ y=0 then 0 else 1

theorem localFourier (x y : ZMod 2) :
    4 * good x y = 3-sign x-sign y-sign (x+y) := by
  revert x y
  decide

/-- Exact weighted even/odd parity enumeration recurrence. -/
def parityCounts : ℕ → ℤ × ℤ
  | 0 => (1,0)
  | n+1 =>
    let v := parityCounts n
    (v.1+2*v.2, v.2+2*v.1)

theorem parityFormula (n : ℕ) :
    2*(parityCounts n).1 = 3^n+(-1 : ℤ)^n ∧
    2*(parityCounts n).2 = 3^n-(-1 : ℤ)^n := by
  induction n with
  | zero => decide
  | succ n ih =>
    rcases ih with ⟨he,ho⟩
    simp only [parityCounts, pow_succ]
    constructor <;> linarith

/-- The additional residual boundary and code-dimension arithmetic. -/
theorem dimensions :
    190 + 4485 + 7752 = (12427 : ℕ) ∧
    190 + 4467 + 7752 = (12409 : ℕ) ∧
    4845 + 7752 = (12597 : ℕ) ∧
    38760 - (12427 : ℕ) = 26333 ∧
    38760 - (12597 : ℕ) = 26163 ∧
    93808 - (26333+26163 : ℕ) = 41312 ∧
    41312 - (5 : ℕ) = 41307 := by decide

/-- Exact arithmetic for the minimum-distance and thinning bound proof. -/
theorem binomialReceipts :
    (14 : ℕ).choose 1 = 14 ∧
    (14 : ℕ).choose 2 = 91 ∧
    (15 : ℕ).choose 1 = 15 ∧
    (33 : ℕ).choose 15 = 1037158320 ∧
    (34 : ℕ).choose 15 = 1855967520 ∧
    (33 : ℕ).choose 4 = 40920 ∧
    (34 : ℕ).choose 4 = 46376 := by decide

theorem errorArithmetic :
    (24968147243379557300136345600 : ℚ) /
      27196004793759378759611892453335850024960 <
      (919 : ℚ)/10^15 := by norm_num

#print axioms contractingExact
#print axioms surjective_of_no_dot_relation
#print axioms altSucc
#print axioms bonf14_15
#print axioms bonfWidth
#print axioms localFourier
#print axioms parityFormula
#print axioms dimensions
#print axioms binomialReceipts
#print axioms errorArithmetic

end ShtukaTensor19
