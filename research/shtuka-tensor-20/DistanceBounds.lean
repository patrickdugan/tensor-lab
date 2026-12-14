import Mathlib

/-! SHTUKA-TENSOR-20: complete finite matching-degree inequalities.
The probabilistic matching support proof and the shortening identities
are separate mathematical arguments in README.md. -/
namespace ShtukaTensor20

set_option maxRecDepth 16384
set_option maxHeartbeats 0

def profiles : ℕ → ℕ → ℕ → List (List ℕ)
  | 0, _, _ => [[]]
  | n+1, cap, budget =>
    (List.range (min cap budget + 1)).flatMap fun d =>
      (profiles n d (budget-d)).map (d :: ·)

def descending : ℕ → List ℕ → Prop
  | _, [] => True
  | cap, d::ds => d ≤ cap ∧ descending d ds

theorem profiles_complete (ds : List ℕ) (cap budget : ℕ)
    (h : descending cap ds) (hb : ds.sum ≤ budget) :
    ds ∈ profiles ds.length cap budget := by
  induction ds generalizing cap budget with
  | nil => simp [profiles]
  | cons d ds ih =>
    change d ≤ cap ∧ descending d ds at h
    have hd : d ≤ budget := by
      simp only [List.sum_cons] at hb
      omega
    have ht : ds.sum ≤ budget-d := by
      simp only [List.sum_cons] at hb
      omega
    have htail := ih d (budget-d) h.2 ht
    simp only [List.length_cons, profiles, List.mem_flatMap]
    refine ⟨d, List.mem_range.mpr (Nat.lt_succ_of_le (Nat.le_min.mpr ⟨h.1,hd⟩)), ?_⟩
    exact List.mem_map.mpr ⟨ds, htail, rfl⟩

def avoidNumerator (ds : List ℕ) : ℕ :=
  ((List.range 6).map fun i => 14-i-ds[i]!).prod

def firstOK (ds : List ℕ) : Bool :=
  decide (91*avoidNumerator ds > (24-ds.sum)*2162160)

def dualOK (ds : List ℕ) : Bool :=
  decide (91*avoidNumerator ds ≥ (29-ds.sum)*2162160 ∧
    (91*avoidNumerator ds = (29-ds.sum)*2162160 →
      ds = [8,8,8,0,0,0]))

theorem firstGapReceipts : (profiles 6 11 24).all firstOK = true := by decide
theorem dualGapReceipts : (profiles 6 8 29).all dualOK = true := by decide

theorem firstMatchingBound (ds : List ℕ) (hlen : ds.length=6)
    (hc : descending 11 ds) (hb : ds.sum ≤ 24) :
    91*avoidNumerator ds > (24-ds.sum)*2162160 := by
  have hm := profiles_complete ds 11 24 hc hb
  rw [hlen] at hm
  have hv := (List.all_eq_true.mp firstGapReceipts) ds hm
  exact of_decide_eq_true hv

theorem dualMatchingBound (ds : List ℕ) (hlen : ds.length=6)
    (hc : descending 8 ds) (hb : ds.sum ≤ 29) :
    91*avoidNumerator ds ≥ (29-ds.sum)*2162160 ∧
      (91*avoidNumerator ds = (29-ds.sum)*2162160 →
        ds = [8,8,8,0,0,0]) := by
  have hm := profiles_complete ds 8 29 hc hb
  rw [hlen] at hm
  have hv := (List.all_eq_true.mp dualGapReceipts) ds hm
  exact of_decide_eq_true hv

theorem noSmallNonstarProfile (w : ℕ) (ds : List ℕ)
    (hw : w≤25) (hlen : ds.length=6) (hc : descending 11 ds)
    (hb : ds.sum ≤ w-1)
    (hnecessary : 91*avoidNumerator ds ≤ (w-1-ds.sum)*2162160) :
    False := by
  have h := firstMatchingBound ds hlen hc (by omega)
  have hm : w-1-ds.sum ≤ 24-ds.sum := by omega
  have hmul := Nat.mul_le_mul_right 2162160 hm
  omega

theorem onlyDualProfile (w : ℕ) (ds : List ℕ)
    (hw : w≤30) (hlen : ds.length=6) (hc : descending 8 ds)
    (hb : ds.sum ≤ w-1)
    (hnecessary : 91*avoidNumerator ds ≤ (w-1-ds.sum)*2162160) :
    w=30 ∧ ds=[8,8,8,0,0,0] := by
  have h := dualMatchingBound ds hlen hc (by omega)
  have hm : w-1-ds.sum ≤ 29-ds.sum := by omega
  have hmul := Nat.mul_le_mul_right 2162160 hm
  have he : 91*avoidNumerator ds = (29-ds.sum)*2162160 := by omega
  have hd := h.2 he
  have hsum : ds.sum = 24 := by rw [hd]; decide
  have hw' : w = 30 := by omega
  exact ⟨hw', hd⟩

/-- The equality profile has three rows of degree greater than two;
a distance-two replacement removes only two rows. -/
theorem equalityHeavyRows :
    ([8,8,8,0,0,0] : List ℕ).filter (fun x => x > 2) = [8,8,8] := by decide

theorem starParity :
    (List.range 5).all (fun k => decide (((20-k).choose (6-k)) % 2 = 0)) = true ∧
    (15 : ℕ).choose 1 = 15 := by decide

theorem shorteningArithmetic :
    (19 : ℕ).choose 3 = 969 ∧
    (19 : ℕ).choose 3 - (19 : ℕ).choose 2 = 798 ∧
    1+18+(798-18 : ℕ)=799 ∧
    (18 : ℕ).choose 2 = 153 ∧
    (17 : ℕ).choose 1 = 17 ∧
    (17 : ℕ).choose 3 = 680 := by decide

def starWeight (q : ℕ) : ℕ :=
  q * (17-q).choose 2 + q.choose 3

theorem starThreeWeights :
    (List.range 17).map starWeight =
      [0,120,210,274,316,340,350,350,344,336,330,330,340,364,406,470,560] := by decide

theorem thinningThreshold :
    (65 : ℕ).choose 31 = 3397378086595889760 ∧
    (66 : ℕ).choose 31 = 6406484391866534976 ∧
    3397378086595889760 < (4 : ℕ)^31 ∧
    (4 : ℕ)^31 < 6406484391866534976 ∧
    (66 : ℕ).choose 4 = 720720 ∧
    (65 : ℕ).choose 31 * (66 : ℕ).choose 4 ≤
      (4 : ℕ)^31 * (65 : ℕ).choose 4 := by decide

theorem newErrorArithmetic :
    (24073612255628974080 : ℚ) / 446104072556879635862648405360640
      < (5397 : ℚ)/10^17 ∧
    (770355592180127170560 : ℚ) / 22258161906351137342686253547520
      < (3462 : ℚ)/10^14 := by norm_num

#print axioms profiles_complete
#print axioms firstGapReceipts
#print axioms dualGapReceipts
#print axioms firstMatchingBound
#print axioms dualMatchingBound
#print axioms noSmallNonstarProfile
#print axioms onlyDualProfile
#print axioms equalityHeavyRows
#print axioms starParity
#print axioms shorteningArithmetic
#print axioms starThreeWeights
#print axioms thinningThreshold
#print axioms newErrorArithmetic

end ShtukaTensor20
