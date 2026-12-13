import Mathlib

/-! SHTUKA-TENSOR-12: ordinary elliptic row-space and symbolic identities.
The theorem below is over finite binary coefficient spaces. The link
to elliptic functions and Riemann-Roch is a separate mathematical proof.
All rows and combinations are public, reproducible exact data. -/

namespace ShtukaTensor12

open scoped BigOperators
set_option maxRecDepth 8192
set_option maxHeartbeats 0

def row (n m : Nat) : Fin n → ZMod 2 :=
  fun i => if m.testBit i.val then 1 else 0

def dot {n : Nat} (a b : Fin n → ZMod 2) : ZMod 2 :=
  ∑ i, a i * b i

def combination (n : Nat) (rs : List Nat) : Fin n → ZMod 2 :=
  fun i => (rs.map fun m => row n m i).sum

theorem combination_zero {n : Nat} (rs : List Nat) (a : Fin n → ZMod 2)
    (h : ∀ m ∈ rs, dot (row n m) a = 0) :
    dot (combination n rs) a = 0 := by
  induction rs with
  | nil => simp [combination, dot]
  | cons m ms ih =>
    have h1 : dot (row n m) a = 0 := h m (by simp)
    have h2 : dot (combination n ms) a = 0 :=
      ih (fun j hj => h j (by simp [hj]))
    calc
      dot (combination n (m :: ms)) a =
          dot (row n m) a + dot (combination n ms) a := by
        simp [dot, combination, add_mul, Finset.sum_add_distrib]
      _ = 0 := by simp [h1, h2]

/-- A certificate is a list of target rows and lists of source rows whose
    sums equal them. All membership and equality checks are finite. -/
def check (n : Nat) (rows : List Nat) (cs : List (Nat × List Nat)) : Bool :=
  cs.all fun c =>
    decide (c.2.toFinset ⊆ rows.toFinset) &&
    decide (∀ i : Fin n, combination n c.2 i = row n c.1 i)

theorem certificate_sound (n : Nat) (rows : List Nat)
    (cs : List (Nat × List Nat)) (hc : check n rows cs = true)
    (a : Fin n → ZMod 2) (h : ∀ m ∈ rows, dot (row n m) a = 0) :
    ∀ c ∈ cs, dot (row n c.1) a = 0 := by
  intro c hmem
  have hc' := (List.all_eq_true.mp hc) c hmem
  have hb := Bool.and_eq_true_iff.mp hc'
  have hs : c.2.toFinset ⊆ rows.toFinset := of_decide_eq_true hb.1
  have he : ∀ i : Fin n, combination n c.2 i = row n c.1 i :=
    of_decide_eq_true hb.2
  have hx : ∀ m ∈ c.2, dot (row n m) a = 0 := by
    intro m hm
    apply h m
    have h' := hs (List.mem_toFinset.mpr hm)
    exact List.mem_toFinset.mp h'
  have hzero := combination_zero c.2 a hx
  have hfun : combination n c.2 = row n c.1 := funext he
  rw [hfun] at hzero
  exact hzero

#print axioms combination_zero
#print axioms certificate_sound

def rowsFiveO : List Nat := [0x408, 0x911, 0x1202, 0xc, 0x110, 0x200, 0x2001, 0x4022, 0x144, 0x280, 0x2040000, 0x4888000, 0x9010000, 0x60000, 0x880000, 0x1000000, 0x10008000, 0x20110000, 0xa20000, 0x1400000, 0x10200000000, 0x24440000000, 0x48080000000, 0x300000000, 0x4400000000, 0x8000000000, 0x80040000000, 0x100880000000, 0x5100000000, 0xa000000000, 0x40000008, 0x80040011, 0x100080002, 0xc, 0x40010, 0x80000, 0x200000001, 0x400008002, 0x50004, 0xa0000, 0x800000100, 0x1000800220, 0x2001000040, 0x180, 0x800200, 0x1000000, 0x4000000020, 0x8000100040, 0xa00080, 0x1400000, 0x10000002000, 0x20010004400, 0x40020000800, 0x3000, 0x10004000, 0x20000000, 0x80000000400, 0x100002000800, 0x14001000, 0x28000000]

def certFiveO : List (Nat × List Nat) := [
  (0x1, [0x200, 0x880000, 0x300000000, 0x5100000000, 0x80000, 0x200000001, 0x1000800220, 0x4000000020]),
  (0x8022, [0x4400000000, 0x400008002, 0x4000000020]),
  (0x110044, [0x60000, 0x8000000000, 0x80000, 0x50004, 0xa0000, 0x8000100040]),
  (0x220080, [0x200, 0x280, 0x880000, 0xa20000, 0x80000]),
  (0x400000, [0x1000000, 0x1400000]),
  (0x8, [0xc, 0x110, 0x144, 0x60000, 0x1000000, 0x8000000000, 0xa000000000, 0x40010, 0x80000, 0xa0000, 0x2001000040]),
  (0x40110, [0x110, 0x60000, 0x80000, 0xa0000]),
  (0x880200, [0x200, 0x880000]),
  (0x1000000, [0x1000000])
]

/-- In the trivial degree-five twist every solution has zero (x,x)
weight: the nine reduced evaluation coefficients are in the row space. -/
theorem checkFiveO : check 45 rowsFiveO certFiveO = true := by decide

theorem soundFiveO (a : Fin 45 → ZMod 2)
    (h : ∀ m ∈ rowsFiveO, dot (row 45 m) a = 0) :
    ∀ c ∈ certFiveO, dot (row 45 c.1) a = 0 :=
  certificate_sound 45 rowsFiveO certFiveO checkFiveO a h

section CurveIdentities
variable {R : Type*} [CommRing R] (x y : R)

/-- Cleared-denominator equation for the first degree-two line. -/
theorem splitP (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x^2+y)*(y+1)+(x^2+x*y)*x = (x+1)*(x+y+1) := by
  linear_combination hc + (x^3+x^2*y-x*y-x)*h2

/-- Cleared-denominator equation for the second degree-two line. -/
theorem splitR (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x^2+y)*y+(x^2+x*y)*(x+1) = (x+1)^2 := by
  linear_combination hc + (x^3+x^2*y-x)*h2

/-- First absolute Frobenius pullback line, after clearing x. -/
theorem frobeniusLine (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x+y)^2*(x^3+x^2+y+1)+(x*y)^2*x =
      x^3+x+x*y+y+1 := by
  linear_combination (2*x^3+x^2+x+y+1)*hc +
    (x^6+x^5+x^4+x^3*y+x^3+x^2)*h2

/-- First of three independent axis identities for the symmetric
two-copy coefficient tensor in the nontrivial twist. -/
theorem axis0 (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x+y)*(x^3+x^2+y+1)+(x*y)*(x^2+y+1) = x*y+y+1 := by
  linear_combination (x+1)*hc + (x^4+x^3*y+x^3+x)*h2

theorem axis1 (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x+y)*(x^2+y+1)+(x*y)*x = x+y+1 := by
  linear_combination hc + (x^3+x^2*y)*h2

theorem axis2 (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x+y)*(x*y+y+1)+(x*y)*(x+y+1) = x^3+x+x*y+y+1 := by
  linear_combination (2*x+1)*hc + (x^4+x)*h2

/-- Mixed evaluation at (x,y), after clearing x. -/
theorem mixedWeight (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x^3+x^2+y+1)+(x^2+y+1)*(x+y)+x*x*y =
      x*(x^2+x+1) := by
  linear_combination hc + (x^3+x^2*y+y+1)*h2

/-- Equal-x evaluation, after clearing x. -/
theorem equalXWeight (h2 : (2 : R) = 0) :
    (x^3+x^2+y+1)+x*x*x = x^2+y+1 := by
  linear_combination x^3*h2

/-- Equal-y evaluation, after clearing x. -/
theorem equalYWeight (hc : y^2 + x*y = x^3 + 1) (h2 : (2 : R) = 0) :
    (x^3+x^2+y+1)+x*y^2 =
      (x^3+x^2+y+1)+x*(x*y+x^3+1) := by
  linear_combination x*hc - x^2*y*h2
end CurveIdentities

/-- Exact block propagation on the ordinary curve, conditional on the
geometric slope lower bound and the one/two-copy attaining witnesses. -/
theorem allPowers (B : ℕ → ℕ)
    (hsub : ∀ m n, B (m+n) ≤ B m + B n)
    (hlow : ∀ n, (5*n+1)/2 ≤ B n)
    (h1 : B 1 = 3) (h2 : B 2 = 5) :
    ∀ n, 1 ≤ n → B n = (5*n+1)/2 := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    by_cases e1 : n = 1
    · subst n
      simpa using h1
    by_cases e2 : n = 2
    · subst n
      simpa using h2
    have h3 : 3 ≤ n := by omega
    have he := ih (n-2) (by omega) (by omega)
    have hs := hsub 2 (n-2)
    have hr : 2+(n-2) = n := by omega
    rw [hr,h2,he] at hs
    exact le_antisymm (by omega) (hlow n)

#print axioms checkFiveO
#print axioms soundFiveO
#print axioms splitP
#print axioms splitR
#print axioms frobeniusLine
#print axioms axis0
#print axioms axis1
#print axioms axis2
#print axioms mixedWeight
#print axioms equalXWeight
#print axioms equalYWeight
#print axioms allPowers

end ShtukaTensor12
