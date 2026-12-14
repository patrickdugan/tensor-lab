import Mathlib

/-! SHTUKA-TENSOR-15: finite exact relation certificates.
Polynomial pairs encode the reduced affine ring of the ordinary elliptic
curve. The connection of these finite computations to the function
field and the geometric descent theorem is proved separately in README.md.
No custom axioms or native_decide are used. -/

namespace ShtukaTensor15

set_option maxRecDepth 8192
set_option maxHeartbeats 0

def pm (a b : Nat) : Nat :=
  (List.range (b.log2 + 1)).foldl
    (fun s i => if b.testBit i then s.xor (a.shiftLeft i) else s) 0

abbrev Pair := Nat × Nat

def pa (a b : Pair) : Pair := (a.1.xor b.1, a.2.xor b.2)

def pp (a b : Pair) : Pair :=
  let p := pm a.2 b.2
  ((pm a.1 b.1).xor (pm p 9),
    ((pm a.1 b.2).xor (pm a.2 b.1)).xor (pm p 2))

def power (a : Pair) (n : Nat) : Pair :=
  (List.range n).foldl (fun p _ => pp p a) (1, 0)

def x : Pair := (2, 0)
def A : Pair := (3, 1)
def B : Pair := (1, 1)
def C : Pair := (11, 7)
def D : Pair := (15, 7)

/-- The norm in the quadratic x-coordinate extension. -/
def norm (a : Pair) : Pair :=
  pp a (a.1.xor (pm a.2 2), a.2)

theorem normA : norm A = (0xa, 0) := by decide
theorem normB : norm B = (0xa, 0) := by decide
theorem normC : norm C = (0x9a, 0) := by decide
theorem normD : norm D = (0xb2, 0) := by decide

def support : List (Nat × Nat) := [(0, 2), (1, 3), (2, 0), (2, 2), (2, 6), (4, 0), (4, 2), (4, 4), (4, 6), (6, 2), (6, 6), (7, 1)]

def terms : List (Nat × Nat) :=
  support.flatMap fun s => [s, (14-s.1, 6-s.2)]

/-- After clearing the common square denominator and taking its root,
each term of the relation becomes this polynomial pair. -/
def termRoot (a b i j : Nat) : Pair :=
  pp (pp (power A (a-i)) (power B i))
    (pp (pp (power C (b-j)) (power D j)) (power x ((i+j)/2)))

def mixedNumerator : Pair :=
  terms.foldl (fun s ij => pa s (termRoot 14 6 ij.1 ij.2)) (0, 0)

def equalNumerator : Pair :=
  terms.foldl (fun s ij => pa s (termRoot 20 0 (ij.1+ij.2) 0)) (0, 0)

def diagonalMask : Nat :=
  terms.foldl (fun a ij => a.xor (1 <<< (ij.1+ij.2))) 0

theorem relationParity : terms.all (fun ij => (ij.1+ij.2)%2 == 0) = true := by decide
theorem relationMixedZero : mixedNumerator = (0, 0) := by decide
theorem relationDiagonalMask : diagonalMask = 0x15150 := by decide
theorem relationEqualValue : equalNumerator = (0x4109387000, 0xb2289a000) := by decide
theorem relationEqualNonzero : equalNumerator ≠ (0, 0) := by
  rw [relationEqualValue]
  decide

/-- The scalar parity constraint and complement pairing preserve
parity at every positive even length. This numerical statement is
independent of the geometric identification of those labels. -/
theorem complementaryParity (N k : Nat) (hN : N % 2 = 0) (hk : k ≤ N) :
    (N-k)%2 = k%2 := by omega

/-- The rank expression in the interior relation rectangle has the
uniform lower bound used in the union estimate. Here twice the
rank is 3*a+7*b-32-2*f, with f in {0,1}. -/
theorem interiorRankBound (a b f r : ℕ) (hf : f ≤ 1)
    (hr : 2*r+32+2*f = 3*a+7*b) :
    3*(a+b) ≤ 2*r+34 := by omega

#print axioms normA
#print axioms normB
#print axioms normC
#print axioms normD
#print axioms relationParity
#print axioms relationMixedZero
#print axioms relationDiagonalMask
#print axioms relationEqualValue
#print axioms relationEqualNonzero
#print axioms complementaryParity
#print axioms interiorRankBound

end ShtukaTensor15
