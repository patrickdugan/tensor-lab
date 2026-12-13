import Mathlib

/-! Finite certificate and arithmetic propagation for SHTUKA-TENSOR-10.
The polynomial-pair checker is computational. Its interpretation in the
function field, Frobenius bundle splitting, and height lower bound are
separate mathematical arguments in README.md. -/

namespace ShtukaTensor10

set_option maxRecDepth 8192
set_option maxHeartbeats 0

def pm (a b : Nat) : Nat :=
  (List.range (b.log2 + 1)).foldl
    (fun s i => if b.testBit i then s.xor (a.shiftLeft i) else s) 0

abbrev Pair := Nat × Nat

def pa (a b : Pair) : Pair := (a.1.xor b.1, a.2.xor b.2)

def pp (a b : Pair) : Pair :=
  let p := pm a.2 b.2
  ((pm a.1 b.1).xor (pm p 8),
    ((pm a.1 b.2).xor (pm a.2 b.1)).xor p)

def fourth (a : Pair) : Pair := pp (pp a a) (pp a a)

def genA (j : Nat) : Nat := if j = 0 then 21 else 62
def genB (j : Nat) : Nat := if j = 0 then 1 else 3

def genD (j : Nat) : Pair := if j = 0 then (0x38, 0x5) else (0x10, 0xe)

def x : Pair := (2, 0)
def y : Pair := (0, 1)
def w : Pair := pa x y
def c : Pair := pp x y

/-- The two explicit fourth-power plane generators satisfy the pulled-back row. -/
theorem genOne : pa (pp (fourth w) (genA 0, 0)) (pp (fourth c) (genB 0, 0)) = genD 0 := by decide
theorem genTwo : pa (pp (fourth w) (genA 1, 0)) (pp (fourth c) (genB 1, 0)) = genD 1 := by decide
theorem minorOne : (pm (genA 0) (genB 1)).xor (pm (genA 1) (genB 0)) = 1 := by decide

def terms : List Nat := [0, 25, 26, 28, 41, 42, 44, 49, 50, 52, 56]

def rootRows : List Nat := [0x6b, 0x2d, 0x2d, 0x15, 0x2d, 0x15, 0x15, 0xf, 0x2d, 0x15, 0x15, 0xf, 0x15, 0xf, 0xf, 0x7, 0x2d, 0x15, 0x15, 0xf, 0x15, 0xf, 0xf, 0x7, 0x15, 0xe, 0xe, 0x7, 0xe, 0x7, 0x7, 0x2, 0x2d, 0x15, 0x15, 0xf, 0x15, 0xf, 0xf, 0x7, 0x15, 0xe, 0xe, 0x7, 0xe, 0x7, 0x7, 0x2, 0x15, 0xe, 0xe, 0x7, 0xe, 0x7, 0x7, 0x2, 0xe, 0x7, 0x7, 0x2, 0x7, 0x2, 0x2, 0x1]

def coefficient (i j : Nat) : Nat :=
  (List.range 6).foldl (fun a k =>
    let b := if j.testBit k then 1 else 0
    pm a (if i.testBit k then genB b else genA b)) 1

def liftedRow (i : Nat) : Nat :=
  terms.foldl (fun a j => a.xor (coefficient i j)) 0

def rowCheck (i : Nat) : Bool :=
  let a := rootRows[i]!
  liftedRow i == pm (pm a a) (pm a a)

def rootWeight (label : Nat) : Pair :=
  (List.range 64).foldl (fun s i =>
    let a := (List.range 6).foldl
      (fun r k => if i.testBit k then
        pp r (if label.testBit k then y else x)
        else r)
      ((rootRows[i]!, 0) : Pair)
    pa s a) (0, 0)

def liftWeight (label : Nat) : Pair :=
  terms.foldl (fun s j =>
    let a := (List.range 6).foldl (fun r k =>
      let b := if j.testBit k then 1 else 0
      let q := fourth (if label.testBit k then y else x)
      pp r (pa (genA b, 0) (pp (genB b, 0) q))) ((1, 0) : Pair)
    pa s a) (0, 0)

def weightCheck (label : Nat) : Bool :=
  let a := rootWeight label
  (a != (0, 0)) && (fourth a == liftWeight label)

theorem roots0 : (List.range 8).all (fun i => rowCheck (0 + i)) = true := by decide
theorem weights0 : (List.range 8).all (fun i => weightCheck (0 + i)) = true := by decide

theorem roots1 : (List.range 8).all (fun i => rowCheck (8 + i)) = true := by decide
theorem weights1 : (List.range 8).all (fun i => weightCheck (8 + i)) = true := by decide

theorem roots2 : (List.range 8).all (fun i => rowCheck (16 + i)) = true := by decide
theorem weights2 : (List.range 8).all (fun i => weightCheck (16 + i)) = true := by decide

theorem roots3 : (List.range 8).all (fun i => rowCheck (24 + i)) = true := by decide
theorem weights3 : (List.range 8).all (fun i => weightCheck (24 + i)) = true := by decide

theorem roots4 : (List.range 8).all (fun i => rowCheck (32 + i)) = true := by decide
theorem weights4 : (List.range 8).all (fun i => weightCheck (32 + i)) = true := by decide

theorem roots5 : (List.range 8).all (fun i => rowCheck (40 + i)) = true := by decide
theorem weights5 : (List.range 8).all (fun i => weightCheck (40 + i)) = true := by decide

theorem roots6 : (List.range 8).all (fun i => rowCheck (48 + i)) = true := by decide
theorem weights6 : (List.range 8).all (fun i => weightCheck (48 + i)) = true := by decide

theorem roots7 : (List.range 8).all (fun i => rowCheck (56 + i)) = true := by decide
theorem weights7 : (List.range 8).all (fun i => weightCheck (56 + i)) = true := by decide

/-- Given the exact slope lower bound and attaining blocks, tensor
subadditivity implies the optimal integer value at every N >= 3. -/
theorem allPowers (B : ℕ → ℕ)
    (hsub : ∀ m n, B (m+n) ≤ B m + B n)
    (hlow : ∀ n, (5*n+1)/2 ≤ B n)
    (h1 : B 1 = 3) (h3 : B 3 = 8)
    (h4 : B 4 = 10) (h6 : B 6 = 15) :
    ∀ n, 3 ≤ n → B n = (5*n+1)/2 := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    by_cases e3 : n = 3
    · subst n
      simpa using h3
    by_cases e4 : n = 4
    · subst n
      simpa using h4
    by_cases e5 : n = 5
    · subst n
      have hs := hsub 1 4
      rw [h1, h4] at hs
      exact le_antisymm (by omega) (hlow 5)
    by_cases e6 : n = 6
    · subst n
      simpa using h6
    have h7 : 7 ≤ n := by omega
    have he := ih (n-4) (by omega) (by omega)
    have hs := hsub 4 (n-4)
    have hr : 4 + (n-4) = n := by omega
    rw [hr, h4, he] at hs
    exact le_antisymm (by omega) (hlow n)

#print axioms genOne
#print axioms genTwo
#print axioms minorOne
#print axioms roots0
#print axioms weights0
#print axioms roots1
#print axioms weights1
#print axioms roots2
#print axioms weights2
#print axioms roots3
#print axioms weights3
#print axioms roots4
#print axioms weights4
#print axioms roots5
#print axioms weights5
#print axioms roots6
#print axioms weights6
#print axioms roots7
#print axioms weights7
#print axioms allPowers

end ShtukaTensor10
