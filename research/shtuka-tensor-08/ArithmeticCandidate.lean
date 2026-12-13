import Mathlib

/-! Standalone elementary certificates for SHTUKA-TENSOR-08.
Uncompiled candidate. These declarations do not formalize the
Riemann-Roch, curve, splitting or function-field assertions. -/

namespace ShtukaTensor08

def dot6 (r a : Nat) : Bool :=
  (List.range 6).foldl
    (fun b i => b != (r.testBit i && a.testBit i)) false

def zeroKernel (rows : List Nat) : Bool :=
  (List.range 64).all fun a =>
    if rows.all (fun r => !(dot6 r a)) then a == 0 else true

/-- Finite certificate for the 2O basis, after coefficient extraction. -/
theorem mask2O : zeroKernel [0x11, 0x27, 0xa, 0x1, 0x6, 0x8] = true := by
  decide

/-- Finite certificate for the 2Q basis, after coefficient extraction. -/
theorem mask2Q : zeroKernel [0x2, 0x19, 0x5, 0x2, 0x8, 0x23, 0xe] = true := by
  decide

/-- Finite certificate for the 2P basis, after coefficient extraction. -/
theorem mask2P : zeroKernel [0x22, 0x8, 0x19, 0x5, 0x23, 0xe] = true := by
  decide

/-- Once the universal lower bound and exact two/three-copy attainers
are supplied, subadditivity gives the exact all-N formula. -/
theorem allPowers (B : ℕ → ℕ)
    (hsub : ∀ m n, B (m+n) ≤ B m + B n)
    (hlower : ∀ n, 2*n ≤ B n)
    (h2 : B 2 = 4) (h3 : B 3 = 6) :
    ∀ n, 2 ≤ n → B n = 2*n := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    by_cases e2 : n = 2
    · subst n
      simpa using h2
    by_cases e3 : n = 3
    · subst n
      simpa using h3
    have h4 : 4 ≤ n := by omega
    have he := ih (n-2) (by omega) (by omega)
    have hs := hsub 2 (n-2)
    have hr : 2 + (n-2) = n := by omega
    rw [hr, h2, he] at hs
    exact le_antisymm (by omega) (hlower n)

#print axioms mask2O
#print axioms mask2Q
#print axioms mask2P
#print axioms allPowers

end ShtukaTensor08
