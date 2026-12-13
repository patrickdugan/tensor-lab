import Mathlib

/-! SHTUKA-TENSOR-11: abstract dimension theorem.
This isolates the finite-dimensional linear-algebra step of the
descent-space proof from the Hasse expansion and tensor geometry. -/

namespace ShtukaTensor11

/-- If the square of an endomorphism is exact, its kernel has one quarter
of the dimension of the ambient space. This includes the regular modules
of a nilpotent operator with all Jordan blocks of length four. -/
theorem quarter_of_square_exact {K V : Type*} [Field K] [AddCommGroup V]
    [Module K V] [FiniteDimensional K V]
    (B : V →ₗ[K] V)
    (hex : LinearMap.range (B.comp B) = LinearMap.ker (B.comp B)) :
    4 * Module.finrank K (LinearMap.ker B) = Module.finrank K V := by
  classical
  let S := LinearMap.ker (B.comp B)
  let T := LinearMap.ker B
  have toS (x : T) : (x : V) ∈ S := by
    apply LinearMap.mem_ker.mpr
    have hx : B (x : V) = 0 := LinearMap.mem_ker.mp x.property
    rw [LinearMap.comp_apply, hx, map_zero]
  let g : S →ₗ[K] T := {
    toFun := fun x => ⟨B (x : V), LinearMap.mem_ker.mpr (by
      simpa only [LinearMap.comp_apply] using LinearMap.mem_ker.mp x.property)⟩
    map_add' := by
      intro x y
      apply Subtype.ext
      exact B.map_add (x : V) (y : V)
    map_smul' := by
      intro a x
      apply Subtype.ext
      exact B.map_smul a (x : V)
  }
  have hg_apply (x : S) : (g x : V) = B (x : V) := rfl
  have hsurj : Function.Surjective g := by
    intro y
    have hr : (y : V) ∈ LinearMap.range (B.comp B) := by
      rw [hex]
      exact toS y
    rcases LinearMap.mem_range.mp hr with ⟨z, hz⟩
    have hz' : B (B z) = (y : V) := by
      simpa only [LinearMap.comp_apply] using hz
    have hS : B z ∈ S := by
      apply LinearMap.mem_ker.mpr
      rw [LinearMap.comp_apply, hz']
      exact LinearMap.mem_ker.mp y.property
    refine ⟨⟨B z, hS⟩, ?_⟩
    apply Subtype.ext
    exact hz'
  have back (x : LinearMap.ker g) : ((x : S) : V) ∈ T := by
    apply LinearMap.mem_ker.mpr
    have hx : g (x : S) = 0 := LinearMap.mem_ker.mp x.property
    exact congrArg (fun z : T => (z : V)) hx
  let e : T ≃ₗ[K] LinearMap.ker g := {
    toFun := fun x => ⟨⟨(x : V), toS x⟩, LinearMap.mem_ker.mpr (by
      apply Subtype.ext
      exact LinearMap.mem_ker.mp x.property)⟩
    invFun := fun x => ⟨((x : S) : V), back x⟩
    left_inv := by intro x; rfl
    right_inv := by intro x; apply Subtype.ext; apply Subtype.ext; rfl
    map_add' := by intro x y; apply Subtype.ext; apply Subtype.ext; rfl
    map_smul' := by intro a x; apply Subtype.ext; apply Subtype.ext; rfl
  }
  have hg_rank := LinearMap.finrank_range_add_finrank_ker g
  have htop : Module.finrank K (⊤ : Submodule K T) = Module.finrank K T := finrank_top K T
  have heq : Module.finrank K T = Module.finrank K (LinearMap.ker g) := e.finrank_eq
  rw [LinearMap.range_eq_top.mpr hsurj, htop, ← heq] at hg_rank
  have hb_rank := LinearMap.finrank_range_add_finrank_ker (B.comp B)
  rw [hex] at hb_rank
  change Module.finrank K T + Module.finrank K T = Module.finrank K S at hg_rank
  change Module.finrank K S + Module.finrank K S = Module.finrank K V at hb_rank
  change 4 * Module.finrank K T = Module.finrank K V
  omega

/-- A contracting homotopy for the square gives the exactness required
by the preceding dimension theorem. -/
theorem quarter_of_contracting_square {K V : Type*} [Field K]
    [AddCommGroup V] [Module K V] [FiniteDimensional K V]
    (B H : V →ₗ[K] V)
    (hfour : ∀ x, B (B (B (B x))) = 0)
    (hcontract : ∀ x, B (B (H x)) + H (B (B x)) = x) :
    4 * Module.finrank K (LinearMap.ker B) = Module.finrank K V := by
  apply quarter_of_square_exact B
  ext x
  constructor
  · intro hx
    rcases LinearMap.mem_range.mp hx with ⟨z, hz⟩
    have hz' : B (B z) = x := by
      simpa only [LinearMap.comp_apply] using hz
    apply LinearMap.mem_ker.mpr
    rw [LinearMap.comp_apply, ← hz']
    exact hfour z
  · intro hx
    have hz : B (B x) = 0 := by
      simpa only [LinearMap.comp_apply] using LinearMap.mem_ker.mp hx
    apply LinearMap.mem_range.mpr
    refine ⟨H x, ?_⟩
    have h := hcontract x
    rw [hz, map_zero, add_zero] at h
    exact h

/-- Counting nilpotent blocks gives the same quarter-dimension formula.
This arithmetic corollary does not assume that a Jordan form has been
constructed. -/
theorem jordan_counts (a b c d : ℕ)
    (h : 2 * (c + 2*d) = a + 2*b + 3*c + 4*d) :
    a = 0 ∧ b = 0 ∧ c = 0 := by omega

#print axioms quarter_of_square_exact
#print axioms quarter_of_contracting_square
#print axioms jordan_counts

end ShtukaTensor11
