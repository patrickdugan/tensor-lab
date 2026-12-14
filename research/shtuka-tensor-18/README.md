# SHTUKA-TENSOR-18: exact global joint rank and optimal linear compression

Parent: SHTUKA-TENSOR-17 at 3bf5bc930bc25dd817139032ded2b23f52bd633c.
Scope: the ordinary elliptic example E/F2: y^2+xy=x^3+1, u=x, v=y, in the fixed-coordinate arithmetic-height model. This study uses the explicit cover/descent and relation theorem of 15, the affine counting reduction of 16, and the slice/moment decomposition of 17. The new global rank theorem is a finite exact computation with analytic upper bounds and independent lower-rank certificates. The arbitrary-field Bier basis theorem is a classical input. No claim concerning ordinary tensor rank, absolute shtukas, or novelty priority.

## 1. Main theorem

At N=20 in the trivial integral-slope twist the section space W has dimension 262144 over F2. For each of the 38760 six-subsets B of the twenty sites, the exceptional mixed-label count map c_B has 26 output coordinates. Write C for their joint map, with codomain the product of the 38760 count spaces. Then

    rank_F2(C) = 93808,
    dim ker(C) = 168336.

The rank is also the rank of the joint *actual mixed weight evaluation* map over this same exceptional family, as proved in section 6. This statement concerns the exceptional six-subset family, whose values suffice together with the distinguished diagonal for the full-weight predicate. It does not assert that the joint map of all binary label values has rank 93808.

The exact block ranks are

| Smaller complementary weight k | Original variables | Sample upper bound from 17 | Exact global rank | Further defect |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 0 |
| 2 | 190 | 190 | 190 | 0 |
| 4 | 4845 | 4845 | 4657 | 188 |
| 6 | 38760 | 38760 | 38760 | 0 |
| 8 | 125970 | 38760 | 38572 | 188 |
| 10 | 92378 | 11628 | 11628 | 0 |
| Total | 262144 | 94184 | 93808 | 376 |

Thus the previous 94184-variable universal sample has exactly 376 redundant linear directions, split into two equal defects of 188 in the weight-four and weight-eight blocks. No further linear reduction preserving the complete exceptional count-map output is possible below 93808 dimensions: the output image itself contains 2^93808 different values.

If F is the original full-weight count, let F_eff be the number of successful values in the image of C. Then

    F = 2^168336 F_eff.

All output values are equally frequent under a uniform section, since each fiber of a linear map has the size of the kernel. The distinguished all-x diagonal has rank five and factors through C. Its nonzero relation-target fiber has effective affine dimension 93803, rather than 262139 in the original section space. We give explicit independent generating row functions for the exceptional map below. This is an optimal *linear information-preserving* reduction, not an assertion that computing one particular Boolean predicate of those outputs requires 93808 variables, nor a practical exact enumeration of 2^93808 values.

## 2. Slice basis and joint moment maps

Use the original even-word complement-paired model from 15. For k=0,2,4,6,8 the coefficient variables e_A are indexed by the k-subsets A of a 20-element universe. For k=10 choose the representative of each complement pair containing a fixed last site. There are binom(19,9)=92378 such representatives.

At a label B of size six, the first five blocks have count coordinates indexed by j=|A intersect B|, with 0<=j<=min(k,6). Applying the invertible binary Pascal matrix gives the moments

    M_l(B,A)=binom(|A intersect B|,l) mod 2,
    0<=l<=min(k,6).

For k=10 the original count columns pair j with 6-j and map the middle j=3 to zero. The three equivalent moment coordinates from 17 are

    h1(j)=1+binom(j,1),
    h3(j)=binom(j,1)+binom(j,3),
    h5(j)=binom(j,2)+binom(j,3)+binom(j,4)+binom(j,5),

with all arithmetic in F2. The functions are invariant under complement of A, so their row space may be computed on the full 10-slice. Restriction to one representative per complement pair is an injective map on those symmetric row functions, and preserves its dimension. On the 19 remaining sites after fixing the representative, the degrees are at most five, hence the upper bound binom(19,5)=11628 by the arbitrary-field slice basis theorem of 17.

Write V_k for functions on all k-subsets and use the classical standard-subset basis: for each subset S with increasing 1-based entries s_i>=2i, the function v_(S,k)(A)=1_(S subset A) is a basis element for |S|<=min(k,20-k). These are the Bier inclusion-module basis vectors; the degree-at-most-d portion is spanned by the elements with |S|<=d. Its dimension is binom(20,d). The standard subsets are closed under taking subsets, since the jth element of a subset is at least the jth element of the original set. The level sizes used here for s=0,...,6 are

    1, 19, 170, 950, 3705, 10659, 23256.

All count-map rows belong to that degree filtration by the incidence moment identity. The row spans of different k blocks live on disjoint input coordinates, so the global rank is the sum of the block ranks.

## 3. Exact transform to sparse standard-set coordinates

Instead of enumerating every label/word pair, exploit a change of basis on the source of the row-span map. For a standard subset S of size s<=6 and an ordinary moment index l, consider the sum of all row functions corresponding to six-subsets B containing S:

    G_(k,s,l,S)(A) = sum_(B superset S, |B|=6) binom(|A intersect B|,l).

For each l these sums span exactly the same row space as the original rows, since the functions 1_(S subset B) for standard S are a basis of V_6. In the following identities all coefficients can be reduced mod two. Write j=|A intersect S|. Counting l-subsets T of A and then the six-subsets B containing S union T gives

    G_(k,s,l,S)(A) = f_(k,s,l)(j),
    f_(k,s,l)(j)
      = sum_(r=0)^l binom(j,r) binom(k-j,l-r)
                        binom(20-s-l+r,6-s-l+r).

A binomial with an inadmissible argument is zero. This formula counts T by r=|T intersect S|. The remaining choice of B has union size s+l-r, proving the third factor. Every possible overlap j=0,...,min(s,k) is realized for these parameters because k+s<=20.

Expand f(j) uniquely on this interval in the triangular Pascal basis:

    f(j)=sum_h c_h binom(j,h),
    c_h=sum_(j=0)^h (-1)^(h-j) binom(h,j) f(j).

Over F2 the signs are immaterial. Degrees above the stated moment bound vanish because G is a linear combination of degree-bounded incidence polynomials (equivalently check the finite triangular coefficients). Consequently

    G_(k,s,l,S) = sum_(T subset S) c_|T| v_(T,k).

Every subset T of S is standard, so this is the actual coordinate vector in the independent Bier basis. It is sparse, with support of size at most 2^s<=64. For the middle block take the linear combinations of the l expressions corresponding to h1,h3,h5. This proves that elimination on these small-support standard-set vectors gives exactly the global rank of the original row maps, with no random evaluation or rank estimate.

The implementation computes each coefficient two ways. First use Lucas parity and the closed Newton formula above. Independently, directly enumerate the six-subsets B containing a fixed S for every possible overlap with A and compare the reconstructed functions. The separate verifier uses a Pascal recurrence (not Lucas) and unit-triangular back substitution (not the closed Newton formula). All 662 coefficient entries agree.

## 4. Structural reduction of the equal 188-dimensional defects

For k=4 and k=8 the standard-set coefficient tables are particularly simple. The following entries are integer masks for c_h, with bit h indicating whether the sum over h-subsets of S occurs. The columns l run from zero through four or six respectively.

| s | k=4 masks | k=8 masks |
|---:|---|---|
| 0 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0, 0, 0 |
| 1 | 0, 0, 0, 0, 3 | 0, 0, 0, 0, 2, 0, 2 |
| 2 | 0, 0, 0, 2, 5 | 0, 0, 0, 2, 4, 2, 4 |
| 3 | 0, 0, 6, 0, 6 | 0, 0, 6, 0, 6, 0, 0 |
| 4 | 0, 2, 4, 2, 4 | 0, 2, 4, 2, 4, 0, 0 |
| 5 | 1, 0, 6, 0, 24 | 1, 0, 6, 0, 24, 0, 32 |
| 6 | 1, 2, 4, 8, 16 | 1, 2, 4, 8, 16, 32, 64 |

In either block all of levels 0,1,2 belong to the row span: the mask 1 from a standard 5-set generates the constant, and the size-one and size-two columns generate the respective basis functions after subtracting that constant when needed. In k=8 levels 5 and 6 are also generated individually by masks 32 and 64 at the corresponding sizes. All columns with a component at level 3 or 4 are pure vectors in those levels, given by precisely these three types:

    R_63(S) = sum_(T subset S, |T|=3) e_T, |S|=6;
    R_64(S) = sum_(T subset S, |T|=4) e_T, |S|=6;
    R_5(S)  = sum_(T subset S, |T|=3 or 4) e_T, |S|=5.

S is standard. Here e_T denotes a coordinate unit vector in the standard-set row basis, not an original section variable. Thus the same residual linear-algebra problem occurs in both blocks. Its ambient dimension is 950+3705=4655.

### 4.1 Exact lower certificate

Generate the three types on all the respective standard subsets. There are 23256 columns of each of the two six-set types and 10659 of the five-set type. Exact elimination chooses 4467 independent columns, with increments

    rank from R_63 alone = 780,
    additional rank from R_64 = 3536,
    additional rank from R_5 = 151.

The selected column witnesses are stored as type/subset pairs in rank-certificates.json. Independent replay uses lowest-bit pivots instead of highest-bit pivots to prove their independence.

### 4.2 Explicit annihilator family and exact upper certificate

The missing directions have a concrete low-incidence description. For each standard pair U define a functional on residual coordinates by

    L_U(e_T)=1_(U subset T), |T|=3 or 4.

It annihilates each generator. When U is not contained in S the sum is zero. If U is contained in S, the two six-set generator pairings are binom(4,1)=4 and binom(4,2)=6, both even. The five-set pairing is binom(3,1)+binom(3,2)=6, also even. Closure of the standard complex under subsets makes these ordinary subset counts valid without an extra standardness restriction.

There are also singleton functionals on the triple level alone or quad level alone:

    L^(3)_u(e_T)=[|T|=3 and u in T],
    L^(4)_u(e_T)=[|T|=4 and u in T].

For six-sets the counts on the two levels are binom(5,2)=10 and binom(5,3)=10. For five-sets they are binom(4,2)=6 and binom(4,3)=4. All are even. This proves every such functional annihilates all three generator types.

Of the 208 candidate functionals (170 pairs and 19 singletons on each of the two levels), 188 are independent: the pair lifts supply 170, the singleton triple lifts supply another 18, and the singleton quad lifts add none. The selected functionals are stored explicitly as their type and subset. Their independence is checked separately from the lower rank witnesses, and all their pairings with the 4467 selected lower columns are reconstructed in the original coordinates and checked to be zero. The subset-count argument above is an analytic upper proof on **all** generators, not only on the selected columns.

Hence residual rank is at most 4655-188=4467 and at least 4467, proving equality. These functionals span the entire residual annihilator. This is a structural explanation of the exact shared defect; it does not rely on comparing two numeric ranks alone.

### 4.3 Consequences for k=4 and k=8

Adding the pure levels proves

    rank(k=4) = 1+19+170+4467 = 4657,
    rank(k=8) = 1+19+170+4467+10659+23256 = 38572.

The defect is 188 relative to each of the degree-filtered upper bounds binom(20,4) and binom(20,6).

## 5. The other blocks and optimal global compression

For k=0 the constant moment is nonzero, giving rank one. For k=2 the degree-two moment is the ordinary inclusion matrix from pairs to six-subsets. In the two Bier bases the inclusion raising map is diagonal on each standard subset S, with scalar binom(6-|S|,2-|S|). These scalars are 15,5,1, all odd. Thus this map is injective and the block rank is 190. At k=6 the degree-six moment is the identity matrix on six-subsets, hence rank 38760.

For k=10 use the full degree-five standard basis of size binom(20,5)=15504 and the three folded moments. The coefficient-mask table is

| s | h1 | h3 | h5 |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 |
| 3 | 0 | 0 | 7 |
| 4 | 2 | 2 | 13 |
| 5 | 1 | 0 | 30 |
| 6 | 3 | 10 | 60 |

The independent lower certificate selects 11628 row generators (each specified by a standard S and moment index). Each is a legitimate sum of actual label rows by section 3. Replay reverses the numeric subset ordering within degrees and uses the opposite pivot convention, independently establishing their linear independence. The complement-representative upper bound binom(19,5)=11628 from section 2 matches. Thus the middle rank is exactly 11628. We do not claim a general analytic closed-form lower-rank proof for the middle slice beyond this finite certificate.

Summing the six block ranks gives 93808. In particular the weight-eight and folded-middle sample sizes were not all independently reducible beyond the old bound: the folded-middle sample bound is attained exactly. The reduction of 376 arises solely in the weight-four and weight-eight strata.

To define actual effective coordinates, take any independent basis of the global row space. For k=4,8 use the pure-level basis functions and the selected residual witness vectors. For k=0,2,6 take the standard basis (all belong to the row span by the preceding proofs). For k=10 take the selected 11628 row witnesses. These are explicit linear functionals of the section coefficients; a row expressed in the standard basis evaluates as the corresponding sum of moments sum_(A superset T) e_A. The resulting map q:W->F2^93808 is surjective, with kernel exactly ker C. Every joint count value is recovered linearly from q, since the basis spans all its rows. This supplies a minimal linear information-preserving model with uniform fibers of size 2^168336. It is distinct from the raw-word sample-coordinate construction of 17, although the rank theorem also guarantees that a subset of 93808 independent raw sample columns exists.

## 6. The actual exceptional weight map has the same rank

This follows from the relation theorem of 15 and the triangle obstruction of 16. For every exceptional label B, its weight is zero iff its count polynomial is either 0 or R, the unique nonzero relation in the 26-dimensional count space. The diagonal of c_B(e) is independent of B; the diagonal of R is nonzero. Consequently if *all* exceptional weights are zero, either all c_B(e) are zero or all c_B(e) are R. The latter repeated target is impossible because the family contains three six-subsets with empty symmetric difference. For example choose three disjoint triples A,D,E of sites and use A union D, A union E, D union E. Their relation-target inconsistency is the triangle obstruction certified in 16.

Thus the joint kernel of the actual exceptional rational-weight evaluations equals ker C, giving the same rank 93808. For a nonempty subfamily L the same proof gives a useful dichotomy: the joint actual weight rank is rank(c_L)-1 if the repeated relation target is attainable, and rank(c_L) otherwise. Indeed the projection from the count image to its weight image has a kernel consisting of zero and, only when attainable, the single repeated R vector. This is an exact linear statement about the quotient by the relation lines (each label has a common nonzero rational normalization). A generic kernel-equality implication is separately submitted to Lean.

The full-weight count formula is unaffected by which joint representation is used. The exact global Bonferroni interval from 16 remains unchanged, and the exceptional union count is still open. In the effective image the distinguished diagonal has rank five, with its zero set of dimension 93803. The additional exclusions lie in the specified *one* nonzero diagonal fiber of that same dimension. This is the starting point for a smaller structured counting problem, not a completed exact count.

## 7. Verification and qualification

Reproduce with Node >=18, no dependencies:

    node exact.mjs > /tmp/shtuka18.json
    cmp /tmp/shtuka18.json evidence.json
    node exact.mjs --certificates > /tmp/shtuka18-cert.json
    cmp /tmp/shtuka18-cert.json rank-certificates.json
    node replay.mjs > /tmp/shtuka18-replay.json
    cmp /tmp/shtuka18-replay.json replay-evidence.json

The generator constructs the complete standard-set basis census, compares closed coefficient formulas to actual six-subset sums, constructs residual lower and upper certificates, constructs the middle lower certificate, and also eliminates all transformed generators independently of the structural rank addition. The separate verifier regenerates the standard sets recursively (not by scanning all masks), uses Pascal recurrence and triangular substitution, validates every witness subset, reconstructs the actual columns and uses lowest-bit pivots. It checks the structural projection table and binds the total to the sample dimension from 17. No floating-point rank calculations.

| Check | Count |
|---|---:|
| Coefficient formula entries checked | 662 |
| Six-subset contributions in direct aggregate crosscheck | 426343 |
| Complete transformed generator columns processed | 1007760 |
| Independent residual lower witnesses | 4467 |
| Independent residual upper annihilators | 188 |
| Universal null parity checks across candidate families and generators | 11891568 |
| Actual lower/null dot-product checks | 839796 |
| Independent middle lower witnesses | 11628 |

GlobalRank.lean submits generic containment-count identities and the pair/singleton annihilator formulas, the finite rank sandwich arithmetic, global multiplicity arithmetic and the generic joint-kernel equality statement. These are separate from the Bier basis theorem, the actual coefficient extraction, rank witness independence and elliptic geometry, which remain mathematical inputs/proofs with exact independent code checks. No custom axioms or native_decide are used.

The parent 17 final head run 49208552715 passed both CI jobs. All nine declarations in its finite incidence-compression layer have axiom reports using only the standard Lean axioms, including its generic uniform-fiber cardinality theorem. The 18 CI is separate; qualification is read from the actual workflow result. Both original pinned upstream builds passed in 15. No upstream source changed. The inspected parent tree contains no AGENTS.md. This is a stacked branch in the authorized tensor-lab repository. The local shell has Node and a C++ compiler but no Lean, Lake or elan on PATH, so Lean qualification uses isolated pinned CI. Full repository regression, the upstream graph-leg/cover specification issue, and the full geometric/formal rank development remain outstanding.

Classical input: the arbitrary-field Bier inclusion-module basis and raising-map formula used explicitly in 17, with the cited work of Plaza and Xiang and Wilson. The new sparse formula and finite exact rank certificates are particular to the incidence problem above. No external submission or novelty claim.

## 8. Continuation SHTUKA-TENSOR-19

1. Qualify the 18 finite Lean declarations. Formalize the coefficient double-count and triangular basis change, the actual count-map rows, and the proof that the displayed null functionals annihilate the residual rows. Connect the explicit finite rank witnesses to that formal interface, instead of treating the arithmetic total as a kernel-qualified global rank theorem.
2. Develop an actual efficient evaluation of the effective coordinates and the dual row basis. Determine whether the residual annihilator proof admits an entirely symbolic independence/lower-bound argument via inclusion maps on the standard-subset complex. Generalize the transformed coefficient method to other label-size/word-slice pairs and other first-relation rectangles.
3. For the remaining effective 93803-dimensional nonzero diagonal fiber, look for an exact structured count or rigorous improvement of the global intersection bounds. Use the higher-order code structure from 17 and the explicit annihilator constraints from 18. Preserve resource limits and negative results; direct enumeration remains infeasible.
4. Consolidate and audit the manuscript, including the original upstream semantic graph-leg gap. Keep the arithmetic-height resource, ordinary rank, and classical bundle ingredients distinct. Commit and verify all artifacts and test status. CPU only.
