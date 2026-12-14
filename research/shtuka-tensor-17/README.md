# SHTUKA-TENSOR-17: incidence-code compression and higher-order cube relations

Parent: SHTUKA-TENSOR-16 at ce370b1053a23d464878bea777177083eff3acc8. Scope: the ordinary elliptic example E/F2: y^2+xy=x^3+1, u=x, v=y, in the fixed-coordinate arithmetic-height model. We use the explicit section and mixed-relation theorems of 15 and the affine event model of 16 as mathematical inputs. The new compression proof uses the classical Bier inclusion-matrix basis. The complete cube-family ranks have explicit finite rank certificates. No new assertion about ordinary tensor rank, absolute shtukas, or priority.

## 1. Main results

At N=20 in the trivial integral-slope twist, the original exact counting problem has 262144 binary section variables and 38760 exceptional label events indexed by six-subsets B of the 20 tensor sites. The following results hold.

**Universal compression theorem.** There is a single explicit set of 94184 section-word coordinates that preserves the joint image of every family of exceptional evaluation count maps, including the family of all 38760. Uniform binary assignments on those coordinates have the same joint output distribution as uniform assignments on all 262144 original coordinates. This replaces the global full-weight count F by

    F = 2^167960 F_sample.

The smaller problem is exact, including all event intersections, affine target consistency, and the distinguished diagonal nonvanishing test. The count F_sample is still open; 94184 is an upper bound on the effective number of variables, not a proof of minimality.

**Higher incidence-code theorem for cube families.** Consider a t-dimensional cube of six-subsets, with 0<=t<=6: select one element from each of t disjoint pairs and include a fixed core of 6-t other elements. The family has q=2^t labels. For any subset L of its labels, let rho_l(L) be the rank of the binary monomial evaluation matrix of degree <=l on the t-bit points of L. Then the exact joint count-map rank is

    r(L)=5 rho_0(L)+5 rho_1(L)+4 rho_2(L)+4 rho_3(L)
         +3 rho_4(L)+3 rho_5(L)+2 rho_6(L).

Every repeated relation target in such a family is attainable. This applies to every subfamily of the 64-label cube (including those of orders above four), using analytic polynomial-degree upper bounds and explicit full-cube lower-rank certificates.

In particular the full-cube ranks are:

| Cube dimension | Labels | Exact rank | Affine-only upper bound | Additional deficiency |
|---:|---:|---:|---:|---:|
| 0 | 1 | 26 | 26 | 0 |
| 1 | 2 | 47 | 47 | 0 |
| 2 | 4 | 84 | 84 | 0 |
| 3 | 8 | 149 | 153 | 4 |
| 4 | 16 | 262 | 286 | 24 |
| 5 | 32 | 456 | 547 | 91 |
| 6 | 64 | 784 | 1064 | 280 |

Already at eight simultaneous events the affine-incidence explanation alone is insufficient. The additional deficiency is four at that size, and reaches 280 at 64 labels. Quadratic and higher incidence-code relations explain the differences exactly for this structured class.

**Exact local union counts.** For the 8- and 16-label cubes the complete inclusion-exclusion calculation has been carried out, with exact dyadic numerators and independently checked rank histograms. This is a count for the selected subfamilies, not for the union of all exceptional events. The previous global Bonferroni interval from 16 remains valid and unchanged.

## 2. The exact slice and moment model

Study 15 identifies the section space with even binary words of length 20 with complementary-word symmetry. There is one variable per complement orbit. Decompose it as a direct sum over the smaller of the two word weights k=0,2,4,6,8,10. For k<10 the unique smaller-weight representative is a k-subset A of the site universe. For k=10 choose the representative containing the last site. It corresponds to a 9-subset of the other 19 sites.

At a six-subset B, put j=|A intersect B|. For k<10 the canonical count coordinates at fixed k consist of one bit for each j=0,...,min(k,6). The column of the count map for A is the coordinate vector at j. This is equivalent to the lexicographic complementary-pair convention of 16 by a permutation of coordinates. At k=10, pair j with 6-j, retain j=0,1,2, and assign zero column at j=3. This is exactly the earlier folded middle stratum. Thus the block widths are 1,3,5,7,7,3, totaling 26. The full domain dimensions are:

| Smaller word weight k | Original variables | Retained variables |
|---:|---:|---:|
| 0 | 1 | 1 |
| 2 | 190 | 190 |
| 4 | 4845 | 4845 |
| 6 | 38760 | 38760 |
| 8 | 125970 | 38760 |
| 10 | 92378 | 11628 |
| Total | 262144 | 94184 |

Change the coordinates in each ordinary block by the binary Pascal matrix. The column at j in degree l becomes binom(j,l) mod 2, for 0<=l<=min(k,6). This matrix is triangular with unit diagonal in the j=0,...,min(k,6) ordering and is invertible. The identity

    binom(|A intersect B|,l) mod 2
      = sum_(T subset B, |T|=l) product_(a in T) 1_(a in A)

shows it is a polynomial of degree at most l in the incidence bits of A. The same identity with A and B exchanged proves the degree bound in B.

For k=10 use three moment functions, over F2:

    h1(j) = 1 + binom(j,1)
    h3(j) = binom(j,1)+binom(j,3)
    h5(j) = binom(j,2)+binom(j,3)+binom(j,4)+binom(j,5).

Each is symmetric under j->6-j and vanishes at j=3. Their values at j=0,1,2 are (1,0,1), (0,1,0), (0,0,1), giving an invertible three-by-three change of basis. Their degrees in the incidence bits are at most 1,3,5. The choice of representative with the last site present substitutes the constant one for that bit and preserves the degree bound on the 19-site 9-slice.

The transformed repeated relation target is derived directly from the 12 count-pair representatives in 15. The target by block (degree order as above) is

    k=0: 0
    k=2: 0, 0, 1
    k=4: 1, 1, 0, 1, 0
    k=6: 1, 0, 1, 0, 0, 0, 0
    k=8: 1, 1, 0, 0, 0, 0, 1
    k=10: 1, 0, 0

The independent verifier binds these moment values to the original one-hot target coordinates from the parent relation, including the folded middle term. During development an indexing error moved the middle target contribution into weight four by changing j before saving k; this was corrected in commit 90259df9134dfae616034c5ba8006b9edacfee61. None of the ranks, target attainability results, cube witness profiles or exact union counts changed on replay. The incorrect intermediate target receipt is superseded.

## 3. A universal sample set for every intersection map

For n,k,d satisfying 0<=d<=min(k,n-k), write D_d(n,k) for the space of functions on the k-subsets of [n] obtained by restricting squarefree polynomials of degree <=d over F2. The classical Bier basis theorem gives a basis of this space consisting of the monomial functions 1_(S subset A) for standard subsets S of size <=d, where a standard subset with increasing entries s_1,...,s_j in the 1-based universe satisfies s_i>=2i. This degree-filtration version follows from the basis/straightening theorem for inclusion modules. The number of such sets of size j is binom(n,j)-binom(n,j-1); summing through d gives dim D_d(n,k)=binom(n,d). For k>n/2 the same statement follows by replacing A with its complement: monomials transform to their own top-degree term plus lower-degree terms, with invertible triangular transformation on the standard basis.

We need the following transfer observation. Let g be a squarefree polynomial of degree <=d on n variables, with d<=min(k,n-k), and suppose its restriction to the k-slice is zero. Its restriction to the (k-1)-slice has degree <=d-1. If k=d this is immediate because every function on that slice is a combination of the degree-(d-1) point indicators. Otherwise both slices admit the degree-d standard basis. To prove the transfer, expand the degree-d homogeneous coefficient vector on the d-slice in the standard basis. The raising map from functions on d-subsets to functions on k-subsets is

    (U_(d,k) v)(A)=sum_(T subset A, |T|=d) v(T).

It maps the standard basis vector 1_(S subset T) to binom(k-|S|,d-|S|)1_(S subset A). For |S|=d the scalar is one, independently of k. Thus the top-degree standard coefficients of the polynomial restriction are independent of which of these slices is used; lower-degree homogeneous components only contribute lower-degree basis elements. Vanishing on the k-slice forces all top-degree coefficients to be zero, and the (k-1)-slice restriction belongs to D_(d-1). This uses inclusion counts in F2 and does not rely on characteristic-zero rank formulas.

Define T(n,k,d) recursively as a subset of the k-slice:

* d=0: retain the first k sites, a single word.
* n=k+d and d>0: retain every k-subset.
* Otherwise: retain T(n-1,k,d), which omits site n, and also the words obtained by adding site n to T(n-1,k-1,d-1).

All recursive calls have valid parameters. Their cardinalities add by Pascal's identity, so T has binom(n,d) distinct members. We prove by induction that restriction to T is injective on D_d(n,k). Both base cases are direct. In the recursive step write the polynomial f=g+x_n h, where deg(g)<=d and deg(h)<=d-1. If f vanishes on T, then g vanishes on T(n-1,k,d), hence on the full k-slice of n-1 variables by induction. The transfer observation applies on those n-1 variables because n-1>=k+d. On the (k-1)-slice, g+h has degree <=d-1 and vanishes on T(n-1,k-1,d-1); by induction it vanishes on that entire slice. These are both halves of the n-variable k-slice, proving injectivity. This is an explicit unisolvent sampling set of the minimum cardinality for the whole degree-filtered function space. It need not be a minimum sample for our particular count maps.

Apply this construction to each block. For k<10 retain T(20,k,min(k,6)). For k=10 retain T(19,9,5) with the last site appended. Their sizes are exactly those in section 2. In particular the weight-eight block shrinks from 125970 to 38760 and the folded middle block from 92378 to 11628. In all blocks every transformed count-map row, for any B, is a function of degree within the indicated cutoff. So any linear combination of rows of any joint map vanishes on its retained sample columns if and only if it vanishes on all original columns. The transpose kernel is identical, and by linear duality the image of the joint map is identical as a subspace of the same output coordinates. This holds for arbitrary families of labels, without a bound on their cardinality; no enumeration of incidence orbits is necessary to justify it.

A uniform input on a finite binary linear space pushes forward uniformly on the image, since every attainable fiber is a translate of the kernel. The sample space and the full section space therefore give identical distributions of all output predicates jointly. In particular the diagonal evaluation condition is itself read from any count polynomial by specializing its two variables equally, and the remaining exceptional bad events are exactly the repeated relation targets. By the results of 15 no other labels require independent exclusions at N20,O. Thus their full-weight probabilities are equal, proving the integer count factor 2^167960. The same reasoning proves exact equality of all intersection ranks and target attainability tests after compression. This is an exact counting reduction, not a sampling estimator. Enumerating 2^94184 assignments is still computationally infeasible.

For completeness the sampled variables can be treated as six independent binary input blocks. For any finite family of labels form the matrices of the indicated moment rows on the retained words, separately for each k. The sum of the six block ranks is exactly the joint rank, and the repeated relation target is attainable precisely when each transformed target block is in the corresponding image. The block decomposition is direct because the original section variables split by k. This supplies a general all-order incidence-code algorithm with no assumption of generic position or affine-only relations.

Classical reference for the basis input: Rafael Plaza and Qing Xiang, *Resilience of ranks of higher inclusion matrices*, J. Algebraic Combinatorics, DOI 10.1007/s10801-017-0791-1, Theorem 8 and its degree-filtration proof, and the raising-map identity in section 2.2. Related classical diagonal forms: R. M. Wilson, *A Diagonal Form for the Incidence Matrices of t-Subsets vs. k-Subsets*, European J. Combinatorics 11 (1990), 609–615. The exact sampling recursion and application here are derived above. No priority claim is made.

## 4. Higher-degree incidence codes

For any label family L, let R_l(L) be the restriction to those incidence vectors of the space of all multilinear degree <=l functions in the 20 binary variables, and rho_l(L) its binary dimension. Each transformed output moment of degree l belongs to this code: exchange A and B in the intersection identity from section 2. The middle moments satisfy the same degree restrictions. The multiplicities of the degrees 0,...,6 across all six input blocks are

    (5,5,4,4,3,3,2).

Hence a general all-order rank upper bound is

    rank(c_L) <= sum_(l=0)^6 m_l rho_l(L).

For an arbitrary family this need not be equality. There can be extra slice and parity restrictions coupling moments; for example the inconsistent triangle of 16 has an odd incidence relation that is not a relation of the affine evaluation code containing constants. The universal sample theorem supplies the exact rank in those cases by finite elimination.

For a t-cube of six-subsets, parametrize the choice in each disjoint pair by u_i in F2. At each site the label membership bit is constant, u_i, or 1+u_i. Thus every moment of degree <=l in the membership bits is a polynomial in u of degree <=l after reducing u_i^2=u_i. Denote this Reed–Muller evaluation space on all t-bit words by RM(l,t). Its dimension is sum_(j=0)^min(l,t) binom(t,j), since the monomial functions on the full Boolean cube are independent (Möbius inversion over F2). In each k-block we have a proven upper bound equal to the sum of these dimensions over the listed moment degrees.

We certify that the upper bound is attained in every full cube with t=0,...,6 and each of the six blocks. A word is described by its occupancy mask pm on the 2t paired sites and its intersection count c with the common core of 6-t sites. It is realizable at weight k precisely when 0<=c<=6-t and 0<=k-wt(pm)-c<=14-t; the leftover ones can be placed arbitrarily outside the pairs and core. Its count at label u is

    j(u)=c+sum_i 1_(the chosen site of pair i belongs to pm).

At the middle stratum these profiles may include both representatives of a complement orbit, but their columns are equal, so this does not alter the image. Each realizable profile thus gives an actual column of the count map. The complete finite lower certificates are stored in cube-rank-witnesses.json, listing independent profiles for each of the 42 (t,k) blocks. The exact generator inserts moment-transformed columns and checks the Möbius coefficients above each degree vanish. The independent replay reconstructs **original one-hot count columns**, checks profile realizability, independence and the repeated target's span. There are 1808 independent columns in total. Their counts attain the analytic polynomial-code dimension for all blocks. The image therefore equals the direct product of its respective RM(l,t) spaces. These are finite rank certificates over F2 with an analytic upper proof, not extrapolations from the first few ranks.

For any subfamily L of a full cube, simply project this full-product image onto those evaluation positions. Restriction is onto each restricted code separately. Consequently the dimension of the image is the sum of the restricted code dimensions, giving the exact formula in section 1. Each component of the repeated relation target is a constant function of u and hence belongs to every indicated code; it is therefore attainable. This proves both rank and consistency for every cube subfamily, even though enumerating all subfamilies of the 64-label cube is impractical.

The full-cube affine-only bound from common diagonal and linear incidence relations is 5+5(t+1)+16q. Indeed there are q-t-1 independent even affine dependencies among the q incidence vectors, and they give five constraints on the degree-one components, in addition to the common diagonal constraints. No odd affine dependency occurs in the cube (each pair contributes one site to each label). For q>=8, the exact rank can be strictly smaller. In a 3-cube the degree-two code has dimension seven, not eight. There are four degree-two components, yielding exactly the extra deficiency four. For larger cubes the higher codes explain all extra deficiency in the table. For example the rank 784 at q=64 is 280 below the affine-only bound 1064. This disproves any attempt to extend the q<=4 affine classification of 16 as a universal rank law.

## 5. Exact union on smaller cubes

For a nonempty cube subfamily L, the simultaneous additional bad events have uniform probability 2^-r(L) in the original section space. In the common nonzero diagonal fiber the conditional probability is 2^(5-r(L)). Thus we can perform exact inclusion-exclusion over the labels of the cubes up through t=4. The script computes each rho_l using binary rank on the restricted monomial-evaluation rows, and the independent replay computes the same rank from the restricted monomial columns.

| Cube dimension | Labels | Joint rank | Nonempty subfamilies counted | Union probability (decimal floor) |
|---:|---:|---:|---:|---:|
| 0 | 1 | 26 | 1 | 0.000000014901161193847656250000 |
| 1 | 2 | 47 | 3 | 0.000000029802315282267954898998 |
| 2 | 4 | 84 | 15 | 0.000000059604602142840031869446 |
| 3 | 8 | 149 | 255 | 0.000000119209090599004971737878 |
| 4 | 16 | 262 | 65535 | 0.000000238417726452176931729653 |

The exact 16-label union numerator over denominator 2^262 is

    1766840746054944850288336144546405803355571411960632782865135305685471231.

These union probabilities concern only additional bad events in the selected cube, measured relative to the full section space. The conditional probability in the diagonal fiber is 32 times the displayed value. For the full global family of 38760 events we retain the exact four-moment enclosure of 16; the new reduction does not provide its exact union. The computation deliberately caps direct inclusion-exclusion at sixteen labels. The rank formula remains valid for any subfamily of a cube through 64 labels and supplies exact higher-order intersection probabilities on demand.

## 6. Verification

Run Node >=18, no dependencies:

    node exact.mjs > /tmp/shtuka17.json
    cmp /tmp/shtuka17.json evidence.json
    node replay.mjs > /tmp/shtuka17-replay.json
    cmp /tmp/shtuka17-replay.json replay-evidence.json

The exact generator also supports --samples and --witnesses to print the corresponding JSON files. The committed sample-words.json stores one 5-hex-digit mask per sampled word, in each of the six blocks. The independent verifier checks every mask's membership in the recursive construction, distinctness and exact cardinality. It checks every cube witness with the original count-coordinate basis and binds the target to the relation from 15. The original and compressed ranks, images and target consistency are independently compared by scanning the full and sampled word lists for the six pair shapes, two triple examples, four representative quads and five seeded irregular families of sizes 5,6,8,12,16. This includes triangle and empty/full-xor cases from 16. These are crosschecks; the universal result is the proof in section 3, not an assertion that all families were enumerated.

| Check | Count |
|---|---:|
| Small slice interpolation systems (n<=11) | 202 |
| Small interpolation matrix entries | 1427449 |
| Independent small rank rows | 7415 |
| Moment transform/complement checks | 33 |
| Direct-vs-sampled family blocks | 102 |
| Image inclusion crosschecks on family pivots | 1768 |
| Cube realizable profiles | 21212 |
| Cube polynomial-degree coefficient checks | 2167951 |
| Independently verified original-count witness columns | 1808 |
| Explicit sample masks replayed | 94184 |
| Independently replayed nonempty cube subfamilies | 65809 |

IncidenceCompression.lean submits the generic subset-moment counting identity, finite folded middle identities, binary cardinality and uniform-surjective-compression cardinality theorem, plus the sample-size and cube-rank arithmetic. These declarations are distinct from the geometric descent, classical Bier basis use, recursive interpolation proof and finite cube rank certificates, which remain mathematical proofs with exact independent JS verification rather than full Lean formalization. Initial CI at 569f10b45d57d7c7a285392e4f3433dbaea5d51a passed exact replay and seven declarations but failed to parse the closing brace of the uniformPullback equivalence and numeral field notation in sampleArithmetic; the repair closes the equivalence and parenthesizes numeral receivers. Its status must be checked separately. No custom axioms or native_decide are used.

The parent 16 final head CI run 49203048107 passed both jobs with nine axiom reports, one axiom-free and the others only propext, Classical.choice, Quot.sound. Study 15 already recorded successful upstream builds under both exact pins. The parent tree contains no AGENTS.md. No upstream source is changed and no local Lean build is claimed. The graph-leg/cover semantic specification, full tensor-lab regression suite, and geometric formalization remain outstanding. The count compression uses the classical arbitrary-field inclusion-basis theorem as an explicit dependency, and the cube rank equality is certified only for the specified 20-site, six-set cubes.

## 7. Continuation: SHTUKA-TENSOR-18

1. Qualify the 17 Lean statements, then formalize the slice restriction lemma and constructive sample recursion. Establish the exact compression as a theorem on actual count-map matrices, rather than leaving its link to uniform linear compression implicit.
2. Determine the global joint count-map rank (the current 94184 retained variables are an upper bound). Use the simultaneous inclusion moment factorization, dual Bier bases and the six independent slices. Identify further redundant directions, especially at the weight-eight and folded-middle slices, with exact rank certificates or negative results. Try a block-code weight enumerator or other structured counting algorithm on the resulting effective space. Do not imply polynomial-time counting from the compression.
3. Investigate additional higher-incidence dependencies for irregular label families and whether fifth or sixth Bonferroni moments can be computed without enormous orbit enumeration. The affine-only rule has been explicitly disproved beyond four labels.
4. Return separately to the graph-leg/cover comparison and geometric Lean semantics. Audit and consolidate the manuscript, preserving the prior exact costs, ordinary and supersingular dimension laws, counterexample and sharp count interval. Commit proofs and reproducibility receipts and verify remote replay. CPU only.
