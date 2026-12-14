# SHTUKA-TENSOR-20: doubled conditional dual distance and complete fixed-core shortening

Parent: SHTUKA-TENSOR-19 at 4eb86d41101663ee1e6283a1497d09cfadfd046b. Scope: N=20, O twist, ordinary elliptic weighted-complement example E/F2: y^2+xy=x^3+1, u=x,v=y. We use the section and relation model from 15, the four-intersection census from 16, the arbitrary-field slice degree-filtration basis from 17, and the dual-code descriptions from 18–19. The new distance bound uses exact finite inequalities on six-entry degree profiles and an analytic equality obstruction. The fixed-core shortening classification is a separate proof with direct finite rank crosschecks. No priority or ordinary tensor-rank claim.

## 1. Results

Let D6,D8 be the nested binary dual codes of the conditional degree-six high-moment fibers of 19, on M=38760 six-subsets of a 20-site universe. We prove

    32 <= d_min(D8) <= d_min(D6) <= 84.

In particular the earlier lower bound 16 is doubled. The upper bound 84 is the explicit common word from 19; the exact distances remain open. Uniform conditional high-bit pairs are now proved 31-wise independent, even after the entire lower moment image is fixed.

The independent-thinning reduction of 19 improves to

    |f - tilde f| <= 256 S4 / binom(66,4)
                 = 24073612255628974080/446104072556879635862648405360640
                 < 5.397e-14,

where f is the actual full-weight fraction, tilde f replaces the two high-code fibers by independent pairs while keeping the lower distribution unchanged, and S4 is the certified fourth intersection sum of 16. This is approximately a 17-fold improvement over the earlier error guarantee. The approximation is exact at candidate sets of size <=31. We have not evaluated the outer lower-image expectation, so the previous numeric enclosure of f from 16 is unchanged.

We also classify the shortened dual spaces on all fixed-core stars (all six-subsets containing a specified r-subset U). The result is invariant under permutations of sites:

| Core size r | Labels | Degree-five slice code shortening dimension | D6 shortening | D8 shortening |
|---:|---:|---:|---:|---:|
| 0 | 38760 | 15504 | 12427 | 12597 |
| 1 | 11628 | 3876 | 799 | 969 |
| 2 | 3060 | 816 | 1 | 153 |
| 3 | 680 | 136 | 0 | 17 |
| 4 | 120 | 16 | 0 | 1 |
| 5 | 15 | 1 | 0 | 0 |
| 6 | 1 | 0 | 0 | 0 |

On the 680-label three-core star, the D8 shortening is precisely the affine-function code on triples of the other 17 sites, with dimension 17. D6 shortens to zero. Its nonzero minimum weight is 120, attained by any further fixed-site star. Every subset of at most 119 labels of such a star has fully uniform independent high-bit pairs. On the entire star an exact character sum reduces to just 34 grouped terms; arbitrary subfamilies have a 17-variable shortening solver. These are conditional code statements; we do not assume all labels in a specified star can simultaneously pass the lower candidate test.

## 2. A local matching inequality on the six-subset slice

Write P5 for the space of binary functions on the six-subsets of [20] obtained by restricting squarefree polynomials of degree at most five. For f in P5 and any fixed support label B, form a Boolean six-cube of six-subsets by pairing each element of B with a distinct element of its 14-element complement and independently choosing one site from every pair. Such a cube always contains B. The parity sum of f on the cube is zero because its restricted degree is at most five. Therefore there is another support label on every cube.

Choose the injection from B into its complement uniformly. For a label B' differing from B by t replacements, its appearance probability is

    1 / binom(14,t),   1<=t<=6.

Indeed the t removed elements must map bijectively to the t added elements, with the other injection choices arbitrary. This is at most 1/14, with equality only for t=1. The expected number of other support labels on the random cube is at least one, proving wt(f)>=15. If wt(f)=15, every other support label is a one-replacement neighbor and every injection contains exactly one such marked edge. Any two marked edges with distinct inside and outside endpoints could coexist in an injection, impossible. Thus all 14 marked edges share an endpoint. A complement endpoint has at most six incident edges, so they share one site of B. The support is exactly the 15-label five-core star obtained by removing that site from B. Conversely its containment indicator lies in P5 and has weight 15. This is the minimum-weight characterization of 19, repeated here to make the new proof self-contained.

Now let w=wt(f). A marked edge is a one-replacement support neighbor of B: row i (a site in B) and column j (a site outside B) mean B-i+j is in the support. Let d_0>=...>=d_5 be the six row degrees in decreasing order, and e=sum d_i. There are exactly e support neighbors at distance one. The number of other support labels at distance at least two is w-1-e. Each such label appears on a random cube with probability at most 1/91, because binom(14,t)>=binom(14,2)=91 for 2<=t<=6.

Let Z be the event that the chosen injection uses no marked edge. Select the images in row order. Given an allowed partial injection of i rows, at least max(0,14-i-d_i) of the 14-i unused columns are unmarked in row i. Multiplication of these conditional lower bounds gives

    Pr(Z) >= prod_(i=0)^5 max(0,14-i-d_i) / D,
    D=(14)_6=2162160.

If Z occurs, the parity condition forces some farther support label on the cube. Therefore

    91 * prod_(i=0)^5 max(0,14-i-d_i)
      <= (w-1-e) D.                                      (1)

This integer inequality is necessary for every nonzero f in P5, at every chosen support label. We will use two complete finite degree-profile inequalities, not a heuristic about random sparse supports.

## 3. Finite degree profiles and the nonstar gap

Let S_T be the containment indicator of a five-set T. If f is nonzero and is not a five-star indicator, then f+S_T is nonzero, so its weight is >=15. Consequently

    |supp(f) intersect supp(S_T)| <= floor(w/2).

For the five-set B-i, the left side equals 1+d_i, since B itself is in the support. Suppose w<=25. The row degrees are therefore at most 11, and e<=24. On every decreasing six-entry profile with those bounds, the following strict inequality holds:

    91 prod_i max(0,14-i-d_i) > (24-e)D.                  (2)

The complete finite check has 2502 profiles. Its minimum integer gap is 2162160, attained at [11,11,0,0,0,0]. The generator enumerates descending sequences recursively, pruning by the remaining sum; the independent replay enumerates nondecreasing sequences and reverses them, checking the total budget only at the leaf. Each uses exact integer arithmetic. The Lean candidate additionally submits the exhaustive list test, a generic completeness lemma for the recursive profile enumeration, and the consequence for an arbitrary descending list of six natural numbers. This is a finite proof of (2), independent of the choice of support label.

Since w-1<=24, (2) contradicts (1). We have proved the gap

    f in P5, f nonzero, f not a five-star indicator
      => wt(f)>=26.                                      (3)

No classification at weights 26 and above is asserted.

## 4. Distance of D6 and D8

The exact descriptions from 19 use the standard-subset basis on the six-slice. Let V_j be the coordinate space of standard j-subsets (in increasing 1-based order, their ith element is >=2i). Write H5=ker d5=im d6 for the degree-five boundary space of the standard complex, as in 19. Then

    D8 = V_0 directsum ... directsum V_4 directsum H5,
    D6 = V_0 directsum V_1 directsum V_2 directsum R' directsum H5,

where R' is the kernel of the 170 pair-lift functionals on V_3 directsum V_4, of dimension 4485. Indeed R' annihilates these independent pair lifts by 18–19 and its codimension is 4655-4485=170. The descriptions are invariant under site permutations because the original moment-map definitions are incidence maps.

All words in D8 have even weight. A degree-j containment indicator has support size binom(20-j,6-j), even for j=0,...,4 and odd (15) for j=5. Every boundary generator of H5 has six degree-five coordinates, so has even total parity. Thus the span is even. D8 contains no five-star indicator, as a standard five-set unit vector does not lie in ker d5; permutation invariance extends this to every five-set. D8 also contains no sum of two distinct five-star indicators. To prove this, permute the union of their two five-sets into the last ten sites; both sets then satisfy the standard-subset condition. In actual Bier coordinates their top-degree vector is the sum of two distinct units in V_5. Its boundary is nonzero because the distinct five-sets have different four-face sets. It cannot lie in H5. This also covers D6 by nesting.

For a nonzero f in D8, the word f+S_T is neither zero nor a single five-star, by the preceding exclusions. Hence (3) gives

    w+15-2|supp(f) intersect supp(S_T)| >=26.

If B is a support label, apply this to each T=B-i. Because w is even, this implies

    d_i <= w/2-7.

Suppose w<=30. By (3), w>=26, and the row degrees are at most 8 with e<=29. The complete second finite profile check gives

    91 prod_i max(0,14-i-d_i) >= (29-e)D,                 (4)

with equality **only** at (8,8,8,0,0,0). This check has 2266 profiles and is reproduced independently as above. Equations (1) and (4) imply equality throughout, w=30, e=24, and that unique degree profile. There are five farther support labels.

We now rule out that equality analytically. Equality implies

    Pr(Z) = sum_(far B') Pr(B' appears) = 5/91.

Each far label must have distance two, since any larger distance would reduce the upper bound strictly. Moreover Z is contained in the union of their appearance events by the parity condition. Equality of the union-bound chain forces every farther appearance event to be contained in Z (and their intersections to have probability zero). These are finite uniform events: inclusion holds for every injection, not just almost surely up to some nonempty null set.

Take one of the five farther labels, obtained by removing a two-set I from B and adding a two-set J from the complement. Every injection mapping I bijectively to J must be unmarked. If a marked edge i->j had i outside I and j outside J, extend this edge and any bijection I->J to an injection on all six rows; there are more than enough unused columns. This would be a farther appearance outside Z. Therefore for each row outside I all its marked neighbors must lie in J, so it has degree at most two. Every row of degree >2 must lie in I. The equality profile has three such rows, whereas |I|=2. Contradiction.

Thus there are no nonzero words of weight <=30 in D8. Since every word has even weight, its minimum distance is at least 32; the same applies to D6. The explicit weight-84 degree-five boundary word of 19 lies in both. This proves the distance interval in section 1. The proof excludes low-weight words by local incidence constraints and a complete finite list of numerical possibilities, rather than enumerating codewords in the 12k-dimensional dual spaces.

## 5. All fixed-core shortenings

For U of size r define Q_U={B: |B|=6, U subset B}, and for a code D write D[Q_U] for its words supported in Q_U, represented by their restriction to Q_U. Choose U to consist of the last r sites using permutation invariance.

### 5.1 Degree-filtration shortening

We use the degree transfer lemma of 17: for a polynomial g of degree <=d on n variables that vanishes on the k-slice, its restriction to the (k-1)-slice has degree <=d-1, when d<=min(k,n-k). This follows by expanding the homogeneous degree-d coefficient vector in the standard-subset basis on the d-slice and applying the inclusion raising map. On any slice supporting that degree, the top standard coefficients carry scalar binom(k-d,0)=1, so vanishing kills the same top coefficients on the neighboring slice. For k=d the lower slice has degree at most d-1 automatically.

Suppose f in P5 is supported on Q_U. Choose i in U and write its polynomial representative as g+x_i h, with g of degree <=d and h of degree <=d-1, initially d=5. On the k-slice with site i omitted, g vanishes. On the (k-1)-slice with site i present, g+h has degree <=d-1 by transfer. Hence on the original slice f equals x_i times a function of degree <=d-1 on the remaining coordinates. Repeat for every member of U. All degree-transfer parameters are valid here: after fixing j<5 core sites, the omitted-site universe has size 19-j, slice size 6-j and degree 5-j; both slice bounds hold. Consequently for r<=5

    P5[Q_U] = x_U P_(5-r)(20-r,6-r),

where P_d(n,k) is the degree-at-most-d restriction space on the indicated slice. The equality is of functions extended by zero outside Q_U; the reverse inclusion follows from multiplication by the core monomial. For r=6 a singleton support is impossible by the minimum-weight theorem. The standard-subset basis on the residual slice has size binom(20-r,5-r), giving the P5 column of the table.

The corresponding standard basis functions on the original slice are indexed by U union T, where T is standard on the first 20-r sites. These unions are standard because the core occupies the largest positions and total size <=5. In particular the degree-five part consists of actual independent standard units containing U.

### 5.2 D8

Membership in D8 requires the degree-five coefficient vector to have zero d5 boundary. Fix any u in U (r>=1). In the boundary of a five-set containing U, the face deleting u is unique to that five-set among all five-sets containing U. No face deleting a different site can equal it because those faces still contain u. Thus the coefficient of each five-set must vanish. There is no constraint on lower degrees in D8. We obtain for 1<=r<=4

    D8[Q_U] = x_U P_(4-r)(20-r,6-r),
    dim D8[Q_U] = binom(20-r,4-r).

For r=5 the only P5 direction is the excluded degree-five star, so the shortening is zero; r=6 is also zero. This extends the four-core shortening of 19.

### 5.3 D6

There is the additional constraint from the pair lifts on the degree-three/four residual. For every standard pair P,

    sum_(T superset P, |T| in {3,4}) coeff_T = 0.          (5)

These constraints characterize R', because all 170 lifts are independent and annihilate it. The top-five coefficients have already vanished on any nonempty core.

For r>=3 the remaining coefficients, if any, are on core sets of size three or four. If r=3, pair constraints consisting of one outside site and one core site force each possible degree-four extension coefficient to vanish. A pair inside the core then forces the degree-three core coefficient to vanish. At r=4 the degree-four core coefficient is forced zero by a core pair. At r>=5 even D8 is zero. Thus D6[Q_U]=0 for r>=3.

For r=2, the degree-two core coefficient is unrestricted. Every degree-four coefficient corresponds to a core plus standard outside pair, and applying (5) to that outside pair forces it to vanish. Each degree-three extension is then forced zero by the pair of its outside site with a core site. Only the degree-two star remains, giving dimension one.

For r=1 write U={20}. The degree-one and degree-two coefficients are free, with dimensions 1 and 18 on the remaining 19-site standard-subset basis. Write a_P for the degree-three coefficients (the core plus outside standard pair P), and b_T for the degree-four coefficients (the core plus outside standard triple T). For a pair outside U, (5) gives

    a_P = sum_(T superset P) b_T.

Thus a is the ordinary mod-two boundary of b on the standard complex. For a pair {20,i}, (5) requires the sum of a_P and b_T containing i to be zero. The a part cancels, since each incident triple has two pair faces containing i. The condition becomes sum_(T containing i) b_T=0. The vertex-incidence map from standard triples on 19 sites to the 18 coordinates indexed by sites 2,...,19 has rank 18: the even vectors are generated by differences of two triples sharing sufficiently large two other sites, and any one triple has odd parity. More explicitly for any i,j>=2 choose two distinct sites in 15,...,19 avoiding i,j. Appending either i or j gives a standard triple, so their incidence difference is the desired pair vector. There are binom(19,3)-binom(19,2)=798 standard triples. This leaves 798-18 independent b coordinates; a is then determined. Therefore

    dim D6[Q_{one site}] = 1+18+(798-18)=799.

This completes the shortening table with no assumption of generic position.

### 5.4 Independent finite checks

The exact program constructs every standard-basis column of P5[Q_U] for r=1,...,5. It explicitly constructs its degree-five boundary in the full standard quad space and the 170 pair-constraint values on the residual levels. Gaussian elimination verifies the ranks of both maps, their stacked rank, the unique core-deleting faces, and the rank-18 vertex incidence. The pair-constraint rank is also recomputed with reversed coordinate order and opposite pivot choice. The combined rank proof above is analytic; these are finite crosschecks of the basis/constraint implementation.

## 6. Exact 680-label three-star character sums

Take a three-core U. Let the remaining 17 sites be numbered 1,...,17. By section 5, D6[Q_U]=0 and D8[Q_U] is all functions on triples T of the form

    b_(c,J)(T)=c+|J intersect T| mod 2,
    c in F2, J subset {2,...,17}.

We set the coefficient of site 1 to zero, since adding one to all site coefficients changes the triple value by one and can be absorbed into c. This representation is unique (equivalently the degree-one standard-set basis on the triple slice). Let y0 be the normalized second high-code offset on Q_U, using the target normalization of 19. Its syndrome on this dual basis consists of

    sigma=sum_T y0(T) mod 2,
    tau_i=sum_(T containing i) y0(T) mod 2, 2<=i<=17.

All 17 syndrome coordinates are independent as linear functionals on the offset. Set h=wt(tau). The sign of b's character on y0 is (-1)^(c*sigma+sum_(i in J) tau_i). For q=|J|, its weight at c=0 is

    w_q = q binom(17-q,2)+binom(q,3),

by counting triples with odd intersection with J. At c=1 the weight is 680-w_q. The minimum positive weight across these values is 120; the exact table is

| q | w_q | 680-w_q |
|---:|---:|---:|
| 0 | 0 | 680 |
| 1 | 120 | 560 |
| 2 | 210 | 470 |
| 3 | 274 | 406 |
| 4 | 316 | 364 |
| 5 | 340 | 340 |
| 6 | 350 | 330 |
| 7 | 350 | 330 |
| 8 | 344 | 336 |
| 9 | 336 | 344 |
| 10 | 330 | 350 |
| 11 | 330 | 350 |
| 12 | 340 | 340 |
| 13 | 364 | 316 |
| 14 | 406 | 274 |
| 15 | 470 | 210 |
| 16 | 560 | 120 |

For a given q the signed sum over J is the binary Krawtchouk coefficient

    K_q(h)=sum_j (-1)^j binom(h,j)binom(16-h,q-j),
    sum_q K_q(h) z^q=(1-z)^h (1+z)^(16-h).

The one-site Fourier formula of 19 therefore gives the exact full-star conditional avoidance probability

    P_(sigma,h) = 4^-680 sum_(c=0)^1 sum_(q=0)^16
           (-1)^(w_(q,c)+c*sigma) K_q(h) 3^(680-w_(q,c)),

where w_(q,0)=w_q and w_(q,1)=680-w_q. This formula has 34 terms rather than 2^17 dual words. It applies to all 34 possible syndrome weight/parity classes; their exact integer numerators over 2^1360 are included in evidence.json. The relative difference from (3/4)^680 is bounded by (2^17-1)*3^-120, since every nontrivial dual word has weight >=120. We do not use this local relative error as a global probability estimate.

For any Q subset of Q_U, shortening further simply requires b_(c,J)(T)=0 at all triples T outside Q. This is a binary linear system in 17 unknowns. D6[Q] remains zero. Given its nullspace basis, the exact inner character sum enumerates the at most 2^17 dual words; offsets are handled by their dot products with those words. In particular all Q of size <=119 have zero shortening, so the exact conditional success probability on them is (3/4)^|Q|.

The script star3_count.mjs implements this 17-variable linear solver and exact character numerator calculation, with a declared cap of 17 dual dimensions. It independently enumerates all 2^17 affine coefficient assignments to verify each of the following nullspace dimensions. For the smaller shortened dimensions it also evaluates exact numerators for two representative offsets; the full star's exact numerator uses the grouped formula above.

| Test family within the three-core star | Labels | D6 shortened dimension | D8 shortened dimension |
|---|---:|---:|---:|
| empty | 0 | 0 | 0 |
| one | 1 | 0 | 0 |
| four-star | 120 | 0 | 1 |
| four-star missing one | 119 | 0 | 0 |
| two four-star union | 225 | 0 | 2 |
| parity cut | 210 | 0 | 1 |
| five-star | 15 | 0 | 0 |
| full minus one | 679 | 0 | 16 |
| full | 680 | 0 | 17 |

No claim is made that these entire families are reachable as the candidate set of the lower moment constraints. They are exact high-code shortening/count routines whenever such subsets are tested.

## 7. Stronger global thinning bound

The actual lower-map image and conditional high-code dimensions remain those of 19: 41312 lower dimensions (41307 in the exceptional diagonal fiber), and 26333+26163 independent high dimensions. The dual minimum-distance lower bound 32 means that on any set of <=31 distinct labels the shortened duals vanish. Hence conditional high pairs project to independent uniform bits after the lower output is fixed. Let K be the number of candidate labels, set to zero on lower diagonal fibers other than the designated nonzero relation diagonal.

On K<=31 candidates independent thinning is exact. For K>=32, both the actual conditional union probability and the independent model have the same intersection moments through order 31 (each q-fold intersection probability is 4^-q). Their common order-30 and order-31 Bonferroni interval has width binom(K,31)/4^31. Thus the conditional absolute error is at most min(1,binom(K,31)/4^31).

Divide this bound by binom(K,4). Before the numerator saturates, the ratio increases: use

    binom(K,31)binom(31,4)=binom(K,4)binom(K-4,27).

After saturation, 1/binom(K,4) decreases. The first saturation occurs at K=66 because

    binom(65,31)=3397378086595889760
    4^31=4611686018427387904
    binom(66,31)=6406484391866534976.

Exact rational comparison of the two adjacent values at 65 and 66 gives the maximum at 66. The complete range 32<=K<=38760 is also checked by exact integers. Consequently the conditional error is <=binom(K,4)/720720 at every K.

As in 19, the exact fourth intersection moment satisfies E binom(K,4)=256 S4 under uniform lower values: every set of four candidates has joint bad probability 4^-4 in the conditional high fiber. Summing over all unordered four-label families proves the identity. Taking the expectation yields the bound in section 1.

The fourth moment also gives the conditional tail bound in the relation diagonal fiber

    Pr[K>=32 | delta*] <= 32*256*S4 / binom(32,4)
                      = 770355592180127170560/22258161906351137342686253547520
                      < 3.462e-11.

The earlier bound for K>=16 was <6.84e-10. Thus the regime where the high-bit independence formula cannot be applied directly is proved rarer. These are rigorous approximation and tail guarantees. The exact lower expectation E[(3/4)^K] is still an unsolved structured counting task.

## 8. Reproduction and qualification

Run Node >=18 with no dependencies:

    node exact.mjs > /tmp/shtuka20.json
    cmp /tmp/shtuka20.json evidence.json
    node replay.mjs > /tmp/shtuka20-replay.json
    cmp /tmp/shtuka20-replay.json replay-evidence.json
    node star3_count.mjs > /tmp/shtuka20-star.json
    cmp /tmp/shtuka20-star.json star3-count-evidence.json

The independent receipt replay enumerates the complete matching profiles in opposite order, verifies star dimensions from the formulas, regenerates the Krawtchouk signs by multiplying (1-z) and (1+z) factors, checks all 34 numerators and the exact thinning threshold. The exact generator independently checks the star constraint matrices, the 680-label affine code basis rank, the weight table via actual triple sets, and all signed subset counts by exhaustive 16-bit enumeration. The local shortening solver checks all nine sample shortening cases by exhaustive enumeration of its 17 coefficient bits. The generator's redundant branch in a relative error check was simplified; the exact receipt remains unchanged.

| Verification | Count |
|---|---:|
| Complete matching-degree profiles | 4768 |
| Standard-core constraint columns independently eliminated | 4845 |
| Unique core-deleting top faces checked | 3705 |
| Direct triple-weight evaluations | 11560 |
| Signed subset checks for Krawtchouk coefficients | 1114112 |
| Exact syndrome probabilities independently replayed | 34 |
| Local shortening coefficient tests | 1179648 |
| Local shortening exact numerator tests | 14 |

DistanceBounds.lean submits the recursive finite matching-profile enumeration and completeness lemma, exact two inequalities and their arbitrary-list consequences, the unique equality heavy-row profile, star parity and dimension arithmetic, and the refined error threshold/rounding. The analytic proof that a low-weight codeword must obey (1), the equality obstruction, the standard-set shortening proof and geometric correspondence remain on paper with independent computational crosschecks. The finite list proof is not by itself a kernel-qualified proof of the whole code distance theorem. Initial run 49221431449 passed exact replay and twelve of thirteen DistanceBounds declarations, including both complete profile enumerations and their arbitrary-list consequences. The onlyDualProfile conclusion failed because norm_num after substitution obscured the shared product expression for omega. The repair retains that expression and supplies the explicit row-sum equality 24. The failed elaboration does not qualify; the repaired run must be checked separately.

The final 19 Lean run 49216027285 passed exact replay and nine of ten declarations; the remaining dual-surjectivity declaration failed with maximum recursion depth in synthesis of the bottom submodule instance during simp. The pinned Mathlib Submodule.mem_bot theorem takes its ring argument explicitly. In this new branch ConditionalCodesRepaired.lean preserves the parent source with that explicit argument repair, and CI qualifies both files separately. The parent research branch is unchanged, and its failed log remains the record for that head. Read the new CI outcome before claiming qualification. No native_decide or custom axioms are used.

The parent 18 final qualification and both original pinned upstream builds were successful. The inspected 19 parent tree contains no AGENTS.md. The local environment has Node v22.16.0 and git but no lean/lake/elan on PATH; compilation uses isolated pinned CI. The graph-leg/cover specification and full geometric formalization remain unresolved; repository-wide regression is unrun. CPU only. We have chosen to pursue the stronger distance gap and complete fixed-core classification rather than attempting infeasible global enumeration or asserting exact minimum distances.

## 9. Continuation SHTUKA-TENSOR-21

1. Check and repair the two Lean qualification layers. Formalize the injection cube support-count argument, the greedy no-marked-edge inequality, equality obstruction and all-core shortening transfer proof. Connect them to the explicit dual spaces rather than relying on the finite arithmetic certificates alone.
2. Narrow the distance interval [32,84]. Study low-support words using the new nonstar gap, intersections with star spans, transposition derivatives and higher matching parity identities. Compute candidate weight enumerators on structured families, preserving negative results; do not infer exact distance from a finite search over selected generators.
3. Use the exact star-three shortening solver and complete core table to study which candidate patterns are reachable under the lower moment constraints. Develop a concrete lower-image lifting and global factorial-moment computation; seek a rigorous improvement of the numerical interval for the actual full-weight fraction, which is unchanged in this study.
4. Consolidate the manuscript and the upstream semantic comparison audit, separate classical slice-basis inputs from the new weighted-height consequences, commit reproducibility receipts, verify remote head and tests. CPU only.
