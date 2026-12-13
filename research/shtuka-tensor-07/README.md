# SHTUKA-TENSOR-07 — exact weighted complement regularization on the projective line

Date 2026-12-14 (Asia/Manila). Parent: SHTUKA-TENSOR-06, 039ee9a3829f3170db3e75e2aecc320984fa8b2a. Classical Drinfeld shtuka upstream remains pinned at a553d7b2a2df63d07e7cf7203872f8a6d760c01f. Status: mathematical proofs below; exact finite pilot PASS; Lean kernel qualification BLOCKED. This resolves the arbitrary-product uv=c regime of 06 over rational function fields of characteristic two, including cases where its previous valuation bound is zero. No claim of priority, or about absolute shtukas or ordinary tensor rank.

## 1. Problem and theorem

Let k be a finite field of characteristic two, K=k(t), and let u,v in K be distinct and nonzero. Put w=u+v and c=uv. As in 06, set

    Z=[[1,1],[u,v]], J=[[0,1],[1,0]],
    Z_N=Z^(tensor N), J_N=J^(tensor N).

Define B_N to be the least projective coordinate height h(L) of an invertible matrix satisfying

    L Z_N=Z_N J_N D

for some invertible diagonal D over K. All matrices act in fixed coordinate bases. Height is -sum over places nu of deg(nu) times the minimum entry valuation, including infinity. It is invariant under rational scalar rescaling. The question from 06 was whether arbitrary coupled diagonal weights can lower the per-copy optimum below B_1 when uv is no longer reciprocal to w.

**Theorem.** For every N>=1,

    B_N=N B_1.

Moreover B_1 can be computed by reducing a rank-two polynomial module. There is an exact formula which accounts for whether its lowest-degree basis vector has a zero diagonal weight. The proof handles all rational weights and does not assume the finite computational degree caps.

## 2. One-copy complement space and polynomial module

Include singular weights temporarily. A one-copy complement map is equivalent to choosing two rational first-row coefficients a,b. Its exact form is

    L=[[a,b],[w*a+c*b,a]].

Indeed its weights are lambda_0=a+bu, lambda_1=a+bv. Evaluating the second row on (1,u) gives (a+bu)v, and on (1,v) gives (a+bv)u, because the characteristic is two and u^2+wu+c=v^2+wv+c=0. Conversely those two evaluations determine the second row uniquely. Invertibility is equivalent to both lambda values being nonzero.

Encode L by the triple (a,b,d), d=wa+cb. Write W for this two-dimensional K-subspace of K^3, and R=k[t]. Clear denominators in the relation and divide by the common gcd to get a primitive polynomial row

    p*a+q*b+r*d=0.

Then M=W intersect R^3 is the kernel of this row over R. The row is surjective since it is primitive. A polynomial vector mapping to 1 splits R^3 as M directsum R, so M is a free rank-two direct summand. Here p,q,r are nonzero since u,v are distinct and nonzero.

To construct a basis, put g=gcd(p,q) and choose s,t' in R with sp+t'q=g by extended Euclid. Since gcd(g,r)=1, a basis in characteristic two is

    A=(q/g,p/g,0), B=(rs,rt',g).

For the proof, the two vectors (s,t',0) and (q/g,p/g,0), together with (0,0,1), are a unimodular basis of R^3. The relation becomes g*alpha+r*gamma=0, forcing alpha=r*k and gamma=g*k. The displayed basis follows. Equivalently, its cross product is exactly the primitive relation row in characteristic two.

For any nonzero polynomial vector F use deg(F)=max of its coordinate degrees and lc(F) for its vector of leading coefficients in that common degree. Repeatedly reduce the higher-degree basis vector by a scalar multiple of a monomial times the lower-degree vector whenever their leading coefficient vectors are dependent. Since the vectors are nonzero, dependence means proportionality, so the leading term cancels. The degree strictly decreases and the basis change is unimodular. This terminates with a reduced basis F_1,F_2 with independent leading coefficient vectors and ordered degrees d_1<=d_2.

For polynomial coefficients f_1,f_2, with degree of zero understood as minus infinity,

    deg(f_1 F_1+f_2 F_2)=max_i(deg f_i+d_i)

whenever the combination is nonzero: the highest-degree terms cannot cancel by leading coefficient independence. Also d_1+d_2=max(deg p,deg q,deg r), since the cross product of the independent leading vectors is nonzero and the basis cross product agrees with the primitive row up to a nonzero constant.

For a nonzero rational coordinate vector, clear denominators then divide its polynomial coordinates by their gcd. The resulting primitive polynomial representative has height exactly its maximum coordinate degree: all finite-place minima are zero and the infinity contribution is that degree. Encoding L by a triple only removes a duplicate diagonal entry, so it preserves height.

## 3. Tensor-power reduced basis and exact all-weight condition

The K-linear isomorphism between one-copy diagonal weights and complement maps tensorizes. Hence the entire N-copy weighted-complement space, allowing arbitrary coupled weights (including zeros), is W^(tensor N). Embedding triples back into matrices duplicates entries but does not change height, even after tensor powers.

Because M is a direct summand of R^3, M^(tensor_R N) is a direct summand of R^(3^N). Extending a basis of M by a basis of its complement and tensoring the resulting ambient basis proves the saturation equality

    W^(tensor_K N) intersect R^(3^N)=M^(tensor_R N).

Thus every primitive polynomial N-copy representative has a unique expansion in the tensor products F_{i_1} tensor ... tensor F_{i_N}, with polynomial coefficients. Their leading coefficient vectors are independent: they are tensor products of two independent vectors over k. Their degrees are sums of the respective d_i. Consequently the same predictable-degree formula holds:

    deg(F)=max over nonzero coefficients f_I of
           (deg f_I + sum_{j=1}^N d_{i_j}).

In particular every nonzero representative has height at least N d_1.

If F_1 is invertible as a complement map, its Nth tensor power attains height N d_1 and has every diagonal weight nonzero. Hence B_N=N d_1.

If F_1 is singular, one of its two weights is zero, say at label e in {0,1}. In the N-copy weight at (e,...,e), every tensor-basis term containing F_1 vanishes. The basis vector F_2 has nonzero weight at e by independence and the one-copy evaluation isomorphism. Therefore the coefficient of F_2^(tensor N) must be nonzero for an invertible N-copy complement. Predictable degree now forces height at least N d_2, regardless of all other coefficients, rational weights or attempted cancellations. An invertible map of degree d_2 is F_2 if that vector has both weights nonzero. Otherwise F_1+F_2 has both weights nonzero (the two singular basis vectors must have different zero labels) and degree d_2 by independence. Its tensor powers attain the lower bound. The same argument covers tied degrees. We obtain the exact formula

    B_1 = d_1 if F_1 has both weights nonzero;
          d_2 otherwise.
    B_N = N B_1.

The least height of a merely nonzero complement-space vector, allowing zero weights, is N d_1. When d_1<d_2 and F_1 is singular, the relaxation has a strict linear gap. This is a different failure from the Smith-flattening relaxation of 03–04: the algebraic coefficient space is correct, but the invertibility condition has been dropped. No enumeration of the 2^N weights is required for the exact optimum; the rank-two reduction is sufficient.

## 4. Explicit regimes outside the reciprocal case of 06

### 4.1 A constant invertible weighted map although h(w)>0

Take u=t and v=t/(t+1). Then c=w=t^2/(t+1), so the triple (1,1,0) gives a constant invertible complement map. Both weights 1+u and 1+v are nonzero. Thus h(w)=2 but B_N=0 for all N. In particular an unweighted shear can be strictly suboptimal.

### 4.2 Monomial family with exact positive cost and arbitrarily bad relaxation

Take u=t^a, v=t^b, with integers b>=2a and a>=1. Then

    B_N=N(b-a),
    d_1=min(2a,b-a), d_2=a+b-d_1.

Proof: for a polynomial first row (A,B), the third coordinate is

    C=t^a A+t^b(A+t^a B).

If the degree of the triple is h<b-a, then deg(t^a A)<b. Unless A+t^a B=0, the other term has degree at least b, so cannot cancel and yield deg(C)<=h. Therefore all triples below b-a are singular at u. A nonzero such triple has degree at least 2a, since it is a polynomial multiple of (t^a,1,t^(2a)). Conversely the triple

    (t^(b-a)+1, t^(b-2a), t^a)

has degree b-a, is primitive, and both weights are nonzero: the u-weight is 1 and the v-weight is t^(b-a)+1+t^(2b-2a). The minimum degree of a nonzero triple is therefore min(2a,b-a), and the degree sum is a+b because the primitive relation row is (t^a+t^b,t^(a+b),1). Apply section 3 for the all-N optimum.

Here h(w)=b and the pole-degree quantity H_c of 06 (poles of c outside poles of w) is zero. Its general lower bound gives zero, while the exact answer is positive. If b>3a, the minimal nonzero complement is singular and the relaxed N-copy height is 2aN. The true invertible cost is (b-a)N. With fixed a and increasing b, the ratio (b-a)/(2a) and the additive per-copy gap b-3a are unbounded.

| u | v | h(w) | nonzero relaxed cost / N | invertible cost / N |
|---|---|---:|---:|---:|
| t | t/(t+1) | 2 | 0 | 0 |
| t | t^2 | 2 | 1 | 1 |
| t | t^3 | 3 | 2 | 2 |
| t | t^4 | 4 | 2 | 3 |
| t | t^7 | 7 | 2 | 6 |
| t | t^12 | 12 | 2 | 11 |

## 5. A multi-site height corollary

The Gram argument of 06 uses only Z^T J Z=wJ (true for all distinct u,v in characteristic two), and the complement optimum B_N. It therefore transfers to the new exact rational-field formula.

For ell>=3, consider an ell-site rank-two diagonal orbit tensor whose source site bases are all Z and whose target site bases are Z at ell-k sites and ZJ at k sites. Group N copies at corresponding sites. The global height cost obeys

    min(k,ell-k) N B_1 <= G_N <= min(k,ell-k) N h(w).

To prove it, every full-mode-rank exact witness has a common permutation of the 2^N labels (use the diagonal rank-one lines argument of 06). Pair any source-identical sites whose target orientations differ. Their two factor maps combine by J_N L_i^T J_N L_j into a weighted complement, so their summed heights are at least B_N. A disjoint pairing of the minority orientation with the majority yields the stated lower bound. For the upper bound, use a single optimal one-copy weighted complement L (weight vector lambda), tensor it N times, and choose identity or bit-complement common permutation so that the minority sites require complements. There is a caveat: their term weights must multiply to one, and inverse weights can have different optimal height. Thus this argument gives the lower bound unconditionally, and the simple unweighted shear construction gives the upper bound min(k,ell-k) N h(w). Equality with the lower bound is proved **only** when an optimal complement is unweighted up to a common scalar (e.g. the reciprocal case of 06) or when the chosen complement weights on the minority sites can be cancelled without additional height. We do not claim exact equality in the general weighted case. This distinction prevents silently dropping the multi-site term-product constraints. The local signed aggregate cost for this family is not computed here.

## 6. Beyond the rational curve: a bundle formulation and a precise open gate

On a smooth projective geometrically integral curve X over a finite field, with function field K, take the saturated rank-two subbundle E of O_X^3 with generic fiber W. Locally it is a direct summand because the quotient is torsion-free over a DVR. Its tensor powers are saturated in the ambient trivial bundles by the same local splitting argument. A rational line in W^(tensor N) defines a saturated line subbundle of E^(tensor N); the negative of its degree is the coordinate height. This follows by normalizing a rational generator by its local minimum coordinate valuation, which gives the local generator of the saturated line.

The polynomial reduced-basis proof is the rational-curve version of splitting E into line bundles. On other curves, determining the highest-degree line that avoids all evaluation hyperplanes requires controlling both tensor-power bundle slopes and nonvanishing at every binary label. A slope calculation for the highest-degree line without the nonvanishing condition can be as misleading as the singular monomial example above. The elliptic reciprocal family of 06 has its own all-N proof, but no theorem for all u,v on arbitrary curves has been established here.

One conditional extension: if E=L_1 directsum L_2 with deg L_i=-d_i, d_1<=d_2, and the generic line L_1 has both weights nonzero, then B_N=N d_1. Every line mapping into a direct sum of line bundles has degree at most their maximum (some projection is nonzero). If L_1 has a zero weight, the all-equal-label evaluation requires a nonzero projection to L_2^(tensor N), giving B_N>=N d_2. Equality follows if L_2 has both weights nonzero. These are direct proofs under the splitting and weight hypotheses, not assertions that every rank-two bundle on a higher-genus curve splits.

## 7. Exact computational pilot

Run node exact.mjs (Node >=18; no dependencies) and compare JSON to evidence.json. Binary polynomials and reduced rational functions use BigInt. All unordered distinct pairs among the 31 nonzero reduced rational functions with numerator and denominator degree <=2 are tested (465 pairs). The reduced-basis solver verifies the primitive cross product, degree sum, leading coefficient independence, first-row relation, primitive optimal witness and nonvanishing weights. Every one-copy optimum is independently compared to exhaustive enumeration of bounded-degree polynomial first rows.

For N-copy lower certificates a separate binary coefficient linear-algebra oracle is used. It imposes the primitive relation along each axis in the raw 3^N polynomial-coordinate space, constructs the complete nullspace at the degree immediately below the predicted optimum, and verifies every emitted nullspace basis vector against every equation. It either proves that space is zero, or identifies an evaluation label whose weight vanishes on every basis vector and hence every candidate. This is independent of reduced-basis tensorization. For the upper witness it checks all axis relations, degree and primitiveness and evaluates every weight. All 12 monomial cases have N=1,2,3 independent lower certificates (where applicable), and 16 stratified power cases cover all degree-pattern classes in the small rational domain. The constant example has direct upper checks through N=4. No claim of exhaustive search beyond the specified finite domains.

| Check | Count |
|---|---:|
| One-copy unordered pairs, independently brute-forced | 465 |
| Polynomial basis constructions (including controls) | 478 |
| Degree-reduction steps | 1,007 |
| Exhaustive first-row candidates | 17,412 |
| Raw coefficient nullspace calls | 468 |
| Raw linear equations across calls | 12,348 |
| Nullspace basis vectors independently verified | 476 |
| Empty below-optimum kernels | 416 |
| Forced-zero-weight below-optimum kernels | 52 |
| Attaining tensor coordinates checked | 2,268 |
| Nonzero attaining weights checked | 1,222 |

In the exhaustive one-copy domain, 360 pairs have B_1<h(w), 45 have B_1=0, and 30 have a strict gap between the nonzero relaxed minimum and the invertible minimum. These are exact counts for this deliberately small domain, not a prevalence estimate for arbitrary function fields.

## 8. Verification and continuation

AGENTS.md is absent from the inspected parent tree. A fresh local check found Node but no lean/lake/elan, and direct git ls-remote failed with "Could not resolve host: github.com". The new exact script ran in V8. The previous experimental submission had a BigInt/boolean operator-precedence error in a redundant Bezout assertion; it was removed before the passing commit. The pinned upstream builds and complete repository regression suite remain unrun. The mathematical proofs are on paper. A small conditional Lean candidate accompanies this report; it is uncompiled and does not establish the polynomial module theorem. The branch is stacked on 06 in the authorized tensor-lab repository; upstream is unchanged.

Next study, SHTUKA-TENSOR-08:
1. Formalize the primitive kernel basis and predictable-degree proof, including saturation under tensor product and the all-equal evaluation lemma. Compile the 06 valuation/Gram proof and these steps on the pinned Lean project. Audit axioms for every new declaration. The conditional candidate is a starting point, not a substitute. Run the two upstream pinned recipes from 01 separately.
2. Solve or bound the higher-genus nonsplit-bundle problem in section 6, with an explicit nonvanishing constraint. Seek an example with strict subadditivity B_N<N B_1 or prove equality under stated hypotheses. Use finite function-field and Riemann-Roch computations and report negative cases.
3. Improve the multi-site lower bound by tracking weight-product cancellation, including different source orientations. Keep local feasibility and global exact height separate. Preserve both attaining witnesses and infeasibility certificates.
4. Push a separate research branch, verify remote head, exact replay and kernel status, and open a draft PR if useful.

References: parent studies 01–06, elementary Euclidean algorithm, free modules over a PID, projective coordinate height on the rational function field and tensor-product linear algebra. No theorem from the OpenAI arithmetic tensor release is assumed. Classical upstream https://github.com/wwwourstudio/Drinfeld-Shtuka/tree/a553d7b2a2df63d07e7cf7203872f8a6d760c01f.
