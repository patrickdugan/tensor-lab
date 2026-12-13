# SHTUKA-TENSOR-12: rational Picard torsion and ordinary elliptic descent

Parent: SHTUKA-TENSOR-11, 9bd3a24dcda05c847606dfb0136248fabfa6ff49.
Classical Drinfeld shtuka upstream remains pinned at a553d7b2a2df63d07e7cf7203872f8a6d760c01f.
Scope: exact weighted complement maps over function fields of characteristic two, with fixed coordinate lattices and projective coordinate height. All geometric statements below are mathematical arguments with explicit exact certificates. The symbolic ring identities and finite coefficient certificates have a separate Lean qualification gate. No claim about ordinary tensor rank, absolute shtukas or novelty priority.

## 1. Results

We change the curve from the supersingular example of 08–11 to the ordinary elliptic curve

    E/F2: y^2+xy=x^3+1.

There are two examples.

**A. Split kernel and all rational Picard twists.** Take u=x, v=(x+y)/(x+1). Its saturated plane kernel S has degree -4 and splits over F2 into two degree-minus-two lines whose difference in Pic^0 has exact order four. The second absolute Frobenius pullback splits into two copies of O(-8O). At integral slope h=2N, all four rational degree-h divisor classes satisfy the fourth-power Picard condition, but actual descent dimensions depend on a residue modulo four.

Let Q=(1,0), P=(0,1)=2Q, R=(1,1)=3Q, with O the point at infinity. Label a degree-2N class by t in Z/4, the class of D-2NO=tQ. Then

    dim H^0(E,S^(tensor N)(D)) =
      sum over 0<=j<=N, j+2N=t mod 4 of binom(N,j).

Every nonzero section space in this formula contains a full-weight vector. Hence the exact weighted complement cost is beta_N=2N for all N. At h<2N every section space is zero; at h>2N every class has dimension 2^N(h-2N) and has a full-weight section. This example exhibits an actual nonbijective Picard descent problem in which selecting only the trivial twist can exclude an optimum.

**B. Geometrically stable kernel on the ordinary curve.** Take u=x,v=y. The saturated kernel has degree -5 and is geometrically stable. The first absolute Frobenius pullback is a nonsplit self-extension of the degree-minus-five line O(-4O-P), and the second pullback is also nonsplit. We show the self-extensions stay nonsplit under all further absolute Frobenius pullbacks. In contrast with the prior supersingular curve, the ordinary curve has a full-weight two-copy witness at the exact slope in the nontrivial rational twist:

    beta_N=ceil(5N/2) for every N>=1.

At N=2, the degree-five trivial twist has only a singular alternating line. The nontrivial twist 4O+P gives the full-weight optimum of five. This closes the all-power cost on the second curve without relying on a Frobenius-split bundle for this stable example.

## 2. Curve and height preliminaries

The projective cubic Y^2 Z+XYZ=X^3+Z^3 is smooth. On the affine chart a singular point would have x=0 from the y derivative, then y=1 from the equation, and the x derivative y+x^2 is nonzero. At infinity the sole point is O=[0:1:0], where the Z derivative is nonzero. Thus E is a smooth projective genus-one curve with rational point. The functions x,y have unique poles at O of orders 2,3. The four rational points are O,P=(0,1),Q=(1,0),R=(1,1). The elliptic involution sends (x,y) to (x,y+x), so P is nontrivial two-torsion and Q and R are inverses distinct from one another. Since the rational group has four elements, Q generates it, P=2Q and R=3Q. The nontrivial rational two-torsion also identifies the curve as ordinary.

Explicit divisors:

    div(x)=2P-2O,
    div(y+1)=P+2R-3O,
    div(y+x+1)=P+2Q-3O.

For the first, the only zero is P and the pole degree is two. For the others, substitution of y=1 or y=x+1 gives x(x+1)^2=0. At P the zero is simple: the affine local parameter is y+1 and x has order two by x(1+(y+1)+x^2)=(y+1)^2. At Q or R, x+1 is a parameter (the y derivative equals one), and the corresponding zero is double. At O the y term has pole order three. These divisors also give

    t_O=1, t_P=x^2, t_Q=(y+x+1)^2/x, t_R=(y+1)^2/x,
    div(t_T)=4T-4O.

The degree-zero rational Picard group is E(F2)=Z/4. More explicitly, any rational divisor D of degree h has D-(h-1)O of degree one and hence, by genus-one Riemann-Roch, is rationally equivalent to precisely one rational point T. Thus representatives are D_{h,T}=(h-1)O+T. Distinct degree-one rational points cannot be linearly equivalent because a nonconstant rational function with only a simple pole would make the curve rational. For h>=2 a basis of L(D_{h,O})=L(hO) is all monomials x^i and x^i y whose pole orders do not exceed h. For T≠O add f_T to the basis of L((h-1)O), where

    f_P=(y+1)/x,
    f_Q=(y+1)/(x+1),
    f_R=y/(x+1).

Each f_T has a simple pole at T and at O and no other poles. At P this follows from the local order of x; at Q and R the denominator x+1 has simple zeros at the two points and the numerator cancels exactly the undesired one. The count equals h and independence follows from the additional pole. At h=1 the basis is just [1] for each representative.

For any distinct rational functions u,v, let w=u+v and c=uv. The one-copy coefficient space W is the plane d=wa+cb, with triple (a,b,d) encoding the matrix [[a,b],[d,a]]. Its two diagonal weights in the complement equation are a+bu, a+bv. The N-copy coefficient space is W^(tensor N), obtained by requiring the plane equation along each axis of the three-coordinate tensor. All 2^N weights must be nonzero for invertibility. The saturated kernel bundle S is defined by normalizing the row (w,c,1) at every point; its tensor powers stay saturated in the trivial coordinate bundle. A nonzero coefficient vector of projective height h generates a saturated line of degree -h. Equivalently, a candidate of height at most h can be padded to a degree-h pole divisor and rescaled into one of the Riemann-Roch spaces of the four representatives. Rescaling by a nonzero rational function preserves its height and the nonvanishing conditions.

## 3. Example A: the split plane with rational four-torsion

Set u=x,v=(x+y)/(x+1), p=f_P, r=f_R. Both u and v have degree two: u has double pole at O, v has a simple pole at Q and a simple pole at O. At R the numerator of v cancels the zero of the denominator. The following rational triples satisfy the plane relation:

    L0=(p,1,p+1),
    L1=(r,1,1).

For example, w=(x^2+y)/(x+1) and c=(x^2+xy)/(x+1). Multiplying the plane identities by their denominators reduces them to

    (x^2+y)(y+1)+(x^2+xy)x=(x+1)(x+y+1),
    (x^2+y)y+(x^2+xy)(x+1)=(x+1)^2.

Both follow from the cubic relation in characteristic two. They are checked in the exact arithmetic and stated as ring identities in the Lean candidate. The two vectors are independent (their first-two-coordinate minor is p+r, nonzero since they have different finite pole locations). Each has a constant coordinate 1, so the saturated line degree is exactly minus the degree of its pole divisor. Those divisors are D0=O+P and D1=O+R, both of degree two. The weights of both triples are nonzero: if a+bu or a+bv vanished, the third coordinate would have to equal u^2 or v^2, respectively, of height four, impossible for the indicated third coordinate (height at most two).

For any two functions u,v of degree two, the common pole divisor of (u+v,uv,1) has degree four. At each place the pole order is the sum of the nonnegative pole orders of u and v: when both have poles the product supplies this sum; when exactly one has a pole the sum supplies its order; otherwise all three entries are regular. Therefore S has degree -4. The determinant of the map from the two saturated lines to S is a nonzero section of a degree-zero line bundle, so it has no zeros. This proves the global splitting

    S=O(-D0) directsum O(-D1).

The difference D1-D0=R-P has class Q of exact order four, so the two line classes remain distinct after one absolute Frobenius pullback but agree after the second. Explicit split basis at the fourth-power pullback:

    H0=t_P L0^4, H1=t_R L1^4

(coordinatewise fourth powers). The divisors of the t-functions give exactly a common pole divisor 8O in each column. Their coordinate entries are polynomials in x,y with pole orders <=8; the nonzero determinant line in degree zero proves these are generators of the isomorphism

    (F^2)^*S=O(-8O) directsum O(-8O).

## 4. Exact twist dimensions, descent and the full-weight test

Under the original line decomposition, an N-copy basis word j with b occurrences of L1 corresponds to the line O(-(N-b)D0-bD1). Twisting by D of degree 2N gives degree zero. It has one-dimensional sections precisely when D is linearly equivalent to that sum, and none otherwise. In Pic^0, relative to 2NO, the class of the sum is (2N+b)Q. This proves the formula of section 1 for every N by counting the binary words. Since any such word can be given a rational scalar making the tensor into a section, and each one-site vector L_i has both weights nonzero, the pure word yields a full-weight section. At h<2N the individual line twists have negative degree; at h>2N they all have positive degree h-2N and Riemann-Roch gives the dimension stated above. A nonzero section of an individual summand is again full-weight.

Here is the same result using the explicit q=4 descent algorithm of 11, which tests the actual nonbijective Picard condition. At h=2N each rational class D=(2N-1)O+T obeys 4D~8NO since all four classes are four-torsion. The coefficient space of the pulled-back section in the H tensor basis is one-dimensional for each word, generated by 1/t_T. Thus every lifted section is

    U=(1/t_T) sum_j e_j H_j1 tensor ... tensor H_jN,  e_j in F2.

Since H_i=t_{T_i} L_i^4 and L0,L1 are a K-basis of their plane, the tensor of their fourth powers is a basis of the pulled-back generic plane. Its coefficients can be recovered by the fourth power of the inverse of the original basis matrix on any invertible pair of coordinate rows. Consequently U is a coordinatewise fourth power in K exactly when every nonzero e_j has scalar

    r_j=t_P^(N-b) t_R^b/t_T

in K^4. This criterion is coordinatewise on coefficients; cancellations between distinct words cannot make a non-fourth-power coefficient descend. Its divisor is 4((N-b)D0+bD1-D). A fourth root exists exactly when the divisor inside the parentheses is principal: one direction follows from taking divisors of a root, and the other uses the fact that a rational function with zero divisor is a nonzero constant, with all constants fourth powers over F2. The condition is exactly the modulo-four congruence above.

The exact implementation does not merely evaluate the divisor condition. In reduced form K=F2(x)[y] with y^2=xy+x^3+1,

    y^4=x^3 y+x^6+x^5+x^2+1.

For A(x)+B(x)y to admit a fourth root, the rational functions B/x^3 and A+(B/x^3)(x^6+x^5+x^2+1) must both be fourth powers in F2(x). In a normalized binary rational fraction this is equivalent to all numerator/denominator exponents being divisible by four; the fourth root is recovered by dividing exponents. The script verifies this for every word and every twist through N=8, and independently checks all recovered fourth powers. For each feasible twist it verifies every weight of an explicit pure-word witness, and materializes the full lifted three-coordinate tensor at N<=3. Separately, direct Riemann-Roch linear systems at h=2N-1,2N,2N+1 and N=1,2,3 agree with the predicted dimensions and admissibility in every one of the four classes.

| N | class O | class P | class Q | class R |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 0 | 1 |
| 2 | 1 | 1 | 2 | 0 |
| 3 | 3 | 1 | 1 | 3 |
| 4 | 2 | 6 | 4 | 4 |
| 5 | 10 | 6 | 10 | 6 |
| 6 | 16 | 16 | 12 | 20 |
| 7 | 28 | 36 | 36 | 28 |
| 8 | 72 | 56 | 64 | 64 |

For example, at N=1 the trivial and Q twists have zero-dimensional spaces, while P and R each admit a full-weight optimum of height two. An algorithm that retained only the trivial degree-two class would give a false lower bound. For N>=3 every class occurs because the available Hamming weights include four consecutive integers.

## 5. Example B: geometrically stable on the ordinary curve

Now let u=x,v=y,w=x+y,c=xy. The common pole divisor of the normal row is 5O, so S has degree -5. The absolute Frobenius pullback F*S has degree -10 and generic plane d=w^2 a+c^2 b. The explicit triple

    H=(x^2+x+p, 1, x^2+1+y+p)

belongs to this plane (substitution using the curve equation, or the denominator-cleared symbolic identity in OrdinaryCertificates.lean). Its pole divisor is 4O+P because p has simple poles at P,O, and its two nonconstant coordinates have pole order four at O and one at P. The constant coordinate 1 ensures that the saturated line is exactly L=O(-4O-P). Its quotient in F*S is a line bundle, and the determinant identifies that quotient as L, since 2P~2O. We have the exact sequence

    0 -> L -> F*S -> L -> 0.

We need no splitting assumption for the height lower bound. The sequence stays exact under extension of constants, and tensoring gives a filtration of (F*S)^(tensor N) with all line factors L^tensor N, of degree -5N. For any line T in S^(tensor N), its Frobenius pullback maps nontrivially to some associated line quotient of that filtration (take the first filtration stage containing the generic image). A nonzero map of line bundles implies 2 deg T<=-5N. Saturated tensor coordinate lines have degree minus their height. Consequently beta_N>=ceil(5N/2). At N=1 over an algebraic closure this gives degree <=-3, strictly smaller than slope -5/2, establishing geometric stability.

There is also an explicit nonsplitting certificate. Twisting F*S by 4O+P, the direct degree-five coefficient calculation has section dimension one, not two. Twisting (F^2)^*S by 10O has section dimension one as well (2(4O+P)~10O). These are exact nullspace computations in the four complete rational divisor-class bases. Since the pulled-back sequence is an extension of a line by itself, a split extension would have section dimension two after untwisting. Both extensions are therefore nontrivial over F2; global sections commute with field extension, so they remain nonsplit geometrically. Untwisting the first extension identifies its class with a nonzero element of H^1(E,O_E), which is one-dimensional. Its Frobenius pullback is nonzero by the second computation. Thus Frobenius acts nontrivially and hence bijectively on H^1 over F2; every subsequent pulled-back extension remains nontrivial. This also gives an independent ordinary-curve check, using only the calculated section dimensions and the naturality of the extension class under pullback. We do not apply the split-bundle algorithm of 11 to this nonsplit example.

### 5.1 Optimal two-copy tensor in the nontrivial twist

The one-copy unweighted shear gives height 3. At N=2 the slope lower bound is five. Write

    a=x^2+x+p, b=x+p, z=y+p, e=1+p, d=x^2+1+y+p.

The symmetric 3x3 coefficient tensor (in the triple basis at each site) is

    T=[[a,b,z],[b,1,e],[z,e,d]].

All entries lie in L(4O+P), so its height is at most five. It satisfies the plane equation along both axes, by the three identities

    w*a+c*b=z, w*b+c=e, w*z+c*e=d.

They follow by clearing x and using y^2+xy=x^3+1, and are independently checked both by the exact script and by the symbolic identity candidate. Its four weights are the evaluations of a+b(s+t)+s*t at s,t in {x,y}. At (x,x) the value is x+p, nonzero (pole at P). At (y,y) the value is a+y^2, nonzero by the pole order six of y^2 at O versus the pole order four of a. At the two mixed labels the value reduces to x^2+x+1, which is nonzero. Therefore the tensor is an actual full-weight witness, beta_2=5.

In the four degree-five twists the complete direct coefficient systems give:

| D | Rank out of 45 | Nullity | Full-weight nonzero vectors |
|---|---:|---:|---:|
| 5O | 44 | 1 | 0 |
| 4O+P | 44 | 1 | 1 |
| 4O+Q | 45 | 0 | 0 |
| 4O+R | 45 | 0 | 0 |

The single nonzero vector in the first class is the alternating coefficient tensor (1,0,w) tensor (0,1,c)+(0,1,c) tensor (1,0,w), with weights s+t, vanishing at the equal labels. The row-span certificate in linear_certificates.json independently shows that in this class all nine coefficients of the evaluation at (x,x) vanish on the entire nullspace. The other two classes can also be excluded by the Picard condition: pull back a degree-five minimal-height line and map it into a factor of the degree-minus-ten filtration, forcing 2D~8O+2P~10O. The only degree-five classes satisfying this are 5O and 4O+P. Thus the nontrivial twist is necessary for every optimal N=2 witness over F2, up to rational scalar. This is a substantive difference from the supersingular u=x,v=y example in 09–10, where the rational Picard group has odd order and the only height-five class is 5O, which fails the full-weight condition.

Tensoring the exact two-copy witness attains 5N/2 for even N. For odd N tensor one height-three witness with the required two-copy blocks. The resulting integer cost is (5N+1)/2, meeting the universal lower bound. This proves beta_N=ceil(5N/2) for every positive N. No extrapolation from a bounded search is involved. The code additionally checks the degree-six two-copy and degree-eight three-copy spaces. We do not assert a complete dimension formula for every slope twist of this nonsplit stable family.

## 6. Reproducibility, scope of Lean, and manuscript addendum

Run node exact.mjs (Node >=18, no dependencies), compare output byte-for-byte to evidence.json. All arithmetic is exact, with a two-bit GF4 encoding inherited from 08, using only the F2 fixed subfield for this study. The GF4 coefficient conjugation checks the rational divisor-space systems are binary; no constant extension is required for the new results. The raw direct solver uses polynomial denominator clearing and binary elimination, verifies all emitted nullspace basis vectors and enumerates all nonzero combinations within a cap of dimension 20. The separate fourth-root tests check actual rational roots, not just divisor congruences. The full weights of explicit split witnesses are verified through N=8.

| Verification | Count |
|---|---:|
| Exact fourth-root identities | 539 |
| Fourth-root exclusions | 1530 |
| Lifted full-weight checks | 2032 |
| Full lifted coordinate identities | 141 |
| Direct Riemann-Roch coefficient systems | 64 |
| Binary rows processed | 6626 |
| Nullspace basis equation checks | 21373 |
| Weight combinations enumerated | 1243 |
| Direct nonzero weight checks | 168 |
| Direct plane-axis identities | 408 |
| Independent trivial-twist row-span implications | 9 |

The row-space replay regenerates the trivial-twist axis rows and target evaluation coefficients from evidence.json and checks every listed source-row XOR. OrdinaryCertificates.lean is a standalone candidate over the pinned tensor-lab Lean 4.34.1 and Mathlib d13f23b723b8a846827a245b89c10fc7d3f11612. It contains the generic soundness of the binary row-combination checker, the nine concrete implications, symbolic denominator-cleared identities over any commutative ring with characteristic two equation assumptions, and the all-power arithmetic propagation conditional on the slope lower bound and attaining blocks. These symbolic statements are actual ring identities, not just sampled finite data. Their interpretation as line bundles, the exact Picard classes, Frobenius saturation and Riemann-Roch arguments remain mathematical, not kernel-qualified.

Prior qualification: SHTUKA-TENSOR-11 run 49180089425 completed both exact replay and Lean successfully at 9bd3a24dcda05c847606dfb0136248fabfa6ff49. Job 151290649122 audited quarter_of_square_exact, quarter_of_contracting_square and jordan_counts; all list only propext, Classical.choice, Quot.sound. The earlier namespace failure was repaired. The first 12 CI (49180753726) passed the exact replay, binary row-space lemmas and arithmetic propagation. The symbolic ring proofs failed elaboration because section variables hc and h2 were not included in the theorem statements. The repair makes those hypotheses explicit theorem parameters, with only h2 in the equal-x identity. The failed elaborations printed sorryAx; they do not qualify. Check the repaired head run before treating the symbolic declarations as verified. The local environment check found Node v22.16.0 and git but no lean/lake/elan, and git ls-remote failed with "Could not resolve host: github.com". No AGENTS.md in the parent tree. Upstream pinned builds and full repository regression remain outstanding. Branch is stacked on 11; upstream unchanged.

This report adds two cases to the consolidated manuscript in 11. It confirms that the exact slope can depend on the rational Picard class, and that geometric subadditivity does not require eventual Frobenius trivialization. The broader manuscript still needs independent semantic review and a prior-art survey before external submission.

## 7. Next stage: SHTUKA-TENSOR-13

1. Qualify the new symbolic ring and row-space lemmas. Connect them to an actual function-field construction and saturated kernel, then formalize the divisor identities and line-bundle degrees. Keep the geometry distinct from finite certificates. The prior abstract dimension theorem is now axiom-clean; formalize its Hasse/tensor operator application and the 12 Picard descent formula. Run both pinned upstream build recipes separately and audit every new declaration.
2. Determine the exact integral-slope section dimensions and full-weight availability for every rational twist of the ordinary stable family. At even powers there are two candidate classes from the doubled Picard constraint. Study the nontrivial self-extension under tensor powers and its ordinary Frobenius representation. Derive a formula rather than inferring from the finite ranks. In particular test whether the trivial-twist singular obstruction at N=2 persists at N=6 or disappears.
3. Perform a comparative semantic audit of the ordinary and supersingular families in the manuscript. Separate constant-field descent, Frobenius splitting, nonsplit extensions, rational torsion and all-weight evaluation constraints. Conduct prior-art research on elliptic vector bundles and Frobenius pullback, and avoid novelty claims pending review.
4. Preserve exact scripts, proof attempts, negative results, CI status and commit-pinned remote replay. CPU only.
