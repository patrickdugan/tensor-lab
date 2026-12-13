# SHTUKA-TENSOR-10: exact finite-power classification by Frobenius descent

Parent: SHTUKA-TENSOR-09 at ee727742aa9c1e93f8a68d2122c2c9db0a642ac1.
Classical Drinfeld shtuka upstream: wwwourstudio/Drinfeld-Shtuka at
a553d7b2a2df63d07e7cf7203872f8a6d760c01f.
Scope: exact invertible weighted-complement maps with fixed coordinate lattices and projective coordinate height. The geometric proof is on paper. Exact computational certificates pass. Lean checks a separate finite certificate layer; see qualification status below. No priority claim or assertion about ordinary tensor rank or absolute shtukas.

## 1. Complete answer to the open stable-bundle problem

On E/F2: y^2+y=x^3, let K=F2(E), u=x, v=y, w=x+y, c=xy. Use Z=[[1,1],[u,v]], and let J exchange its two columns. Define B_N as the minimum projective coordinate height of an invertible L satisfying

    L Z^(tensor N) = Z^(tensor N) J^(tensor N) D

with arbitrary invertible diagonal D over K. As in 09, the one-copy coefficient triple (a,b,d) represents the matrix [[a,b],[d,a]], with d=wa+cb and weights a+bu, a+bv. All weights of an N-copy witness must be nonzero.

**Theorem.**

    B_1=3, B_2=6,
    B_N=ceil(5N/2) for every N>=3.

In particular B_6=15, and every formerly unresolved size 6,10,14,... attains the lower bound. The sole exception to the rounded geometric slope among positive N is B_2=6>5. The regularized cost remains 5/2.

Proof outline: the explicit twice-pulled-back bundle splitting in section 2 proves the lower bound. Section 3 supplies an exact, compressed descent criterion. Section 4 supplies a six-copy full-weight witness, with the fourth roots checked in every coordinate. Section 5 propagates the optimal value to every size. The already-proved N=2 exclusion from 09 is independently recovered by the new descent calculation.

## 2. Explicit splitting after the second absolute Frobenius pullback

Write O for the rational point at infinity. On the smooth cubic, x and y have only poles at O, of orders two and three, respectively. The normal row (w,c,1) has pole divisor 5O and induces a surjection from the trivial rank-three bundle to O_E(5O). Let S denote its kernel, a rank-two bundle of degree -5. This is the saturated kernel with generic fiber W={(a,b,d): d=wa+cb}. The tensor powers are locally direct summands of the corresponding trivial bundle, since the original quotient is locally free.

Absolute Frobenius F has degree 2 on E. Its second iterate F^2 is the fourth-power map on functions. Exactness of the original locally split sequence gives the kernel of (w^4,c^4,1) for (F^2)^*S. That bundle has degree -20.

Set

    H0 = (1+x^2+x^4, 1, x^3+x^4+x^5+(1+x^2)y),
    H1 = (x+x^2+x^3+x^4+x^5, 1+x, x^4+(x+x^2+x^3)y).

Both triples satisfy d=w^4 a+c^4 b. These identities are explicitly checked using y^2+y=x^3. Their coordinate pole orders at O are (8,0,10) and (10,2,9). There are no poles elsewhere. The determinant of their first two coordinates is one:

    (1+x^2+x^4)(1+x)+(x+x^2+x^3+x^4+x^5)=1.

They induce a generically invertible map O_E(-10O) directsum O_E(-10O) -> (F^2)^*S. The determinant section has degree zero because the source and target both have degree -20. It is nonzero, so has no zeros. Consequently

    (F^2)^*S = O_E(-10O) directsum O_E(-10O).

All assertions hold after extending constants. Every line T in S^(tensor N) pulls back to a line in the tensor power of this split bundle. Projection onto a nonzero line summand gives 4 deg T <= -10N. For a rational coefficient tensor the saturated line degree is minus its projective height, by normalizing a generator at each valuation to have minimum entry valuation zero. Saturation of S^(tensor N) in its ambient trivial bundle ensures the equality applies to its coefficient vectors. Hence

    B_N >= ceil(5N/2).

For N=1 the same line argument after algebraic closure gives deg T<=-3, strictly below the slope -5/2. This also independently proves the geometric stability from 09. The present splitting occurs after an inseparable Frobenius pullback; it is not a splitting of S by extending constants.

## 3. Exact minimal-slope descent criterion for even N

Put h=5N/2 for even N. Any height-h coefficient tensor generates a saturated rational line T of degree -h in S^(tensor N). Its fourth-power pullback maps nontrivially to a summand O_E(-10NO) of equal degree. This map is an isomorphism, so T^4 is isomorphic to O_E(-10NO). The rational Picard group of degree zero on this elliptic curve is E(F2), with three elements P,Q,O as established in 04–05. Fourth multiplication is invertible on it. Thus T is isomorphic over F2 to O_E(-hO).

It follows that a minimal-height rational vector can be scaled so all coordinates belong to L(hO). Its coordinatewise fourth power is then a global section of ((F^2)^*S)^(tensor N) twisted by O_E(10NO). In the explicit trivializing basis from section 2 its coefficients are constants in F2:

    U = sum over j in {0,1}^N of e_j (H_{j1} tensor ... tensor H_{jN}),
    e_j in F2.

Conversely, such a tensor U descends to a coefficient vector at the original slope if its coordinates are fourth powers in K. Every U coordinate lies in the affine ring R=F2[x,y]/(y^2+y+x^3). The first two coordinates per axis alone determine the rest because the plane relation gives d as a linear combination of a,b with coefficients w^4,c^4.

In the first two coordinates, the matrix of H0,H1 is the polynomial matrix

    G(x) = [[1+x^2+x^4, x+x^2+x^3+x^4+x^5],
            [1,         1+x]].

Consequently the first-row portion of U is G(x)^(tensor N) e, with 2^N coordinates. A polynomial in F2[x] is a fourth power in K exactly when it belongs to F2[x^4]. Indeed K/F2(x) is separable (the defining quadratic in y has derivative 1), so a purely inseparable fourth root in K must be in F2(x); if its fourth power is polynomial the root has no finite poles and is polynomial. Thus one imposes zero coefficients at every x exponent not divisible by four. These are finite binary linear equations in the 2^N constant variables e_j.

This criterion is necessary and sufficient for descending coefficient tensors at the minimal integer slope for even N. Once the first two coordinates per axis have fourth roots, the remaining coordinates have fourth roots using the plane relations. The fourth powers have pole orders at most 10N at O, so the roots have pole orders at most h and no other poles. Invertibility is a separate condition: evaluate the roots at every binary label (u or v in each site), and require every weight to be nonzero.

The reduction replaces the earlier raw 3^N times dim L(hO) coefficient system by 2^N constant unknowns. It still has exponential worst-case dimension, and no polynomial-time general algorithm is claimed. It makes the six-copy problem tractable without guessing a rational-weight ansatz.

## 4. Exact six-copy witness

Index binary strings as integers with site one the least significant bit. Take the support of the constant vector e to be

    [0, 25, 26, 28, 41, 42, 44, 49, 50, 52, 56].

Equivalently its packed bitmask is 0x116160016000001. The script computes G^(tensor 6)e, checks every non-fourth-power coefficient vanishes, and extracts its 64 fourth-root polynomials. Their bit encodings (bit i is the coefficient of x^i) are:

    0x6b, 0x2d, 0x2d, 0x15, 0x2d, 0x15, 0x15, 0xf
    0x2d, 0x15, 0x15, 0xf, 0x15, 0xf, 0xf, 0x7
    0x2d, 0x15, 0x15, 0xf, 0x15, 0xf, 0xf, 0x7
    0x15, 0xe, 0xe, 0x7, 0xe, 0x7, 0x7, 0x2
    0x2d, 0x15, 0x15, 0xf, 0x15, 0xf, 0xf, 0x7
    0x15, 0xe, 0xe, 0x7, 0xe, 0x7, 0x7, 0x2
    0x15, 0xe, 0xe, 0x7, 0xe, 0x7, 0x7, 0x2
    0xe, 0x7, 0x7, 0x2, 0x7, 0x2, 0x2, 0x1

To independently verify the full plane tensor, the script also constructs the other coordinates of U directly using the triples H0,H1. For a reduced coordinate A(x)+B(x)y, the relation y^4=y+x^3+x^6 gives the fourth-root criterion: both polynomials A+B(x^3+x^6) and B must have exponents divisible by four. Divide those exponents by four to obtain A0 and B0. Then (A0+B0 y)^4=A+B y. Every one of the 729 coordinates passes this check.

The resulting T has all entries regular away from O and maximum pole order exactly 15 at O. All 1,458 tensor-axis plane relations for N=6 are checked in the reduced coordinate ring, and all 64 label evaluations are nonzero. Their fourth powers are independently recomputed using the constant support and the evaluated Frobenius generators. The coordinates and evaluations themselves are stored in evidence.json. Thus T is an actual exact invertible complement witness of height <=15. Section 2 forces B_6>=15, giving equality.

For comparison, the same compressed computation yields:

| N | Constant variables | Rank | Kernel dimension | Forced zero weights on entire kernel | Full-weight witness |
|---:|---:|---:|---:|---|---|
| 2 | 4 | 3 | 1 | labels 0,3 | none |
| 4 | 16 | 12 | 4 | none | 0x6881 |
| 6 | 64 | 48 | 16 | none | 0x116160016000001 |

The N=2 calculation, together with the exact minimal-height descent criterion, excludes height five because the whole one-dimensional kernel has two forced-zero labels. The unweighted tensor square of the height-three one-copy witness attains six. At N=4, the independently reconstructed full-weight witness of height ten agrees with the optimum from 09. We do not extrapolate the observed dimensions or ranks to larger N.

## 5. Complete all-power proof

Subadditivity B_(m+n)<=B_m+B_n follows by tensoring exact full-weight witnesses and multiplying their diagonal weights, with height additive for tensor products by the local content identity. We already have:

- B_1=3 from the unweighted shear with entry w of pole order three and the lower bound.
- B_2=6 from the height-five exclusion and the tensor square upper bound.
- B_3=8 from the full-weight certificate in 09 and the lower bound.
- B_4=10 and B_6=15 from the reconstructed witnesses and the lower bound.

Every even N>=4 is a nonnegative combination of 4 and 6: divide by two and use the integers 2 and 3. Tensor those blocks to obtain exactly 5N/2. Every odd N>=5 is one plus an even integer at least four, giving cost 3+5(N-1)/2=ceil(5N/2). The N=3 and N=1 witnesses cover the smaller odd sizes. Hence the theorem holds at all positive integers with the unique exceptional value at N=2. In particular the sequence B_(4j+2) is completely determined. The proof uses two explicit block sizes, rather than an empirical extrapolation.

## 6. Reproduction and Lean scope

Run node exact.mjs (Node >=18, no dependencies) and compare the printed JSON byte-for-byte to evidence.json. All calculations use exact BigInt binary polynomials and the reduced ring relation y^2=y+x^3. The nullspace solver verifies every basis vector against every generated equation. For attaining blocks N=4 and N=6 it directly expands the full coefficient tensor, takes and checks all coordinate fourth roots, validates every axis relation and every label evaluation, and recomputes the fourth power of each evaluation from the lifted witness. Pole orders are exact because the reduced polynomial terms in A(x)+B(x)y have even and odd orders at O respectively, so their leading orders cannot cancel.

| Check | Count |
|---|---:|
| Nonzero binary descent equations | 1053 |
| Independent nullspace-equation checks | 14886 |
| Exact fourth-root identities | 810 |
| Direct plane-axis identities | 1566 |
| Nonzero label evaluations and independent fourth powers | 80 |

FrobeniusCertificates.lean is a standalone finite-check candidate: bit-polynomial generator identities, the determinant-one minor, the 64 compressed fourth-root identities and 64 nonzero weight/lift identities in the six-copy case, and an all-power arithmetic propagation lemma conditional on the mathematical costs. It uses the pinned tensor-lab Lean toolchain 4.34.1 and Mathlib d13f23b723b8a846827a245b89c10fc7d3f11612. The CI rejects sorryAx. The ring interpretation, line bundle splitting, Picard argument and geometric lower bound still need a separate Lean formalization; even a successful finite-check CI run does not by itself qualify those results.

Prior qualification: SHTUKA-TENSOR-09's repaired CI run 49178510591 passed both exact replay and Lean compilation at ee727742aa9c1e93f8a68d2122c2c9db0a642ac1. Its eight row-combination and finite-certificate declarations were audited in job 151285545998; each lists only propext, Classical.choice, Quot.sound. The initial 09 failure was resolved. Current 10 CI is separate; see GitHub Actions for the head commit.

Local environment check in this turn: Node v22 and git exist; lean/lake/elan unavailable; git ls-remote of the upstream failed with "Could not resolve host: github.com". The authorized connector is used for remote commits and replay. No AGENTS.md in the inspected parent tree. Upstream pinned builds and full repository regression suite remain unrun. The new study is isolated on a stacked branch; no upstream modifications.

## 7. Continuation: SHTUKA-TENSOR-11

The stable elliptic example is fully resolved. The next research stage should prioritize qualification and a broader geometric theorem:

1. Compile the finite checker in the pinned environment and preserve full axiom outputs. Formalize reduced polynomial arithmetic and its semantics in the elliptic function field, then the explicit Frobenius splitting and projection lower bound. Keep the all-power arithmetic proof distinguished from the actual geometric result. Run both original upstream pinned builds from 01, separately; preserve compiler failures. No unproved claims or nonstandard axioms.
2. Determine a general exact-minimal-height descent algorithm for plane kernels admitting Frobenius trivialization after a line-bundle twist, with finite rational Picard groups. Vary constant fields and degree classes. Prove which minima require nontrivial line-bundle twists when multiplication by the Frobenius degree is not invertible in Pic^0. Keep the all-weight nonvanishing criterion.
3. Study the geometric Frobenius representation implicit in the 2^N-dimensional constant descent spaces: derive their ranks or invariant theory for all N, using symbolic infinitesimal substitution x -> x+epsilon with epsilon^4=0 if justified. The observed dimensions 1,4,16 at N=2,4,6 are finite evidence only.
4. Bring the strongest exact results (rational additivity, split-elliptic savings, geometrically stable savings, local/global multi-site barriers) into one coherent paper with explicit hypotheses and negative examples. Describe their actual relationship to shtuka descent and arithmetic tensor geometry without asserting an equivalence or ordinary tensor-rank implications. 
5. Commit proof attempts and test evidence, verify remote head and replay, and open a draft PR. CPU only.
