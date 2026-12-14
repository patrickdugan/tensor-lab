# SHTUKA-TENSOR-15: exact mixed-evaluation ranks and the first failure of dominance

Parent: SHTUKA-TENSOR-14 at da5bbd12afdddb3cb219b96053dcf71d96aee83b.
Date: 2026-12-14. Scope: the ordinary elliptic curve and the fixed-coordinate projective-height weighted complement model of 12–14. Mathematical proofs are given below, with independent exact computational checks. Lean qualification covers the stated finite algebraic certificates and arithmetic lemmas, not the full geometry. No priority or ordinary tensor-rank claim.

## 1. Results

On E/F2: y^2+xy=x^3+1, let S be the saturated rank-two plane kernel of (x+y,xy,1), of degree -5. For positive even N=2m put h=5m and use the two integral-slope twists D_t=hO+t(P-O), t=0,1, where P=(0,1) is the nontrivial rational two-torsion point. Study 13 establishes that both section spaces have binary dimension d=2^(N-2). A full-weight section has every one of the 2^N label evaluations at x or y nonzero.

**Theorems.** Let a count the x sites and b the y sites, a+b=N, and put p=(m+t) mod 2. Define

    n(a,b,p)=((a+1)(b+1)+(-1)^p [a,b both even])/2,
    f(a,b,p)=[a,b both even and m mod 2=p].

Here brackets denote indicators. The exact binary rank of the evaluation at this label is

    r(a,b,p)=(n-f)/2                         if a<14 or b<6;
             (3a+7b)/2-16-f                  otherwise.

The all-x and all-y kernels agree, and their common rank is

    r_O=floor(N/4), r_P=floor((N+2)/4).

The inclusion ker(e_label) subset ker(e_all-x) fails precisely as follows:

| Power | O twist: failing y counts b | P twist: failing y counts b |
|---|---|---|
| N<20 | none | none |
| N=20 | 6 | none |
| N=22 | 6,8 | 6,7,8 |
| N>=24 even | 6<=b<=N-14 | 6<=b<=N-14 |

This proves the all-equal rank conjecture of 14 and refutes universal dominance. It also gives exact full-weight counts for every even N<=18 and N=20 in the P twist. Beyond those cases the count is strictly less than the old conjectured count, but the full-weight proportion still tends to one. Precisely, if F_(N,t) is the number of full-weight vectors,

    F_(N,t)/2^d = 1-2^(-r_t)-epsilon_(N,t),
    0 <= epsilon_(N,t) <= 2^(17-3N/2)*(5/4)^N.

The correction is zero exactly in the universal-dominance cases. The upper bound is o(2^(-r_t)), so the singular fraction is asymptotic to 2^(-r_t). Exact counts in the failure regime remain open.

## 2. A coordinate-compatible splitting after multiplication by two

Use uppercase X,Y on a second copy of E, with function field K'. Set

    p0=(Y+1)/X,
    U=X+1/X,
    V=X+(p0+1)U.

The tangent slope for doubling is X+Y/X=p0^2. The characteristic-two doubling law gives [2]^*x=U^2 and [2]^*y=V^2. The degree-two separable step has deck involution tau, translation by P:

    tau(X)=1/X,
    tau(Y)=1+1/X+(Y+1)/X^2.

The exact script checks the curve equation for U,V, the doubling formula, tau^2=1 and tau(U)=U, tau(V)=V. Since X satisfies X^2+UX+1=0 and Y can be recovered from V=X+(p0+1)U, F2(U,V)=K'^tau. The image of [2]^* is (K'^tau)^2=K'^2 intersect K'^tau, since an invariant square has an invariant square root by uniqueness. X is not a square in K': K'/F2(X) is separable by the nonzero Y derivative of the equation.

The following triples satisfy the plane equation d=(U+V)a+UV b:

    K0=(X^2+X+Y, X, X^2+X+XY),
    K1=(X^2+Y, X, p0).

Put H0=K0^2 and H1=X K1^2, coordinatewise. Both are polynomial triples in the [2]-pulled-back plane, with pole orders (8,4,10) and (10,6,4) at O. Their first-two-coordinate minor is X^5, nonzero. Because [2] has degree four, its pullback of S has degree -20. The columns give a generically invertible map O(-10O)^2 -> [2]^*S. The determinant is a nonzero section of a degree-zero line bundle and has no zeros, so this is a bundle isomorphism. Moreover

    tau(H0)=X^(-5)H1,  tau(H1)=X^(-5)H0.

All three coordinate identities are checked explicitly. This splitting uses [2], which includes the separable step; it does not assert splitting under pure Frobenius, which was excluded in 12.

For the slope twist, set g_t=X^h U^t. Then div(g_t)=[2]^*D_t-4hO: [2]^*O=2O+2P, [2]^*P=2Q+2R, div(X)=2P-2O, and div(U)=2Q+2R-2P-2O follows from U=(X+1)^2/X. Here Q=(1,0), R=(1,1). Therefore every original slope section has a unique lifted expression

    [2]^*T=Z_e/g_t,
    Z_e=sum_s e_s H_(s1) tensor ... tensor H_(sN),  e_s in F2.

The coefficients are constants because the pullback with its divisor twist is trivial on the projective curve. Conversely, coordinates of Z_e/g_t in the image field descend to the original plane tensor and satisfy the original pole bound, which is detected after finite surjective pullback.

To test membership in K'^2, apply the inverse of the square of the first-two-coordinate matrix of K0,K1 in all tensor sites (its minor before squaring is X^2). This gives precisely X^|s| e_s/g_t. Since g_t=X^(h-t)(X+1)^(2t), square membership holds iff e_s=0 outside |s|=p mod 2. The remaining coordinates obey plane relations with square coefficients, so the first-two-coordinate condition suffices. To test deck invariance, use the formulas for tau(H_i) and tau(g_t)=X^(-h)U^t. As 5N=2h, this gives exactly e_s=e_complement(s). The resulting necessary and sufficient model of the section space is

    e_s=0 unless |s|=p mod 2,
    e_s=e_complement(s).

It is coordinate-compatible for all even N. Its free orbit coefficients number 2^(N-2), independently recovering the dimension from 13.

## 3. Two evaluation ratios

Put

    A=X+Y+1, B=Y+1,
    C=1+X+X^3+(1+X+X^2)Y, D=C+X^2.

The K0,K1 weights at U are A,B; those at V are C/X,D/X. Thus the ratios of the two lifted H weights are

    r=X B^2/A^2, s=X D^2/C^2.

The script checks all identities and tau(r)=1/r, tau(s)=1/s.

At a label of a x sites and b y sites, up to a common nonzero rational factor the lifted weight is F(r,s) for a polynomial F(Z,W). Each complementary word pair with i ones in the x sites and j ones in the y sites contributes

    Z^i W^j + Z^(a-i) W^(b-j).

Consequently the map from section orbit coefficients onto the following polynomial space C_(a,b,p) is surjective:

- bidegree at most (a,b), total degree parity p;
- reciprocal coefficients under (i,j)->(a-i,b-j);
- zero coefficient at the fixed center, if present.

For any non-fixed count pair choose a word with those counts; a fixed count pair cancels in characteristic two. This proves both the description and surjectivity. The same section has all-x weight proportional to F(r,r) and all-y weight proportional to F(s,s). Both r and s are transcendental over F2, so the diagonal kernels agree. For all-x the independent polynomials r^k+r^(N-k) for k<N/2 of parity p give the asserted rank r_t.

## 4. The exact relation ideal

The rational functions r,s have pole degrees six and fourteen. The divisors of X,Y+1,X+Y+1 from 12 give div(r)=2P+4R-2O-4Q. For C,D the norms to F2(X), using conjugation Y->Y+X, are

    Norm(C)=X(X+1)(X^5+X^4+X^3+X+1),
    Norm(D)=X(X+1)(X^5+X^4+X^2+X+1).

Both quintics are irreducible by trial division by monic degree-one and degree-two polynomials. C,D each has pole order seven at O. Both vanish simply at P, with C vanishing at R and D at Q, also simply (the norm factors at X=0,1 have multiplicity one). They have no common finite zero away from P since D-C=X^2. Thus s has double poles at O and at the degree-six zero divisor of C away from P, for pole degree fourteen. The sign pairs of (v(r),v(s)) at O,P,Q,R are respectively (-,-),(+,+),(-,+),(+,-).

The degree of K' over F2(r,s) divides gcd(6,14)=2, and the extension is separable since r=X times a nonzero square and X is a separating parameter. If it were quadratic, its nontrivial involution would fix the four rational points by their distinct sign pairs. All four fixed places would ramify with index two in characteristic two, each contributing at least two to the different degree. Separable Riemann-Hurwitz from a genus-one curve to a nonnegative-genus curve of degree two bounds the total different by four. The four contributions would give at least eight. This contradiction proves F2(r,s)=K'.

The relation ideal is a height-one prime in the UFD F2[Z,W]. Its irreducible generator has bidegree (14,6) by the two field degrees. We exhibit the generator:

    R(Z,W)=sum_(i,j) in S (Z^i W^j + Z^(14-i) W^(6-j)),
    S={(0,2),(1,3),(2,0),(2,2),(2,6),(4,0),
       (4,2),(4,4),(4,6),(6,2),(6,6),(7,1)}.

Its evaluation R(r,s)=0 is checked directly by rational-field arithmetic and independently by clearing the denominator A^28 C^12 and taking its square root. The resulting reduced polynomial pair sum of

    X^((i+j)/2) A^(14-i) B^i C^(6-j) D^j

over its 24 terms equals zero. This gives a nonzero relation of exactly the minimum bidegree, so it generates the entire ideal. It has even total parity and reciprocal coefficients relative to (14,6), with zero center coefficient. Crucially,

    R(Z,Z)=Z^4+Z^6+Z^8+Z^12+Z^14+Z^16 != 0.

Its actual nonzero all-x evaluation is independently checked. This is the relation responsible for failure of the old conjecture.

## 5. All-power ranks and exact dominance classification

The space C_(a,b,p) has dimension (n-f)/2: one free coefficient per non-fixed complementary lattice pair. If a<14 or b<6, the relation ideal contains no nonzero polynomial of that bidegree, proving injectivity and hence the first rank expression. It also proves dominance, because F(r,s)=0 implies F=0.

Otherwise write a'=a-14,b'=b-6. Every polynomial in the relation kernel is uniquely Rg for g of bidegree at most (a',b'). Since R has even parity, g must have parity p. Reciprocity relative to rectangles is multiplicative, so F reciprocal iff g reciprocal. There is no further center condition on g: the center coefficient of Rg cancels in non-fixed pairs, and R has no fixed center term. Thus the relation kernel has dimension (n(a',b',p)+f(a,b,p))/2, including the permitted center of g. The evenness indicators and center parity agree for the two rectangles because 14 and 6 are even and the total center degree shifts by ten. Subtracting from the dimension of C proves

    rank=(n(a,b,p)-n(a',b',p))/2-f
        =(3a+7b)/2-16-f.

By surjectivity of the section-to-polynomial model this is the actual rank of the section evaluation.

Dominance fails iff an allowed reciprocal g has g(Z,Z)!=0: multiply by R(Z,Z) and use transcendence of r. Put N'=a'+b'=N-20. For N'=0 only the constant exists, of even parity. For N'=2, even parity gives a nonzero complementary pair of degrees zero and two; odd parity has only center total degree one, and diagonal nonvanishing requires the fixed monomial, existing iff a',b' are both even. For N'>=4, each parity has a total count different from N'/2; choose any lattice point of that total count and its complementary point. Their diagonal specialization has two distinct powers. This proves the complete classification in section 1. In particular no symmetry between the x-count and y-count is assumed once the relation enters the rectangle.

## 6. First counterexample and asymptotic counting

At N=20,t=0 with 14 x sites and six y sites, choose for each (i,j) in S the word with the first i x-site bits and first j y-site bits equal to 1, and its complement. Their 24 distinct words have even parity and are valid section coefficients by section 2. The lift is Z_e/X^50. Its mixed weight vanishes and its all-x weight does not, by the relation and its nonzero diagonal. The exact support word integers are stored in evidence.json; the construction does not require expanding 3^20 coordinates.

This mixed evaluation has rank 25; the all-x evaluation restricted to its kernel has rank one, since the polynomial relation kernel is the span of R and the count-pair map is onto. Thus one mixed kernel excludes an additional relative fraction 2^-26 outside the all-x kernel. Only the binom(20,6)=38760 labels can contribute such extra exclusions. Consequently

    2^-26 <= epsilon_(20,O) <= 38760*2^-26.

The full fraction in this case is strictly below 31/32. In the P twist at N=20 it is exactly 31/32. Overlaps prevent claiming an exact O count from these bounds.

For all even N, every kernel outside the interior rectangle is contained in the all-x kernel. Within the rectangle, rank>=3N/2+2b-17. By the union bound the additional fraction is at most

    sum_b binom(N,b) 2^(-3N/2-2b+17)
    = 2^(17-3N/2)*(5/4)^N.

Because 5/(8 sqrt(2)) < 2^(-1/4), this is o(2^-r_t). Hence singular fraction is asymptotic to 2^-r_t and the full-weight fraction tends to one. This is an all-power result despite failure of the exact count conjecture.

In all the dominance cases the exact count is 2^d-2^(d-r_t). For example:

| N | O full fraction | P full fraction |
|---:|---:|---:|
| 10 | 75% | 87.5% |
| 12 | 87.5% | 87.5% |
| 14 | 87.5% | 93.75% |
| 16 | 93.75% | 93.75% |
| 18 | 93.75% | 96.875% |
| 20 | strictly less than 96.875%, as bounded above | 96.875% |

The cost and admissible-twist existence theorems of 12–13 are unchanged.

## 7. Verification and qualification

Run node exact.mjs > /tmp/shtuka15.json and cmp /tmp/shtuka15.json evidence.json; then node crosscheck_parent.mjs. The script checks doubling, deck transformations, pole caps, split minor and evaluation ratios in exact rational arithmetic. It independently evaluates the relation in the reduced polynomial ring and the rational field, checks norms and quintic irreducibility, and tests all Hamming weights in both twists at even N=2,...,32. For every computed dependency the mixed and diagonal polynomial values are independently recalculated; the exact rank and full failure classification are checked. The compressed count-pair dimensions are polynomial in N, even when the underlying section space has exponential dimension. Bounded tests are separate from the universal proofs.

| Verification | Count |
|---|---:|
| Compressed rank systems | 576 |
| Columns processed | 15,504 |
| Dependency and diagonal checks | 532 |
| Failing (N,twist,Hamming weight) cases through N=32 | 96 |
| Independent parent section systems | 8 |
| Parent Hamming ranks | 48 |

Study 14 CI at its final head passed, with 85 standard-axiom reports. The 15 certificate code checkpoint cb9f8693d6b9ac22c0d85a687cba49f4b59a9686 passed both jobs of run 49191997392. Its eleven declarations in RelationCertificates.lean were audited in job 151329150381: one axiom-free, the others using only propext and/or Quot.sound. These certify the finite reduced-polynomial computations and arithmetic statements; the geometric interpretation, bit-polynomial semantics, relation-ideal minimality and rank theorem remain on paper.

**Upstream build audit resolved.** The two original pinned recipes from study 01 ran successfully in isolated read-only-permission CI run 49191997369 on upstream a553d7b2a2df63d07e7cf7203872f8a6d760c01f:

| Candidate | Lean | Mathlib | Build |
|---|---|---|---|
| release | 4.36.0 | fc4f59e577feb1a4956671bc04ac18aaaf8cd842 | PASS |
| date | 4.37.0-rc2 | 52aa05ef6593d24ba15f7b297b0d20ca83bafcc4 | PASS |

Each recipe verifies all six source bodies against the one-file version, resolves and checks every transitive package pin, builds the library, and independently compiles the one-file source. The filtered logs give 39 distinct reported declarations and 117 axiom lines per candidate, all standard (propext, Classical.choice, Quot.sound). The release build logs four module-system warnings; the date candidate logs 432 warnings of the same general type. These are successful build and explicit axiom-report qualifications, not a complete audit of every upstream declaration or a proof of the geometric interface. The graph-leg and cover hypothesis gap identified in 01 remains. The artifact listing provides both audit ZIPs and their server-reported digests, expiry March 14, 2027; the bytes have not been independently hashed. The durable ci_receipts.json preserves selected build log lines, exact package pins, all observed axiom reports and artifact metadata.

The local environment has Node v22.16.0 and Git 2.47.3; Lean, Lake and elan are absent, and direct git ls-remote fails with "Could not resolve host: github.com". CI supplies qualification independently of this limitation. No AGENTS.md in the inspected parent tree. The full tensor-lab regression suite remains unrun. No upstream edits. Branch stacked on 14. The report was regenerated after an initial documentation-assembly variable-name error, with no effect on the exact mathematical receipt.

Classical inputs: elliptic doubling and divisors, Riemann-Hurwitz with the different in positive characteristic (F. Oort, The Riemann-Hurwitz Formula, section 6.1, https://webspace.science.uu.nl/~oort0109/EigArt-RHurwitz-2016.pdf); ordinary vector-bundle background in 13, including S. Schröer, JLMS 82 (2010), DOI 10.1112/jlms/jdq028. The prior-art boundary remains; this report derives its coordinate-specific results from explicit identities and degree arguments.

## 8. Continuation: SHTUKA-TENSOR-16

1. Formalize the actual binary polynomial ring semantics, [2] pullback, descent equivalence and relation-ideal degree argument. The 15 finite relation checker has passed; distinguish it from kernel verification of the full geometry. Review the upstream build audit artifacts, then formalize the missing geometric cover and graph-leg conditions in a separate compatible upstream comparison effort. Preserve pins and axiom logs.
2. For N=20,O, compute the intersection ranks of the 38,760 additional mixed zero kernels outside the all-x kernel, or obtain sharp correction bounds using the complementary-word coefficient model and subset incidence. The all-power rank law and asymptotic fraction are established; exact counts in the relation regime remain open.
3. Generalize the explicit cover and evaluation-ratio relation method to other stable ordinary elliptic kernels. Track cases where the ratios generate a proper subfield or where the first dominance failure changes. Update the manuscript to replace the conjecture with the explicit counterexample and asymptotic theorem. Preserve exact tests and negative results; commit, push and verify remote replay. CPU only.
