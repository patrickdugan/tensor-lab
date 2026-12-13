# SHTUKA-TENSOR-11: exact descent-space dimension and nilpotent invariant theory

Parent: SHTUKA-TENSOR-10 at eb5334a4a783b5734ecdf6e3d85b0d67e71cf52a. Classical Drinfeld shtuka upstream remains pinned at a553d7b2a2df63d07e7cf7203872f8a6d760c01f. The new statements below are mathematical proofs with exact computational crosschecks. The finite-dimensional Lean theorem is submitted to pinned CI, separately from the geometric identification. PAPER.md consolidates the research through this study. No priority claim or assertion about ordinary tensor complexity or absolute shtukas.

## 1. Statement

For the geometrically stable plane kernel S on E/F2: y^2+y=x^3 studied in 09–10, use u=x,v=y,w=x+y,c=xy. The normal row (w,c,1) has pole divisor 5O. The second absolute Frobenius pullback splits as

    (F^2)^*S = O_E(-10O) directsum O_E(-10O).

The two explicitly certified generators H0,H1 have first-coordinate matrix

    G(x) = [[1+x^2+x^4, x+x^2+x^3+x^4+x^5],
            [1,         1+x]].

Let V=F2^2 with ordered basis e0,e1 and T_N=V^(tensor N). Define the constant descent space D_N to consist of vectors a in T_N for which all entries of G(x)^(tensor N) a belong to F2[x^4].

**Theorem.** For N>=1,

    dim D_N = 0                        if N is odd,
              2^(N-2)                  if N is even.

For even N, D_N is exactly the kernel (also the image of the third power) of a sparse nilpotent operator B_N. Its Jordan form consists exclusively of size-four blocks, and rank B_N^j=(4-j)2^(N-2) for j=0,1,2,3,4.

At the integral geometric slope h=5N/2 for even N, the minimal-height coefficient vectors with a fixed divisor hO are precisely the fourth roots of the descended tensors in D_N. The all-weight condition for invertibility is a further restriction; dimension alone does not certify invertibility. Odd N has no integral exact slope. The vanishing statement for odd N concerns the constant polynomial criterion above, not the rounded-height Riemann-Roch space.

## 2. Exact Hasse expansion

A binary polynomial f lies in F2[x^4] if and only if f(x+e)=f(x) in F2[x,e]/(e^4). Indeed the e coefficient excludes odd exponents, and on the remaining even exponents the e^2 coefficient excludes those congruent to 2 modulo 4. The converse follows from (x+e)^4=x^4. Distinct monomials cannot cancel in either coefficient comparison.

Since det G=1, put H=G(x)^(-1)G(x+e). Write r=x+1. Direct multiplication in the truncated ring gives

    H = [[1+r*e^2, e+r^2*e^2+r*e^3],
         [e^2,     1+r*e^2+e^3]].

For example factor G as [[a,1],[1,0]][[1,r],[0,1]] where a=1+x^2+x^4. Then a(x+e)=a+e^2 and r(x+e)=r+e, which yields this formula immediately. In matrix notation set

    X=[[0,1],[0,0]], Y=[[0,0],[1,0]], D=YX.

They satisfy X^2=Y^2=0 and XY+YX=I. Then

    H=I+e X+e^2(Y+rI+r^2 X)+e^3(D+rX).

The descent condition is H^(tensor N)a=a.

## 3. Operators on the tensor power

Write X_i,Y_i,D_i for the corresponding one-site operators, identities on all other sites. Operators on different sites commute. Define

    X_N = sum_i X_i,
    Y_N = sum_i Y_i,
    Q_N = sum_{i<j} X_i X_j,
    R_N = sum_{i<j<k} X_i X_j X_k,
    B_N = Y_N+Q_N.

Here and throughout this report the letter B_N in operator expressions denotes a linear operator; the scalar optimum from earlier reports is denoted beta_N when both occur.

The coefficients of e,e^2,e^3 in H^(tensor N) are respectively

    X_N,
    B_N+(N mod 2)*r I+r^2 X_N,
    X_N Y_N + R_N + (N mod 2)*(I+r X_N).             (1)

To verify the third coefficient, collect the terms of types (3), (2,1), and (1,1,1) in the product expansion. The type (3) sum is sum_i D_i+r X_N. Type (2,1) contributes sum_{i!=j} X_iY_j+(N-1)rX_N; the r^2 contribution cancels in pairs. Since sum_i X_iY_i=(N mod 2)I+sum_i D_i, the D_i cancel. The triple type is R_N. The first two coefficients follow directly from the same expansion.

For odd N, the coefficient of r in the e^2 equation is the identity applied to a. Thus a=0.

For even N, compute

    X_N^2=Y_N^2=Q_N^2=0,
    Y_N Q_N+Q_N Y_N=(N-1)X_N=X_N,
    B_N^2=X_N,  B_N^4=0,
    X_N Q_N=R_N.                                   (2)

For the middle commutator identity, only overlaps of sites contribute, and each pair {i,j} contributes X_i+X_j. Every site occurs N-1 times. For the last identity, every triple of distinct sites appears three times, and repeated-site terms are zero. Formula (1) consequently becomes

    H^(tensor N)=I+e B_N^2+e^2(B_N+r^2 B_N^2)+e^3 B_N^3.  (3)

Here B_N^3=B_N^2 B_N=X_NY_N+R_N. Therefore the entire descent condition is simply B_N a=0. All implications in this reduction are reversible; no linear condition or unit cancellation is dropped.

## 4. Rank theorem, contracting homotopy, and a constructive spanning set

For N>=1 the single-site Y_1 contracts X_N:

    X_N Y_1+Y_1 X_N=I.

In characteristic two, terms on the other sites cancel and the first-site anticommutator is the identity. Together with X_N^2=0 this gives im X_N=ker X_N: for x in the kernel, x=X_NY_1 x. Hence rank X_N=2^(N-1).

For positive even N, B_N^2=X_N and B_N^4=0. A nilpotent Jordan block of length j<=4 contributes max(j-2,0) to rank B_N^2. That quantity is at most j/2, with strict inequality for j=1,2,3 and equality at j=4. Since rank B_N^2 is exactly half the total dimension, every block has size four. The result follows, including all ranks and ker B_N=im B_N^3.

There is an elementary proof of the quarter-dimension statement that avoids invoking Jordan form. In any finite-dimensional vector space over any field, let B satisfy im B^2=ker B^2=S. Put T=ker B. The map B:S->T is surjective: for t in T, write t=B^2 z (since T subset S); then Bz belongs to S and B(Bz)=t. Its kernel is T, regarded as a subspace of S. Rank-nullity gives dim S=2 dim T, and exactness of B^2 gives dim V=2 dim S. Thus dim T=dim V/4. Moreover if t=B^2 z and B^3 z=0, then Bz belongs to S, so Bz=B^2 b for some b. It follows that t=B^3 b. This proves ker B=im B^3 directly.

In particular the vectors B_N^3 e_s, where e_s are binary word basis vectors, form a spanning set of D_N. Gaussian elimination can select an independent subset if desired, but computing any individual candidate requires only the sparse operator. One must still evaluate all weights of a candidate to establish an invertible complement. The all-power existence of full-weight witnesses for even N>=4 was proved by the size-four and size-six blocks of 10. N=2 has only the alternating descent line, which fails the two equal-label evaluations.

### Block coproduct

Under T_(m+n)=T_m tensor T_n,

    B_(m+n)=B_m tensor I+I tensor B_n+X_m tensor X_n.

The final term collects the pairs crossing the two blocks. For even block sizes m,n, replace X by B^2. The even-power operators therefore form modules of the explicit four-dimensional Hopf algebra

    A=F2[b]/(b^4),
    Delta(b)=b tensor 1+1 tensor b+b^2 tensor b^2,
    epsilon(b)=0, antipode(b)=b.

These formulas define a Hopf algebra: Delta respects b^4=0, Delta(b^2)=b^2 tensor 1+1 tensor b^2, coassociativity follows by expanding both iterated coproducts, and the counit and antipode identities hold on the generator. In particular Delta iterated to three factors is the sum of the three b_i and the three products b_i^2 b_j^2. The N=2 module is the regular four-dimensional module, and every positive even module is free over A with rank 2^(N-2) by the block theorem. The descent space is its b-annihilator, of dimension equal to that free rank. This is an explicit algebraic invariant-theory formulation. We have not identified this Hopf algebra with a geometric shtuka group or a general Frobenius monodromy group.

## 5. Complete section-space dimensions on the elliptic example

This is a geometric corollary of the dimension theorem, distinct from counting full-weight vectors.

Let D be a rational divisor on E/F2 of integer degree h, and N>=1. Set V_D=S^(tensor N) tensor O_E(D), of rank 2^N and degree 2^N(h-5N/2). Then

    h^0(V_D)=0                              if h<5N/2;
             2^N(h-5N/2)                    if h>5N/2;
             2^(N-2)                        if h=5N/2 and D~hO;
             0                              if h=5N/2 and D not~hO. (4)

Proof: pull back by F^2. The split pullback is a direct sum of copies of O_E(4D-10NO). When the degree is negative, all global sections vanish, so the original sections vanish by injectivity of Frobenius on the function field. When the degree is positive, the dual pullback has negative degree, so the dual original bundle has no global sections. Since the canonical bundle of this elliptic curve is trivial, Serre duality gives h^1(V_D)=0, and vector-bundle Riemann-Roch on a genus-one curve gives h^0=deg V_D. At equality the split pullback can have sections only if 4D~10NO. The rational degree-zero Picard group has order three; multiplication by four is bijective. Therefore D~hO. Rescale to that divisor and apply the exact descent criterion from 10. Its constant vector space is D_N, and fourth root and fourth power are mutually inverse F2-linear operations on the admissible vectors. This proves the equality case of (4). All use of Riemann-Roch and Serre duality is mathematical, not kernel-verified here.

For example at odd N the rounded-slope divisor degree h=(5N+1)/2 lies strictly above the rational slope and every rational degree-h class gives h^0=2^(N-1). At even N the exact slope yields 2^(N-2) only in the indicated divisor class. There can be nonzero sections with some zero weights; the dimension theorem by itself does not give the exact scalar cost beta_N.

## 6. General finite descent algorithm with a Frobenius split twist

Let X be a smooth projective geometrically integral curve over a finite field k with a rational point, K=k(X), and S a saturated rank-r subbundle of a trivial coordinate bundle. Suppose for q=p^e a specified isomorphism

    (F^e)^*S ~= O_X(-A)^(directsum r)

holds over k, with A a rational divisor and explicit rational coordinate generators H_j of the split bundle, in the indicated twist. Their coordinate entries lie in L(A). Put d=deg A. For a given tensor power N, fix a finite family of K-linear evaluation functionals on the generic coefficient space; admissibility means all of them are nonzero on the vector. In the weighted-complement case these are the r^N diagonal weights.

Any admissible coordinate vector of height h generates a saturated line of degree -h, whose pullback maps nontrivially to a split line summand of degree -Nd. Thus h>=ceil(Nd/q). This needs neither the existence of an admissible vector at that lower bound nor any unproved geometric semistability criterion.

For a candidate integer height bound h, enumerate the rational degree-h divisor classes D (a finite torsor of the finite rational degree-zero Picard group, since a rational point is available). A vector of height <=h can be padded to degree h and scaled into the chosen representative. Its coordinatewise qth power belongs to the pullback space, twisted by O(qD). In the split basis it has the form

    U=sum_I f_I H_{i1} tensor ... tensor H_{iN},
    f_I in L(qD-NA).

This is a finite k-vector space with r^N * ell(qD-NA) scalar unknowns. An actual original vector gives exactly such a section. Conversely U descends if and only if every coordinate belongs to K^q. To see this, take the unique coordinatewise qth root in K; the linear equations of the generic coefficient space are the qth powers of the original equations. Their roots vanish. The local pole orders divide by q, so the resulting original vector has coordinates in L(D). Require all lifted evaluations of U (using qth powers of the evaluation coefficients) to be nonzero; their roots are precisely the desired original evaluations.

The K^q-membership condition is k-linear since k is perfect. It is effectively reducible to finite equations in the displayed section coefficients. For example take a separating parameter t, so K is finite separable over k(t). One has [K:K^q]=q by the tower law and the Frobenius isomorphism, and t is not a pth power in K. Therefore 1,t,...,t^(q-1) is a basis of K over K^q: if t^(p^j) were in K^q for j<e, uniqueness of p^jth roots would make t a pth power in K. Expand coordinates in this basis and impose the vanishing of all components except the constant one. Only finitely many rational coefficients occur for each fixed N and D. Solving the finite system followed by exhaustive testing of the finite set of nonzero sections is an exact algorithm, not a polynomial-time guarantee. For an optimization with a known finite admissible upper bound, scan h from the lower bound through that upper bound.

At exact integral slope h=Nd/q, qD-NA has degree zero. The coefficient space L(qD-NA) vanishes unless q[D]=N[A] in Pic(X); when the relation holds it is one-dimensional over k. Thus only these divisor-class twists need to be considered, and each has at most r^N constant unknowns. When multiplication by q is bijective on Pic^0(k), there is exactly one such degree-h class (solve in the torsor); when it is not bijective, there may be no class or several. The nonzero evaluation requirements remain essential, even if all these linear equations are solvable.

This generalizes the exact Frobenius solver of 10, and also supplies a finite procedure at heights above the slope and at rounded nonintegral slopes. No claim is made that every S admits such a split Frobenius pullback or that every slope is attained. This is conditional on the explicit geometric splitting and on a suitable presentation of the function field and Riemann-Roch spaces.

## 7. Verification and qualification

Run node exact.mjs and compare the JSON to evidence.json. The implementation independently computes the exact Hasse expansion using polynomial substitution, and then verifies every coefficient of the tensor expansion (1) through N=5. A separate direct polynomial-coefficient elimination through N=8 gives the predicted dimensions; for the even cases it checks equality of the entire equation row space with that of B_N, not just equality of dimensions. The sparse operator calculation checks B^2=X, X^2=0, the contraction, XQ=R and B^4=0 on every basis vector through N=12, computes ranks of all powers, and checks the block coproduct against an independent two-site block calculation.

| Check | Count |
|---|---:|
| Tensor Hasse coefficient identities | 5,456 |
| Direct nonzero polynomial equations | 8,192 |
| Two-way row-space reductions | 510 |
| Sparse operator identities | 27,300 |
| Block coproduct checks | 5,456 |
| Jordan-count equality cases in bounded test | 13 |

| N | dim T_N | dim D_N | rank B_N |
|---:|---:|---:|---:|
| 2 | 4 | 1 | 3 |
| 4 | 16 | 4 | 12 |
| 6 | 64 | 16 | 48 |
| 8 | 256 | 64 | 192 |
| 10 | 1,024 | 256 | 768 |
| 12 | 4,096 | 1,024 | 3,072 |

The unbounded theorem follows from sections 2–4, not from the finite rank table. The general curve algorithm and section-space dimension formula use mathematical geometric arguments. No test in this pilot establishes their full formal semantics.

**Prior Lean qualification.** The 10 head run 49179112143 completed successfully (exact replay and Lean). The pinned Lean 4.34.1 job 151287509792 checked 20 declarations: the three generator/minor identities and sixteen eight-label row/weight batches depend only on propext; allPowers depends on propext and Quot.sound. Its 64 root and 64 weight checks are qualified, but the curve geometry remains on paper. The repaired 09 finite row implication layer was already axiom-clean.

The new DimensionTheorem.lean submits the abstract finite-dimensional exact-square and contracting-square theorems and the Jordan count arithmetic to isolated pinned CI. This is a genuine linear-algebra statement over arbitrary finite-dimensional vector spaces, independent of the application. The geometric interpretation, Hasse operator identities and tensor-power dimension application are not claimed fully Lean-verified by this separate layer. The first 11 CI run (49179630462) passed exact replay and the Jordan-count lemma but failed the abstract dimension proof after rewriting the range of g to top. Its failed elaboration printed sorryAx for the two dimension declarations. Inspection of pinned Mathlib's Dimension/Finrank.lean confirms the lemma is root-level finrank_top, not Submodule.finrank_top. The repair uses the exact lemma with explicit dimension equalities. Check the repaired CI status before using its declarations as verified. The first local environment check in this turn found Node v22.16.0 and git, no lean/lake/elan, and git ls-remote of upstream failed DNS resolution. No AGENTS.md in the parent tree. The repository-wide regression suite and both upstream build recipes from 01 remain outstanding. Upstream unchanged; branch stacked on 10.

## 8. Continuation SHTUKA-TENSOR-12

1. Qualify the dimension theorem and formalize the actual Hasse coefficient extraction and tensor operator identities, with the finite-dimensional tensor product and square exactness connected without assumptions about computed ranks. Then formalize the Frobenius split and Riemann-Roch interpretation; keep the geometric theorem distinct from the abstract algebra theorem. Run both pinned upstream builds separately and audit every declaration.
2. Implement the general finite descent algorithm from section 6 for a second curve or a plane kernel with a different Frobenius split degree. Include a case where multiplication by the Frobenius degree on Pic^0(k) is not bijective; enumerate all allowable twists, preserve negative full-weight tests, and compare the near-slope solver to direct Riemann-Roch coefficient systems.
3. Study the full-weight subset of the b-annihilator. A spanning set is explicit, but the weight hyperplanes are defined over the function field and finite-field avoidance must be proved separately. Derive useful counting or constructive criteria without equating dimension with invertibility.
4. Consolidate and semantically audit PAPER.md. If preparing a submission, verify prior-art claims independently, include precise local-lattice assumptions, and make the boundary to ordinary tensor rank, arithmetic tensor geometry, and shtuka descent explicit.
5. Commit tests, proof attempts and negative results; verify remote replay and head, and provide pinned links and kernel status. CPU only.
