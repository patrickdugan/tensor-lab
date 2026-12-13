# SHTUKA-TENSOR-06 — exact regularized height of full-square elliptic tensor orbits

Date: 2026-12-14 (Asia/Manila). Parent: SHTUKA-TENSOR-05 at 7209243b4b2c7ce6e7ba1cb9f8bf666709612812. Classical Drinfeld shtuka upstream remains pinned at a553d7b2a2df63d07e7cf7203872f8a6d760c01f. Status: the full-square asymptotic question from 05 is resolved by the mathematical proof below; exact finite pilot PASS; Lean kernel qualification BLOCKED. This is a theorem in the fixed-coordinate-lattice entrywise projective-height model of 03–05. It makes no claim about ordinary tensor rank, border rank, absolute shtukas or priority relative to the existing literature.

## 1. Conventions and result

Let K be a global function field of characteristic two with normalized valuations nu and positive residue degree weights deg(nu). For a nonzero matrix L put m_nu(L)=min of the valuations of its nonzero entries, and

    h(L) = -sum_nu deg(nu) m_nu(L).

The product formula makes h invariant under multiplication by a nonzero rational scalar. For any chosen nonzero entry a of L,

    h(L)=sum_nu deg(nu) [nu(a)-m_nu(L)].

Each summand is nonnegative. Matrix multiplication satisfies h(LR)<=h(L)+h(R) when the product is nonzero, because m_nu(LR)>=m_nu(L)+m_nu(R). Transposition and row/column permutations preserve height. All matrices act in the fixed coordinate bases.

For the elliptic curve E/F2: y^2+y=x^3, use a=(x,y)^T and b=(x,y+1)^T, and the full ambient rank tensors from 05:

    A=a tensor b tensor a + b tensor a tensor b,
    B=b tensor a tensor a + a tensor b tensor b.

Let A_N,B_N denote their N-fold tensor powers with corresponding sites grouped. They have shape (2^N,2^N,2^N) and all three mode ranks 2^N. The global restriction cost G_N is the minimum of h(L1)+h(L2)+h(L3) over exact witnesses (L1 tensor L2 tensor L3) A_N=B_N. The local signed clearing costs c_v and their degree-weighted sum C_N are those of 03. Let the subscript id additionally require that every source simple term is matched to the target term with the identical binary label.

**Theorem.** For every integer N>=1,

    C_N = C_(N,id) = 0,
    G_N = 2N,
    G_(N,id) = 4N.

In particular lim_N (G_N-C_N)/N=2. Even the optimal arbitrary permutation of the 2^N terms cannot amortize the global cost. The result strengthens both inequalities of the open [2,2N] bound in 05. It also distinguishes the full-square family from the vector and spectator examples, whose exact global height stays two.

## 2. Weighted complement theorem

The following more general lemma contains the substantive height lower bound.

Let u,v be nonzero rational functions in K with w=u+v nonzero and uv=1/w. Write

    Z = [[1,1],[u,v]],    J = [[0,1],[1,0]],
    Z_N = Z^(tensor N),    J_N = J^(tensor N).

The invertible Z_N has rows indexed by subsets S of [N] and columns indexed by binary strings s (equivalently subsets). The entry in row S and column s is the product of the selected coordinates z_i(s), where z_i(s)=u or v. The matrix J_N sends each label to its bitwise complement.

**Weighted complement lemma.** For every invertible diagonal matrix D over K, any map L satisfying

    L Z_N = Z_N J_N D

has h(L)>=N h(w). The minimum over D and L is exactly N h(w).

### Proof: the interpolation coefficients

Introduce formal variables z_i with z_i^2+w z_i+1/w=0. The quotient of K[z_1,...,z_N] by these N monic quadratic relations has basis z_T=product_{i in T}z_i, and evaluation at the 2^N binary labels is a K-linear isomorphism because its matrix Z_N is invertible. Thus equality of evaluations implies equality of the reduced coefficient vectors.

Write lambda(s)=D_(s,s). The row indexed by the empty subset of L gives

    lambda(z) = sum_T a_T z_T.

The row indexed by S of L is precisely the reduced coefficient vector of

    lambda(z) product_{i in S}(z_i+w).

Indeed complementing a label replaces each z_i(s) by z_i(s)+w. In characteristic two the relation gives z_i(z_i+w)=1/w. In particular, for every T,

    L_(T,empty) = sum_{U subset T} a_U w^(|T|-2|U|).       (1)

Terms containing a variable outside T cannot contribute to the constant coefficient. For U subset T, each occupied variable contributes 1/w and each remaining factor contributes w.

### Proof: the zero-place bound

Fix a place with e=nu(w)>0, and abbreviate m=m_nu(L). Induction on |T| gives

    nu(a_T) >= m+|T|e                                    (2)

(with infinity for zero entries). The empty case follows from a_empty being an entry. In (1), every proper U subset T satisfies

    nu(a_U w^(|T|-2|U|)) >= m+(|T|-|U|)e >= m.

Since the left side of (1) is a matrix entry, its valuation is at least m. The ultrametric inequality then gives nu(a_T/w^|T|)>=m, proving (2). This argument permits arbitrary local unit cancellation and arbitrary rational weights.

### Proof: the pole-place bound and the global sum

The first row is nonzero (L invertible). Choose a nonzero coefficient a_T of maximal support cardinality; in particular no strict superset of T has nonzero coefficient. Let S be its complement. The coefficient of z_T in lambda(z) product_{i in S}(z_i+w) can receive contributions only from supersets of T, so it is exactly

    L_(S,T) = a_T w^(N-|T|).                             (3)

At every pole of w it follows that

    nu(a_T)-m_nu(L) >= (N-|T|)(-nu(w)).                  (4)

Use the same nonzero matrix entry a_T in the global height identity of section 1. Sum (2) at zeros of w, (4) at poles of w, and nonnegative contributions at all other places. The product formula makes the degrees of the zero and pole divisors of w both h(w). Consequently

    h(L) >= |T| h(w)+(N-|T|) h(w)=N h(w).

This argument does not restrict the support of D or the choice of maximal T. The upper bound is attained by

    M=[[1,0],[w,1]],  L=M^(tensor N),  D=I.

Here M swaps the two columns of Z; the nonzero entries of its Nth tensor power are powers w^k with 0<=k<=N, including both 1 and w^N. Its height is exactly N h(w). QED.

### Generalized sufficient condition (on paper, not a separate experimental domain)

The same proof works more broadly when uv=c is a nonzero rational function with u+v=w. Replace the factor 1/w in (1) by c, so its coefficient is a_U c^|U| w^(|T|-|U|). At a place with nu(w)>=0 and nu(c)<0, induction gives nu(a_T)>=m+|T|(-nu(c)). Equation (3) still holds at every pole of w. Define H_c as the degree of the part of the pole divisor of c supported outside the poles of w. Then the lower bound is

    h(L) >= |T| H_c + (N-|T|) h(w)
         >= N min(H_c,h(w)).

In particular H_c>=h(w) suffices for the exact optimum N h(w), with the same attaining M. The reciprocal case used here has H_c=h(w). For smaller H_c this bound need not be sharp; we make no claim that it is.

## 3. Paired-output Gram reduction: arbitrary label permutations

The weighted complement lemma alone would bound only a prescribed complement permutation. A constant bilinear pairing removes that restriction.

In characteristic two,

    Z^T J Z = w J,
    Z_N^T J_N Z_N = w^N J_N.

Let p be any permutation of the binary labels. Suppose L1 and L3 each act on the same source columns Z_N, and send label s respectively to complement(p(s)) and p(s), with nonzero weights alpha_s and beta_s. Put R=L1^T J_N L3. Pairing the images of source labels s,t yields zero unless s=t (because p is bijective and J_N pairs complementary labels), and yields w^N alpha_s beta_s when s=t. Hence

    Z_N^T R Z_N = w^N diag(alpha_s beta_s).

Set L=J_N R=J_N L1^T J_N L3. Since J_N^2=I, the preceding identity and the invertible Gram matrix of Z_N give

    Z_N^(-1) L Z_N = J_N diag(alpha_s beta_s).

Thus L is exactly a weighted complement, for every p and all nonzero rational weights. By section 2 and subadditivity,

    h(L1)+h(L3) >= h(L) >= N h(w).                      (5)

No inverse height estimate is required. This is a simultaneous-basis obstruction, in contrast to the individual projective-vector argument in 05. It is independent of the common permutation and of the scalar allocation constraints at the other sites.

## 4. Application to the elliptic family

On E, x has divisor P+Q-2O with P=(0,0), Q=(0,1), and O at infinity. Put

    u=y/x, v=(y+1)/x, w=1/x.

Then u+v=w, uv=x=1/w, and h(w)=2. The original basis X=[a,b]=xZ differs by a common scalar; replacing X by Z in all sites multiplies both source and target tensors by the same scalar and changes neither global nor local cost.

Let n=2^N. In grouped normalized bases the source site columns are (Z_N,Z_N J_N,Z_N) and the target site columns are (Z_N J_N,Z_N,Z_N). All are invertible n-by-n matrices. An exact tensor witness must have invertible factor maps because the target has full mode rank. Moreover it must match all n simple terms by one common permutation, up to nonzero weights with product one in each term. To see this, use the flattening along the third site: in the two target factor bases its image is the space of diagonal matrices. The only nonzero rank-one lines in that space are the coordinate lines, so the independent source image terms must match them bijectively. The third factor and the product of the three weights are then determined by the corresponding basis coefficient. This argument holds over each local field as well.

At sites 1 and 3 the source has the same label s in Z_N, while the target matched images are respectively complement(p(s)) and p(s). Equation (5) implies h(L1)+h(L3)>=2N for *any* witness. The second map has nonnegative height, hence G_N>=2N. Taking the complement permutation p=comp and maps (I,I,M^(tensor N)) gives an exact witness of total height 2N. For p=id, sites 1 and 2 must each implement a weighted complement (reindex the second site's source labels). Section 2 gives h(L1),h(L2)>=2N; the witness (M^(tensor N),M^(tensor N),I) attains 4N with the identity matching.

### Local cost at every power

We recall the explicit local witness so that the local/global comparison is self-contained. In the original X basis, det X=x. At P choose U_P=X diag(1/x,1), at Q choose U_Q=X diag(1,1/x). The divisors of x,y,y+1 show each U is integral unimodular at its named place. Then S_P=U_P J U_P^(-1) and S_Q=U_Q J U_Q^(-1) are integral involutions swapping the two column lines. Away from P,Q use M, integral unimodular there. At each place (S,S^(-1),I) is an exact integral witness with identity matching: the weights in the first two sites cancel term by term. Its Nth grouped power is also exact and integral.

Conversely, for any local witness to pi^d B_N the determinant valuation sum across the three factor maps is n*d. Indeed the site basis determinants of A_N and B_N agree in valuation, and the product of weights on each of n matched terms is pi^d. Integral maps have nonnegative determinant valuation, so d>=0. Hence c_v=0 at every place, with or without identity matching, for every N. This proves the stated C_N.

## 5. Comparison of established exact asymptotic regimes

| Family | C_N | G_N | Limit of (G_N-C_N)/N |
|---|---:|---:|---:|
| P1 diagonal matching obstruction (04, parameter s) | Ns | 2Ns | s |
| Elliptic vector and diagonal spectator (05) | 0 | 2 | 0 |
| Elliptic full-square, arbitrary matching (this study) | 0 | 2N | 2 |
| Elliptic full-square, identity matching (this study) | 0 | 4N | 4 |

The order-three divisor class in the vector example can principalize, and its exact map cost has bounded height. That result does not extend to the full-square basis problem. In the latter, local integral witnesses exist at every place even with a single prescribed matching. The obstruction is the global simultaneous transformation of a full set of independent tensor factors. The height proof uses interpolation plus the product formula; it does not attribute the entire linear gap to the order of a Picard class. In particular the theorem is about the stated fixed-lattice cost, rather than an ordinary tensor complexity or absolute-shtuka theorem.

## 6. Computational pilot and reproducibility

Run node exact.mjs (Node >=18, no dependencies) and compare the printed JSON with evidence.json. The exact implementation uses binary-polynomial rational arithmetic in F2(x)[y]/(y^2+y+x^3). At P,Q it uses a verified truncated formal series with precision 256, rejecting unresolved nonzero numerator valuations; at O it uses distinct even and odd pole orders. Sample matrices and their determinants have no poles/zeros of the determinant outside P,Q,O: weights are products of powers of x,y,y+1, basis determinants are powers of w, and conjugation and the paired Gram product introduce no other support. Entries are checked to have denominators powers of x. Thus matrix content is zero away from these places, so the computed heights are exact. This support assumption is only for the computational domain; the proof covers arbitrary rational weights at all places.

The pilot explicitly constructs matrices for N=1,2,3,4, using structured and seeded weight sets. It verifies exact weighted complement witnesses, constant-coefficient recurrence (1) by independent subset sums, zero-place bounds, maximal-support formula (3), and every chosen maximal-support cardinality from zero through N (partial-support structured weights included). It tests the paired Gram identity for identity, complement and seeded arbitrary permutations, compares the resulting matrix with an independently constructed weighted complement, and verifies exact factor identities for both attaining three-site witnesses. The larger N=8,16,32,64,128 checks use only the explicit powers w^k to certify the attaining matrix height; they do not construct full exponential-dimensional matrices. The proof is for all N, independently of these finite checks.

- Weighted complement certificates: 50.
- Nonzero coefficient zero-place inequalities: 326.
- Independent constant-coefficient recurrence checks: 398.
- Arbitrary permutation Gram reductions: 16; Gram matrix entries checked: 1,700.
- Exact witness entries checked: 7,712.
- Three-site attaining factor checks: 24.
- Monomial valuation checks for larger N: 759.
- Seed: 0xc52c891d.

These are bounded exact tests, not a statistical claim or exhaustive optimization over all rational matrices. The lower bound rules out all such matrices by proof, rather than by finite search. The committed evidence records the exact heights and bounds for every sampled map, including inefficient witnesses.

The parent repository tree contains no AGENTS.md. A fresh local check found Node and git, but no lean/lake/elan; direct git ls-remote for upstream failed with "Could not resolve host: github.com". Therefore neither pinned upstream build nor Lean qualification of the new theorem nor repository-wide regression tests could be run. The GitHub connector is used to push this isolated stacked branch and retrieve the exact committed code for replay. Upstream remains unchanged.

## 7. Continuation: SHTUKA-TENSOR-07

- Formalize the core new theorem before expanding the research program: prove the Boolean evaluation-basis isomorphism using the invertible Kronecker product, the reduced coefficient identities (1) and (3) using a finite subset-indexed basis and the relation z(z+w)=1/w, then induction for (2) using a nonarchimedean valuation. Prove the height sum and the constant Gram pairing separately. On a Lean-capable host, begin with the pinned tensor-lab Mathlib project; do not claim full geometry from conditional arithmetic lemmas. Preserve all Lean logs, versions and full axiom audits; no sorry or custom axioms.
- Investigate the generalized uv=c lemma. Determine whether the exact weighted complement optimum is always N times a single-copy optimum when H_c<h(w), or whether choices of maximal-support coefficients enable a smaller asymptotic slope. Construct counterexamples or certify equality with all hypotheses.
- Extend the local/global example to other function fields and to arbitrary complementary output constraints on sets of sites. Keep common label permutation, weights, fixed coordinate lattices, and local determinant conditions explicit. Study whether the weighted Gram argument can give graph-based lower bounds when several pairs of sites impose conflicting transformations.
- Keep prior upstream reproducible build recipes from 01 pending; a separate geometric shtuka-descent effort must repair the graph-leg and cover specification first. The present height result needs neither that unfinished equivalence nor the absolute-shtuka theory.
- Commit tests, proof attempts and negative results; verify remote head, replay and draft PR. CPU only.

Sources: parent studies 01–05; elementary global function-field product formula, tensor-product matrix algebra and ultrametric valuation inequalities. No external arithmetic tensor comparison theorem is assumed.
