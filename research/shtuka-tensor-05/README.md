# SHTUKA-TENSOR-05 — bounded height under tensor powers and full-rank genus-one obstruction

Date 2026-12-14 (Asia/Manila). Parent: SHTUKA-TENSOR-04, edf313e366aa43484224a6d1c1a55d686e5045ee. Classical upstream: wwwourstudio/Drinfeld-Shtuka at a553d7b2a2df63d07e7cf7203872f8a6d760c01f. All statements use the fixed-coordinate-lattice, exact restriction model of 03. Status: mathematical proofs on paper; exact finite pilot PASS; Lean qualification pending. No claim about absolute shtukas, ordinary tensor complexity or novelty relative to existing height theory.

## 1. The order-three class and what its cancellation establishes

On E/F2: y^2+y=x^3, retain the notation P=(0,0), Q=(0,1), O=infinity. The divisor identities established in 04 are div(x)=P+Q-2O, div(y)=3P-3O, div(y+1)=3Q-3O. Set u=y/x, v=(y+1)/x, w=1/x. Then

    div(u)=2P-Q-O, div(v)=2Q-P-O,
    u+v=w, u*v*w=1, w^2+u*w=1/u.

The divisor class [P-Q] is nonzero (a degree-one rational function on a smooth genus-one curve is impossible) and 3(P-Q)=div(y/(y+1)). Thus its order is exactly three, even after extending constants. On F4 the coefficient Frobenius fixes P,Q,O and this class. This transport is distinct from absolute Frobenius pullback, which multiplies Cartier divisors by 2 and therefore sends the class to its negative. The latter statement follows from pulling back local equations by the square map.

For A=(x,y), B=(x,y+1), group N tensor copies at the single site. Their projective heights are each 2N, their local signed costs have divisor N(P-Q), and C_N=0 by the exact vector formula of 04. Choose k=floor((N+1)/3). The target scalar g_N=(y/(y+1))^k removes the principal part 3k(P-Q), leaving (N-3k)(P-Q) with coefficient -1, 0, or 1. This proves that the minimum degree of the positive part of the signed cost divisor after global scalar rescaling equals 0 when 3 divides N, and 1 otherwise. For the lower bound, degree zero and nonprincipality forbid a zero positive part. This is a statement about the divisor, not about the existence of constant or integral global maps.

## 2. Exact vector regularization: G_N=2 at every N>=1

Up to rational scalar, coordinate permutations and repeated coordinates, the grouped powers of A and B are

    A_N=(1,u,...,u^N), B_N=(1,v,...,v^N).

This reduction preserves the minimum height of a factor map. Extraction of distinct coordinates and replication are constant maps of height zero in both directions. A witness for the reduced vectors lifts by composing those constant maps, and a witness for the full tensor powers restricts in the reverse direction.

The function v does not lie in F2(u). At Q and O the function u has simple poles, so every nonzero rational function of u has the same valuation at Q and O (take the leading degrees of its numerator and denominator). But v has order +2 at Q and -1 at O. It follows also that w is not in F2(u), since u+v=w. No nonconstant function on E has polar divisor of degree <=1. For a rational matrix L, the degree of the pole divisor of a ratio of any two nonzero entries is at most h(L), by the product formula and coordinate-subset height bound. Consequently a witness of height 0 or 1 must be a rational scalar times a constant matrix. Such a matrix acting on A_N can only produce projective coordinate ratios in F2(u). The target includes the ratio v. Therefore G_N>=2 for every N>=1, even when the Picard obstruction has vanished.

For the matching upper bound let D_u=Q+O, D=P+Q. The functions g_N v^j, 0<=j<=N, belong to L(N D_u+D): at P they have valuation 3k-j >= -1; at Q they have valuation -3k+2j >= -N-1; at O they have valuation -j >= -N. Elsewhere there are no poles. The 2N+2 functions

    1,u,...,u^N, w,w*u,...,w*u^N

all belong to this Riemann-Roch space and are linearly independent over F2 because w is not rational in u. The divisor has degree 2N+2, so genus-one Riemann-Roch gives dimension 2N+2. They are therefore a basis. Express each g_N v^j in it, giving a matrix with all entries in span_F2{1,w}. Such a matrix has height at most deg(P+Q)=2. It maps A_N exactly to g_N B_N; absorb the scalar in the map without changing its height. This yields

    C_N=0, G_N=2, (G_N-C_N)/N=2/N -> 0.

The bounded global witness exists at *all* N, not just multiples of the class order. In particular principalization of the cost divisor does not imply zero finite-copy transformation height. The exact script constructs the coefficient matrices by reducing in F2(u)[w]/(w^2+uw+1/u); it independently evaluates selected rows using F2(x)[y]/(y^2+y+x^3). The general proof uses divisor arithmetic and Riemann-Roch; the bounded experiments alone do not establish the infinite family.

### Three-site spectator extension

Use the 4x2x2 tensor construction from 04: take the rank-two diagonal tensor and group A or B with its first site. Grouping N powers yields 2^N independent diagonal labels, with a copy of A_N or B_N in each corresponding first-site block. Repeating the vector witness in a block-diagonal map gives height 2; identities act on the other two sites. Conversely the full-mode-rank uniqueness lemma from 03 forces matching of the simple terms. A first-site block of any witness must map A_N projectively to B_N. Its height is at most the height of the full map. The vector lower bound gives G_N>=2. Local vector witnesses similarly attain the content lower bound at every place, so C_N=0. This proves the same exact amortization for genuine three-site tensors; the first site is not of full ambient rank.

## 3. A general uniform bound for equal-degree Veronese vectors

Let X be a smooth projective geometrically integral curve of genus g over a finite field k, and u,v nonconstant rational functions with pole divisors D_u,D_v both of degree d. Assume [D_v-D_u] is torsion of order m in Pic^0(X), so a rational function b has div(b)=m(D_v-D_u). Over a finite field this torsion condition holds for rational degree-zero divisor classes by finiteness of the Jacobian's rational points. The following argument also applies over other constant fields with the explicitly stated principalization hypothesis.

Choose an effective divisor D with D >= (m-1)D_v and deg(D)>2g-2+d; adding sufficiently many copies of D_u suffices. For N=qm+r, 0<=r<m, put b_N=b^q. Then for 0<=j<=N,

    div(b_N v^j)+N D_u+D
      >= (qm-j)D_v+rD_u+D >= 0.

Thus b_N v^j belongs to L(D+N D_u). We claim

    L(D+N D_u)= sum_{i=0}^N u^i L(D).

Here is a direct proof using Riemann-Roch. Set L_j=L(D+j D_u). For j>=0, L_j ∩ u L_j = u L_{j-1}. Indeed if f=u h, with h in L_j, the extra pole constraint on f adds precisely the pole divisor of u to the conditions on h; at the zeros of u it imposes no stronger condition. The degree assumption ensures nonspeciality of all D+j D_u for j>=-1. Therefore

    dim(L_j+u L_j)=2 dim L_j-dim L_{j-1}=dim L_{j+1}.

Inclusion in L_{j+1} and induction prove the claim. Expressing each target coordinate in the displayed spanning space gives a matrix with entries in L(D), of height at most deg(D). The rescaling b_N is free in the projective height model. Since h((1,u,...,u^N))=Nd=h((1,v,...,v^N)), the exact signed local aggregate vector cost is zero. Hence the global cost is bounded independently of N and its per-copy regularization vanishes.

If v is not in k(u), the same projective-ratio argument gives a lower bound equal to the k-gonality of X: any matrix below that height is a scalar times a constant matrix. This general bound concerns vectors (and the identical diagonal spectator construction), with equal degrees and fixed coordinate lattices. It does not establish uniform boundedness for arbitrary full square multi-site orbit tensors. The elliptic example achieves the sharper constant 2 using its explicit basis in section 2 rather than the larger divisor permitted by this general argument.

## 4. Full ambient rank square tensors with a fixed permutation gap

Define a=(x,y)^T, b=(x,y+1)^T, X=[a,b] with determinant x, and X'=XJ for the swap matrix J. Consider the rank-two three-site tensors

    A=a tensor b tensor a + b tensor a tensor b,
    B=b tensor a tensor a + a tensor b tensor b.

Their ordered site bases are (X,X',X) and (X',X,X); each basis is invertible over K, so all three mode ranks are two. Every restriction witness has a common term permutation. Fix the identity permutation first.

At P the columns of U_P=X diag(1/x,1) form an integral unimodular basis: both columns are integral and det U_P=1. Set S_P=U_P J U_P^(-1), an integral involution sending a to x*b and b to a/x. At Q similarly use U_Q=X diag(1,1/x), and S_Q=U_Q J U_Q^(-1). Elsewhere use

    M=[[1,0],[1/x,1]], M^2=I, M a=b, M b=a.

M is integral unimodular away from P,Q, including O. For each place choose S=S_P,S_Q or M as appropriate. The maps (S,S^(-1),I) send A to B with the identity term matching; the scalars cancel exactly. Since the source and target basis determinants have equal valuations at every site, the sum of the factor map determinant valuations for any witness to pi^d B equals 2d (multiply the scalar products from the two terms). For integral maps this sum is nonnegative, so d>=0. Thus the local cost is exactly zero at every place even with the identity matching imposed.

Globally, the first and second maps under identity matching must swap the projective lines a,b. A map of height below two cannot do this by the projective-ratio argument of section 2. Therefore the fixed-identity global cost is at least four, attained by (M,M,I) of total height four. With the swap permutation, the first two sites can use identities but the third site must swap a,b projectively. This forces height at least two and (I,I,M) attains it. Consequently

    C_id=0, G_id=4;
    C=0, G=2.

This establishes a strict genus-one local/global gap with full ambient mode rank and a fixed permutation. The local cost zero does not arise from choosing different term permutations at different places. No height-zero global witness exists even when permutations are unrestricted. It is an explicit obstruction to simultaneously globalizing integral local witnesses of the same combinatorial matching.

For grouped tensor powers of this square example, tensoring the local maps gives C_N=0. The determinant argument still bounds every local cost below by zero. Tensoring (I,I,M) gives G_N<=2N. Also G_N>=2: if every map had height below two, all would be projectively constant. The all-zero source term has a^N at sites 1 and 3; for any common permutation, its target label contains b at least once at site 1 or 3, since those two target patterns are complements. The corresponding output has a coordinate ratio v, while a^N only generates ratios in k(u). This is impossible. These bounds leave the exact square-orbit regularization unresolved. Section 2's constant bound does not by itself solve that stronger simultaneous basis-transformation problem.

## 5. Comparison of obstructions

For the diagonal P1 permutation example in 04, C_N=Ns, G_N=2Ns and the normalized gap is s. In the elliptic vector and spectator examples, C_N=0 and G_N=2, so the normalized gap vanishes. The Picard class has period three but the exact G_N is independent of this period. In the elliptic square example, a finite-copy gap survives with a fixed permutation. Its asymptotic global height is open. Each assertion applies to exact restrictions in the height model with the standard coordinate lattices; there is no implied lower bound for ordinary tensor rank.

## 6. Verification

Run node exact.mjs (Node >=18; no dependencies). The exact experiment uses rational binary-polynomial arithmetic, independently represented quadratic function fields, and leading-term valuations at P,Q,O. It checks N=1..32,48,64; every coefficient matrix and row identity in the u,w representation, and an independent subset of rows in the x,y representation; scalar divisor residuals; local square witnesses and their determinant orders; both global permutations; all 16 binary constant swap maps; the elliptic group law and Frobenius transport over F4. The height and all-N lower bounds are on-paper arguments, not empirical estimates. The compressed vector representation has N+1 coordinates rather than 2^N, justified by extraction and replication. The finite pilot does not enumerate the full higher-genus generality or solve arbitrary simultaneous local/global dense basis maps.

Parent tree had no AGENTS.md. Lean, lake, elan absent on a fresh local environment check; direct git ls-remote failed: "Could not resolve host: github.com". Upstream pinned builds, Lean formalization of the geometric arguments and the complete repo suite remain unrun. An elementary Lean candidate is included separately, with an explicit uncompiled status; it is not part of the default Lean library. The first JS submission had a parse error from a missing parenthesis, fixed before the passing commit. The study is on a stacked authorized tensor-lab branch; no upstream edits.

## 7. Continuation: SHTUKA-TENSOR-06

- Establish the exact regularized G for the full square elliptic family, or sharpen the current [2,2N] bounds. Work with a common permutation of 2^N labels and diagonal scalings subject to product constraints. Investigate which simultaneous basis maps can have bounded entrywise pole divisors. Keep all-N results separate from bounded experiments.
- Generalize the vector theorem to several rational functions / complete linear systems with a fixed number of generators. Determine what changes when height degrees differ and when the pole divisor difference is not torsion. Bound the necessary auxiliary divisor and prove effective witness sizes.
- On a Lean-capable host compile the included elementary candidate, then tackle the function-field divisor/Riemann-Roch dependencies and the exact basis argument. Run the two pinned upstream builds from 01; preserve logs, pins and failed attempts, and audit every new theorem's axioms. No sorry or custom axioms.
- Extend the exact local orbit solver from 04 to rank three/four sites with declared caps and record incompatible residue systems. Develop a global certificate format containing local permutations, unit constraints, divisor class and global maps separately. Commit tests and negative results; verify remote replay and draft PR. CPU only.

Sources: parent studies 01–04; standard Riemann-Roch theorem for smooth projective curves, product formula, finite-field Jacobian rational point finiteness and elementary elliptic group law. All deductions above state the hypotheses needed; no result from the OpenAI arithmetic tensor release or an absolute-shtuka theorem is assumed.
