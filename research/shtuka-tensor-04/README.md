# SHTUKA-TENSOR-04 — local/global gaps from term matching and a genus-one divisor

Date 2026-12-14 (Asia/Manila). Parent: SHTUKA-TENSOR-03 at 8c6d482fc315e9701ef62d1277e7f3419590fb47. Upstream classical Drinfeld shtuka source pinned at a553d7b2a2df63d07e7cf7203872f8a6d760c01f. Status: mathematical proofs on paper, exact finite pilot PASS, Lean kernel verification BLOCKED. No priority claim, no theorem about absolute shtukas or ordinary tensor rank. All costs are those of 03, with standard coordinate lattices fixed.

## 1. Full-rank diagonal tensors: exact local and global formulas

Let K be a global function field with normalized valuations v and place degrees w_v. Let l>=3 and let A=sum_j a_j e_j^(tensor l), B=sum_j b_j e_j^(tensor l) with r nonzero coefficients on each side. Both tensors have mode ranks r and ambient dimensions r at every site. The full-mode-rank uniqueness argument in 03 forces every length-r restriction witness to match the simple terms by a single permutation p, common to every site. This applies over K and each completion separately. Specifically each factor map sends e_j to lambda_ij e_{p(j)}, with product_i lambda_ij=b_{p(j)}/a_j. Conversely any such maps give a witness.

At a place v and fixed p, the signed clearing cost is exactly

    c_{v,p} = max_j [v(a_j)-v(b_{p(j)})].

Indeed for any witness, -sum_i min_j v(lambda_ij) >= max_j(-sum_i v(lambda_ij)). Put all ratios b_{p(j)}/a_j into the first factor map and use pure permutation matrices at the other sites to attain equality at every place simultaneously. (In the first map the entry in column j and row p(j) is the ratio; the remaining sites send e_j to e_{p(j)}.) Thus for the unrestricted cost,

    C(A,B) = sum_v w_v min_p c_{v,p},
    G(A,B) = min_p sum_v w_v c_{v,p}.

The local minimum is attained by sorting the two valuation lists in the same order. Proof: if x<=x' and y<=y', an inverted matching with differences x-y', x'-y has maximum at least that of x-y, x'-y'; iteratively uncross. The global minimum is a finite common assignment problem. Equality C=G holds iff one permutation attains all local minima (finite support and positive degree weights). The formula gives a complete exact solver for this subclass over any function field, irrespective of genus; it uses the full rational coefficient ratios as witnesses, not weak approximation. It also proves that a gap can occur on P1, before any nontrivial Picard group enters.

## 2. An unbounded gap on P1, persistent under tensor powers

Work over F2(t), set f=t^s(t+1)^s, g=t^s/(t+1)^s for s>=1. Take r=2 and coefficients A=(1,f), B=(1,g). Only places t,t+1,infinity matter. For both permutations the cost at infinity is zero; at t and t+1 the fixed matching costs are:

    place          identity       swap          minimum
    t                 0             s              0
    t+1              2s             s              s
    infinity          0             0              0

Therefore C=s and G=2s. The local-optimal term matching changes between t and t+1; there is no common optimum. This is an exact separation, with all tensor mode dimensions equal to two and no Picard obstruction.

For N grouped copies the coefficients are f^k and g^j with k,j Hamming weights of binary strings of length N. Every permutation matches the source term of weight N to some target of weight j. Its costs at t and t+1 sum to at least (N-j)s+(N+j)s=2Ns. Identity matching attains 2Ns globally. At t the optimal cost is 0 by identity matching, and at t+1 complementing bits attains Ns; no smaller value is possible there by considering the term with source weight N. Infinity again costs zero. Hence

    C_N=Ns,   G_N=2Ns,   (G_N-C_N)/N=s.

This is a persistent local-to-global cost gap in the exact restriction problem, distinct from the multi-cut gap of 03. It permits arbitrarily large per-copy separation. It is not a tensor-rank lower bound.

## 3. General full-rank square orbit tensors: finite local algorithm

Assume each site has dimension r and source/target tensors have r simple terms with independent factor columns X_i,Y_i in GL_r(K_v); coefficients may be absorbed into any one site's columns. For a fixed permutation p, write Y_i^p for its columns reordered by p. A restriction to pi^d B is equivalent to finding nonzero scalars lambda_ij such that

    M_i = Y_i^p diag(lambda_i1,...,lambda_ir) X_i^(-1) is integral,
    product_i lambda_ij = pi^d for every j.

This is necessary by the same uniqueness lemma and sufficient by applying the maps. Let m be coordinate content, and let D_ij=Y_i^p E_jj X_i^(-1). Integrality forces

    v(lambda_ij) >= L_ij =
      max( m(Y_i^(-1))+m(X_i), m(X_i[:,j])-m(Y_i^p[:,j]) ).

The first bound follows by recovering the diagonal from Y inverse, M and X; the second by applying M to a source column. All L_ij are finite. Write delta_i=v(det X_i)-v(det Y_i). Then sum_j v(lambda_ij)>=delta_i. For a fixed d, each exponent also satisfies

    v(lambda_ij) <= d - sum_{k != i} L_kj,
    sum_j v(lambda_ij) <= r*d - sum_{k != i} delta_k.

These are finite integer ranges. A lower bound on d is the maximum of m(A)-m(B), max_j sum_i L_ij, and ceil(sum_i delta_i/r). An upper bound is -sum_i m(Y_i^p X_i^(-1)): scale each initial factor map by a power of pi to make its content zero, which creates the indicated common clearing exponent.

Choose H=max(1, max_ij[-L_ij-m(D_ij)]). Write lambda_ij=pi^(e_ij)u_ij with unit u_ij. Integrality of the matrix depends only on the units modulo pi^H, since altering one unit by pi^H changes the relevant matrix entries by integral quantities. The residue field is finite. Enumerate each site's exponent allocations and unit classes in (O_v/pi^H)^*, retaining integral maps. Join the tables with constraints sum_i e_ij=d and product_i u_ij=1 modulo pi^H. A compatible table tuple gives an exact lift: choose representatives for all sites except the last and define its scalars as pi^d divided by the products. The last site's exponents and residues are the table ones, so integrality follows. Search d in increasing order and minimize over permutations. This is a terminating, exact local solver with potentially exponential complexity; it is not an efficient general tensor restriction algorithm. For r>2 or more than three sites use a generalized finite join. The committed implementation handles r=2, three sites and finite/infinite places of F2(t), with a small residue-size cap for the pilot. No global solver for arbitrary dense bases is claimed.

### A genuine local residue obstruction invisible to every flattening

Let pi=t^3+t+1 (an irreducible cubic), with residue alpha in F8. For g a unit use the basis

    X(g) = [[1,g],[0,pi]].

Source sites have g=(t,1,1); target sites have g'=(t^2,1,1). Both have all three flattening Smith profiles [0,2] at pi: the tensor content is zero because 1+alpha and 1+alpha^2 are nonzero, and the grouped two-site factor columns have a 2-minor of valuation one with all minors divisible by pi. Multiplication by the remaining 2x2 factor contributes another valuation one. Thus every cut budget from 02 is zero.

Suppose there were integral factor maps at d=0. The determinant formula forces each map to be unimodular (the sum of determinant valuations is zero). All source and target columns are primitive, so each lambda_ij is a unit. Identity matching requires the site congruence lambda_i1/lambda_i2=g'_i/g_i mod pi (index terms 1,2). Taking products demands product g'=product g, impossible since alpha^2 != alpha. Swap matching requires lambda_i1/lambda_i2=(g_i g'_i)^(-1) mod pi, hence product(g_i g'_i)=1, impossible since alpha^3=alpha+1 != 1. Both global permutations fail at zero budget. Budget one is feasible by taking the obvious identity matching basis maps, multiplying the first by pi, and leaving the other two identity. Therefore the exact local cost is one. The pilot independently enumerates the unit residues at both permutations, excludes d=0, constructs exact rational lifts at d=1 and verifies their full tensor coordinates.

This obstruction concerns coupled residue equations, beyond valuations of individual columns and flattenings. It is different from the global permutation mismatch in section 2.

## 4. Genuine genus-one obstruction (even without term matching)

Let E/F2 be the smooth projective cubic Y^2 Z+Y Z^2=X^3, affine y^2+y=x^3. The homogeneous partials in characteristic two are X^2,Z^2,Y^2 and have no common projective zero; the curve is smooth, geometrically integral and genus one. Its F2-points are P=(0,0), Q=(0,1), O=[0:1:0]. The only point at infinity is O. At P and Q, x is a local parameter since the derivative in y is 1. At O use u=X/Y,v=Z/Y; the relation is v+v^2=u^3, so v has order three, and x=u/v,y=1/v. Thus

    div(x)=P+Q-2O,
    div(y)=3P-3O,
    div(y+1)=3Q-3O.

Take one-site column vectors A=(x,y)^T and B=(x,y+1)^T. The content divisor of A is P-3O, that of B is Q-3O. Away from P,Q,O the coordinate x is a unit, and both y and y+1 are regular. For vectors any local map has c_v>=m_v(A)-m_v(B), and choosing a coordinate of A with minimal valuation and sending it to B divided by that coordinate attains the bound. Hence

    D_c = P-Q,    C=0,    h(A)=h(B)=2.

The divisor P-Q is not principal. An elementary proof: the smooth affine coordinate ring is the ring of functions regular off O; its elements have unique reduced form a(x)+b(x)y with polynomials a,b. Their pole orders at O are respectively 2 deg(a) and 2 deg(b)+3, different parities, so no leading cancellation occurs. The space L(2O) is span{1,x}. If div(f)=P-Q, then div(f*x)=2P-2O, so f*x belongs to L(2O) and vanishes at P. It would be a nonzero multiple of x, which has order one at P, contradiction. The same elementary pole argument shows no nonconstant function has a polar divisor of degree one: a single simple pole must be at O,P or Q. At O the reduced form excludes it. At P or Q multiply by x; the result is in L(2O) and vanishes at the other finite rational point, so it is a multiple of x and the function was constant.

Target scalar rescaling changes D_c by a principal divisor. Its degree is zero. The minimum degree of its positive part across all scalar representatives is one, attained by P-Q; zero would require it to be principal. This is the precise genus-dependent failure of the P1 scalar-concentration result of 03.

### Exact global map height, G=2

For any nonzero rational coordinate matrix M, each ratio of two nonzero entries has pole degree <=h(M), by applying the content height formula to just those entries. If h(M)<=1, every such ratio is constant by the preceding no-simple-pole argument. Thus M is a rational scalar times a constant matrix. A constant matrix with projective image B from A cannot have rank one, since the two coordinates of B have nonconstant ratio. An invertible constant matrix preserves content at every place, so a global scalar factor would need divisor Q-P, impossible. The exact exhaustive binary 2x2 constant-matrix test is an independent check of this claim. Hence every global witness has height at least two. The explicit map

    M = [[1,0],[1/x,1]],    M A=B

has height two (1/x has simple poles at P,Q), proving G=2. This produces C=0<G=2 without any ambiguity of term permutations. The obstruction includes the genus-one gonality bound, not merely an arbitrary choice of local lifts.

To retain a genuine three-site tensor example, tensor these vectors with the rank-two diagonal tensor, grouping the vector into its first site. The resulting tensors have shape 4x2x2 and mode ranks (2,2,2); their first site has extra ambient dimensions. The local content lower bound is attained by block-diagonal repetition of the local vector map at the first site and identities elsewhere. Globally block-diagonal repetition of M gives height two. Conversely term uniqueness implies a matching of the two diagonal labels. A first-site 2x2 block must send A projectively to B (look at the matched target block of the image of one source factor). Its height is at most the height of the whole first-site map, by coordinate subset and product formula; scalar normalization does not change it. Hence any global witness costs at least two, and the tensor version also has C=0,G=2. This argument does not assert a genus obstruction for full ambient square bases; the diagonal example of section 2 supplies that different case over P1.

The pilot checks the cubic relation via exact series at P,Q,O, the coordinate map identity in the function field, all 16 constant matrices, the monomial certificate for L(2O), and the 16 coordinates of the block-diagonal tensor witness. Its F4 point enumeration also checks the involution under coefficient Frobenius. We do not infer a Picard-group computation over extensions from this finite point list. The geometric arguments use the smoothness and function-field facts above, not merely the finite experiments.

## 5. Reproduction and status

Run node exact.mjs (Node >=18; no dependencies). The code uses exact binary-polynomial rational arithmetic with BigInt, 600 deterministic seeded diagonal problems of ranks 2,3,4 with support t,t+1,t^2+t+1,infinity, full permutation enumeration, and all permutations for grouped powers N=1,2,3 at s=1,2,4,10. It checks the sorted local formula independently against enumeration, the chosen global ratio witnesses and the product formula. The general local solver tests two permutations at three rational places and the two residue-obstruction cases at the degree-three place, using finite residue enumeration and exact rational witness lifts. The genus-one calculation uses F2(x)[y]/(y^2+y+x^3), with rational denominators in x for the explicit witness; valuations of x,y,y+1 are justified by the displayed local expansions and divisor argument. No random statistical inference or performance claim.

AGENTS.md absent in the inspected parent tree. The study is isolated on a stacked branch, upstream unchanged. A fresh local environment check found Node and git, no lean/lake/elan, and git ls-remote failed with "Could not resolve host: github.com". Thus independent upstream compilation, all Lean theorem checks and repository-wide regression tests remain unrun. The pinned build scripts from 01 remain outstanding. The new self-contained pilot is executed in V8, with remote committed code replay required before handoff. The mathematical arguments remain outside Lean qualification; finite tests are not general proofs.

## 6. Continuation: SHTUKA-TENSOR-05

1. Formalize the uniqueness-based diagonal matching theorem and its persistent gap. Start with permutations of finite types, the uncrossing lemma, signed valuations and the max-sum inequality; build a Lean proof of the N-copy lower bound using the all-ones term. Run both upstream pinned builds from 01, preserve failure logs, and audit axioms. No sorry or custom axioms.
2. Formalize the finite local orbit solver correctness, particularly the uniform H precision bound and exact lifting, and add a proof of the F8 residue obstruction with the equal cut Smith profiles. Extend independent enumeration to rank three and four sites only with explicit caps; retain negative results.
3. Study global matching and height of the unique-term stabilizer for dense square orbit tensors, with fixed permutations. Separate permutation obstruction, unit compatibility, divisor-class obstruction and actual global-map height. Seek full ambient rank square examples over genus one with a fixed permutation and a strict local/global gap. No claim of that stronger result here.
4. For tensor-power regularization, quantify how Picard obstructions can disappear under multiplication of torsion classes versus persistence of the permutation obstruction. In the example E(F2), show explicitly what happens to D_c=P-Q under scaling, powers, and transport; do not conclude the behavior of G from divisor degree alone. Compare with geometric descent for classical shtukas only after spelling out the lattice and allowable gauge maps.
5. Commit proof attempts, exact code, evidence, negative results; verify remote head and replay, open a stacked draft PR. CPU only.

References: SHTUKA-TENSOR-01/02/03; standard Smith normal form, product formula and smooth plane cubic geometry. Classical upstream https://github.com/wwwourstudio/Drinfeld-Shtuka/tree/a553d7b2a2df63d07e7cf7203872f8a6d760c01f. Motivation: the OpenAI arithmetic tensor geometry release, https://github.com/openai/math/blob/main/history.md#december-12-2026; no result from it is assumed here.
