# SHTUKA-TENSOR-03: global height budgets and a strict asymptotic cut gap

Date 2026-12-13. Parent: 02 (e157fc899d2116303a5954769e345e2d431e964b). Classical Drinfeld shtuka upstream remains pinned to a553d7b2a2df63d07e7cf7203872f8a6d760c01f. Status: exact reproducible finite-field/function-field pilot PASS; mathematical proofs below are on paper, Lean unverified. No priority claim. This is a fixed-coordinate-lattice cost model on a function field, not a theorem about absolute shtukas or a bound on ordinary arithmetic tensor rank.

## 1. A signed adelic cost

Let K=F_q(X) for a smooth projective geometrically integral curve over F_q, v its closed-point normalized valuations, w_v=[k(v):F_q]. Fix finite-dimensional K-vector spaces with bases at each tensor site, and use their standard integral lattices at each v. A,B are nonzero coordinate tensors in possibly different site dimensions, with the same number of sites. They need not be integral at every v. A restriction is B=(tensor_i L_i)A with K-linear factor maps. Define m_v(C)=min valuation of the nonzero coordinates of C, including matrices, and h(C)=-sum_v w_v m_v(C). For C nonzero, the sum is finite, h(C)>=0 (compare m_v to any fixed nonzero coordinate and use the product formula), and h(gC)=h(C) for g in K*. In this fixed-basis convention h is the projective coordinate height.

For a local restriction over K_v define

    c_v(A,B) = min {d in Z : pi_v^d B=(tensor_i U_i) A, all U_i integral}.

Set it to infinity if no local fraction-field restriction exists. This signed version of the budget in 02 allows negative d. The minimum is independent of the choice of uniformizer because units can be absorbed in one factor map. Clearing denominators gives a candidate integer whenever a field witness exists; the lower bound c_v>=m_v(A)-m_v(B) follows by comparing coordinate contents of both sides, so the finite minimum is attained.

Equivalently,

    c_v(A,B) = min over local witnesses L of -sum_i m_v(L_i).

Indeed normalize each L_i by pi^(-m_v(L_i)) to give integral maps and the clearing exponent -sum_i m_v(L_i). Conversely a witness with exponent d can be converted to a fraction-field witness by dividing one map by pi^d; its cost is at most d. The maps are nonzero because B is nonzero. This is a content or entrywise pole measure; it is not an operator norm for arbitrary metrics.

Restrict the following finite global theory to K-admissible pairs, i.e. with a global K-witness. Outside finitely many places A,B are primitive integral and some fixed global witness is integral. The two bounds give c_v=0 there. Write

    C(A,B) = sum_v w_v c_v(A,B),
    G(A,B) = min over global witnesses L of sum_i h(L_i).

The second minimum exists because heights are nonnegative integers. Every global witness has local cost at least c_v at every place, hence

    h(B)-h(A) <= C(A,B) <= G(A,B).

Both C and G are invariant under independent nonzero global scalar rescalings of A and B. For C, c_v(gA,hB)=c_v(A,B)+v(g)-v(h); sum and apply the product formula. For G rescale one map by h/g and use height invariance. The local cost obeys the triangle inequality (compose integral witnesses and add exponents) and is subadditive under grouped tensor products (tensor the maps). The finite C inherits both inequalities. G obeys both as well: content of a product of matrices is at least the sum of contents, and content of a Kronecker product is exactly their sum. Thus h(MN)<=h(M)+h(N) for nonzero product and h(M tensor N)=h(M)+h(N). These are cost inequalities, not Strassen spectral points.

C can be negative: a one-site vector A=(t,1) over F2(t) restricts to B=1. At infinity select t, so c_infty=-1, attaining the content bound. At finite places select 1, giving c_v=0. Thus C=-1, G=0 (constant projection). This example prevents calling the signed global sum a nonnegative metric. G>=0; max(C,0) remains a lower bound and subadditive. On P1, for the divisor D_c=sum_v c_v[v], scaling target by g changes D_c to D_c-div(g). With standard affine coordinate t choose g=product over monic irreducible p of p(t)^c_p, allowing negative powers. It kills all finite coefficients and leaves deg(D_c) at infinity. Consequently the minimum over global scalar choices of the weighted positive part of D_c is max(C,0): the lower bound follows from its degree, the chosen scalar attains it. This scalar redistribution does not construct a simultaneous optimum of local map witnesses. On a general curve the divisor class can obstruct concentration at a chosen place; no analogous equality is claimed here without hypotheses.

## 2. Exact local cost from a full-rank diagonal source

Let the source be the r-term diagonal tensor D_r=sum_{i=1}^r e_i^(tensor l), l>=3. Suppose B=sum_{i=1}^r B_i with each B_i nonzero and simple, and the r factor vectors in *each* site are linearly independent over K. The r full simple summands B_i, as tensors, are unique up to permutation, over K and any field extension. Proof: group sites into three groups (for l>3, use the last l-2 sites as the third group). The first two factor sets and the grouped third set are independent. The image of the third-mode dual flattening is the r-dimensional span of the first-two-site rank-one matrices. In the bases formed by their independent factor vectors, this is a diagonal matrix space, whose only nonzero rank-one lines are its r coordinate lines. Any other length-r decomposition must have independent factor sets by the flattening ranks, so uses exactly those lines. Applying the dual basis on this matrix space uniquely recovers the corresponding third-group vector and hence each full simple summand. Any length-r witness from D_r has exactly r summands (no zero terms because a cut rank is r).

A nonzero simple tensor C over K_v is a tensor product of integral factor vectors iff m_v(C)>=0. Necessity is immediate; for sufficiency normalize each factor vector to have content zero and put the remaining scalar, whose valuation is m_v(C), into one factor. The contents add exactly for outer products. By uniqueness, a restriction from D_r to pi^d B requires all scaled B_i integral, and if they are, the integral factor vectors can be used as the columns of the factor maps. Therefore

    c_v(D_r,B) = max_i (-m_v(B_i)).

This formula is exact for the stated full-multilinear-rank, length-r class. It does not apply to tensors with slack in source rank, arbitrary rank decompositions or degenerations without an exact decomposition. The same proof applies when target site dimensions exceed r and the factor vectors are independent.

## 3. Explicit family with a strict gap that survives powers

Over F2(t), for any nonzero f and number of sites l>=3, set

    W_l(f) = ((e0+f e1)^(tensor l) + e0^(tensor l))/f.

In characteristic two its all-zero coordinate is zero and every bitstring of weight j>=1 has coefficient f^(j-1). Its exact rank-two decomposition is full in every mode (det of the two factors e0,e0+f e1 is f). Section 2 applies to D_2 -> W_l(f).

For any place put m=v(f). The two term contents are -m and -m+l*min(0,m). Thus

    c_v = max(m,-(l-1)m).

For every nontrivial flattening the source Smith profile is [0,0]. The target rank is exactly two: upper bound by the displayed decomposition, lower bound by the 2x2 minor on zero and one single occupied site on each side, [[0,1],[1,f]], of determinant 1 in char 2. Its minimum coordinate valuation is min(0,(l-1)m). For an arbitrary rational matrix, the integral restriction budget from a unit diagonal rank-r source is exactly minus the minimal entry valuation when generic rank is <=r: scale to an integral matrix and use Smith factorization (02); necessity is entrywise integrality. Consequently every cut, and their maximum, yields

    cut_v = max(0,-(l-1)m).

The gap at zeros of f equals v(f), and at poles it is zero. In particular for f=t^s at the place t=0 every cut is already feasible at d=0; the true required exponent is exactly s, for arbitrarily large s. At s=1, reduction mod t is the three-site W tensor when l=3; its rank three also proves the zero-budget obstruction. For arbitrary s the term uniqueness proof is essential.

Let D=deg(div_0(f))=deg(div_infty(f)); for coprime polynomials P,Q on P1 this is max(deg P,deg Q). Summing gives

    C(D_2,W_l(f)) = l*D,
    summed max-cut lower bound = h(W_l(f)) = (l-1)*D,
    global gap = D.

Moreover G=C exactly, because the following *single global witness* attains every local optimum simultaneously. Use factor-map columns (f^-1 e0, f^-1(e0+f e1)) at the first site and (e0,e0+f e1) at every other site. The first matrix has height D (its poles come from zeros of f); the other l-1 matrices each have height D (poles of f). Their entrywise local costs sum to c_v, including infinity. G therefore equals lD. This establishes sharpness for this family, not for arbitrary pairs.

Grouped tensor powers preserve the gap. For N copies, D_2^(tensor N) identifies with D_(2^N) by grouping equal sites. Each target site has 2^N independent factor vectors obtained by tensoring the independent original pairs. All 2^N full simple summands are unique, and the minimum content among them is N times the original minimum (choose the minimum in each copy). The exact local budget is N*c_v, hence C_N=N*l*D. The Kronecker product of the displayed global maps attains G_N=C_N. Each cut has rank 2^N and minimum entry valuation N*min(0,(l-1)m), so summed max-cut bound is N*(l-1)*D. This gives a strict per-copy gap D at every N when f is nonconstant. It concerns exact restrictions with entrywise height and equal diagonal source rank. Ordinary asymptotic rank and border rank allow different resource models; no new bounds for them follow.

## 4. Local infinity, precision and Frobenius controls

(a) Infinite budget despite feasible cuts. For the multiplication tensor of F4 over F2 from 01, over an arbitrary characteristic-two field F the multiplication algebra is F[u]/(u^2+u+1). If the polynomial is irreducible, every nonzero multiplication map is invertible. A rank-two decomposition would have independent first-mode linear forms, so a nonzero input annihilates one form and has multiplication rank at most one, contradiction. Rank at most three follows by the usual three products (u=x0*y0, v=x1*y1, w=(x0+x1)*(y0+y1), output u+v,w+u). If the polynomial splits, distinct roots give the product algebra F x F, and rank is two. All flattenings have rank two in either case.

Over F2(t) the polynomial stays irreducible (the algebraic constants in a rational function field are F2; equivalently a nonconstant rational function cannot solve this constant polynomial). Thus D_2 cannot restrict to the multiplication tensor over K at any finite budget, although every cut has budget zero at every place. At a completion of a degree-d place the polynomial splits iff d is even: roots in the residue field F_(2^d) lift by Hensel's lemma since the derivative is 1, and any root is integral with unit valuation and reduces to a root. In the split case the constant multiplication tensor has an integral rank-two decomposition, using the two simple roots and a unit Vandermonde inverse, so c_v=0 by the content bound. At odd-degree places c_v=infinity. These local statements lie outside the finite C/G theory of K-admissible pairs. The exact pilot counts roots in every irreducible residue field of degrees 1 through 5.

(b) Truncation is an independent test, not a universal verifier. Enumerate every rank-one tensor (including zero) over F2[t]/(t^h), h=1,2,3. A target is a sum of two iff it is the XOR of two members of this set. For s=1..4 and d=0..s test t^d W_3(t^s) reduced modulo t^h. At h=3, s=2,d=1 is impossible, independently confirming a positive suboptimal budget obstruction. At low precision some d<s look feasible even though the exact rational restriction is impossible, so a passing truncated-ring test is only a necessary condition. The evidence retains those false-feasible cases.

(c) Opposite Frobenius legs. For X=P1 over F4 with base F2, the two distinct linear factors t-alpha,t-alpha^2 are swapped by coefficient squaring, hence f=(t-alpha)/(t-alpha^2) obeys sigma(f)f=1. In the rank-two example of 02 a one-step map diag(f,1) has absolute signed Smith length two across the two legs, but the twisted two-step product is identity with length zero. The new pilot independently verifies the coefficient conjugation and product identity over F4. Under a field automorphism preserving place degrees and transporting the fixed coordinate lattices, c_{sigma(v)}(sigma A,sigma B)=c_v(A,B) (use transported witnesses and inverse automorphism); C and G are invariant. The cost triangle inequality allows cancellation. This is a precise function-field transport property, not a claim that every shtuka has a global trivialization or that arbitrary integral lattice choices are equivalent.

## 5. Evidence and reproducibility

Run node exact.mjs (Node >=18, standard library only). All polynomial and rational field arithmetic is exact (BigInt bit-packed polynomials over F2, reduced fractions). Finite places are enumerated using trial-division irreducibility, infinity by degree difference. The domain includes every coprime ordered pair of nonzero binary polynomials of degree <=4 and l=3,4,5. For every case the code reconstructs the full tensor from the global maps, verifies a determinant-one minor on each cut, evaluates actual term and factor matrix valuations, compares against the exact formula, checks product formula and scalar shifts, and cancels the finite coefficients of the signed cost divisor. Additional grouped tensor power checks explicitly sum all 2^N terms coordinatewise for N=2,3 with three choices of f. The independent finite-precision rank-one enumeration and residue field splitting tests are separate from the rational formula.

The evidence JSON is a finite test result. The arguments in sections 1–4 are mathematical proofs on paper; the experiments do not prove universal statements. No Lean kernel verification has been performed: lean/lake/elan are absent and a fresh git ls-remote in the sandbox failed with "Could not resolve host: github.com". The two pinned upstream recipes in 01 remain pending. The parent tree has no AGENTS.md. Work is isolated on a stacked branch in the authorized tensor-lab repository; upstream unchanged. No repository-wide regression suite was run; only the new self-contained exact pilot and replay are qualified.

## 6. Continuation: SHTUKA-TENSOR-04

1. Run both pinned upstream Lean builds and capture lockfiles and full axiom closure before modifying upstream. On the existing tensor-lab Lean project, formalize 02's DVR factorization preorder and 03's uniqueness lemma (start with r=2, l=3 using a rank-one line in a 2x2 diagonal space); prove the exact local cost theorem and W_l(t^s) example. Keep any blocked API work, no sorry or custom axioms.
2. Generalize from diagonal source to two full-mode-rank orbit tensors. For a permutation matching their unique terms, local maps must map the factor columns up to scalar multipliers whose product per term is prescribed. At each site integrality imposes coupled matrix-entry valuation constraints after inverse source bases; derive a necessary/sufficient finite search or optimization method. Compare true global factor-map height to sum of local minima. Find a positive local/global gap or prove equality under explicit weak-approximation conditions; don't assume one.
3. Compare height budgets on higher-genus function fields. Make divisor-class obstruction explicit (principal divisor degree zero is necessary, not sufficient for prescribed support). Test genus-one small fields with nonprincipal degree-zero divisors and transported Frobenius orbits. Track all fixed-lattice assumptions. Do not identify these costs with scalar-invariant spectral points or infer arithmetic tensor complexity bounds without a separate theorem.
4. Push a separate branch from the verified current head with scripts and negative results, remote replay, kernel test status and draft PR. CPU only.

Sources: parent studies 01 and 02; elementary Smith normal form, product formula for global function fields, Hensel's lemma. The broader motivation is OpenAI's December 12 arithmetic tensor release (https://github.com/openai/math/blob/main/history.md#december-12-2026); no theorem from that release is used in the proofs above. Classical upstream: https://github.com/wwwourstudio/Drinfeld-Shtuka/tree/a553d7b2a2df63d07e7cf7203872f8a6d760c01f.
