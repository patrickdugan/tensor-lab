# Arithmetic height of exact tensor transformations: local costs, descent and Frobenius regularization

Research manuscript draft, SHTUKA-TENSOR-01–11. The statements here are deductions in a specified projective-height resource model. The accompanying study reports contain explicit certificates, full proofs of the main claims, and the verification record. This is an internal research draft; priority and a literature survey remain to be established.

## Abstract

We study exact local-factor tensor transformations over global function fields with a fixed choice of coordinate lattices. Integral restriction over a discrete valuation ring gives a complete one-cut preorder in terms of Smith exponents. For higher-order tensors, local flattening costs can underestimate the transformation cost by arbitrarily large amounts, including after tensor-power regularization. A second separation arises between the sum of optimal local clearing costs and the minimum projective height of a single global witness. Explicit diagonal and elliptic examples demonstrate persistent gaps even with common term matching. For weighted complement maps, we prove exact additivity over rational function fields of characteristic two. On an elliptic curve over F2, one family becomes cheaper after constant-field descent, and a geometrically stable plane kernel gives a distinct strict subadditivity example controlled by absolute Frobenius. Its exact finite-power cost is determined. An explicit Hasse expansion reduces its minimal-slope descent problem to the kernel of a nilpotent operator whose Jordan blocks all have length four, giving exact dimensions at every tensor power. These results concern arithmetic transformation height; they make no assertion about ordinary asymptotic rank.

## 1. Definitions and conventions

Let K=k(X) be the function field of a smooth projective geometrically integral curve over a finite field k. At a closed point p let v_p be the normalized valuation and w_p the residue-field degree. Fix bases of the coordinate spaces. For a nonzero coordinate vector, tensor or matrix A let m_p(A) be the least valuation of its nonzero entries. Define

    h(A)=-sum_p w_p m_p(A).

By the product formula this is nonnegative and invariant under nonzero rational scalar multiplication. For any nonzero entry a of A, it equals sum_p w_p(v_p(a)-m_p(A)). Thus one may compare heights of coordinate subsets by selecting the same entry. Heights are additive under tensor products. For nonzero matrix products, h(AB)<=h(A)+h(B), since each entry valuation is bounded below by the sum of the minimum entry valuations.

For a pair of nonzero tensors A,B with a global exact restriction witness, define local signed clearing cost

    c_p(A,B)=min {d in Z: pi_p^d B=(tensor_i U_i) A, U_i integral},

with the equality over the local fraction field. Define

    C(A,B)=sum_p w_p c_p(A,B),
    G(A,B)=min {sum_i h(L_i): B=(tensor_i L_i)A over K}.

If no local witness exists the corresponding cost is infinite; we restrict finite global comparisons to globally admissible pairs. Equivalently c_p minimizes -sum_i m_p(L_i) over local exact field witnesses. Normalize the local maps by their minimum valuations to see this equivalence. It gives

    h(B)-h(A) <= C(A,B) <= G(A,B).

The left inequality follows from local coordinate contents, and the right from evaluating any single global witness at all places. Signed C need not be nonnegative. Both C and G are invariant under independent rational rescalings of source and target (for C use the product formula), and both are subadditive under composition and tensor products. G is always nonnegative. The costs depend on the fixed coordinate lattices and do not define an ordinary field-restriction monotone without a height resource.

## 2. Integral restriction and a multi-cut obstruction

Over a DVR with uniformizer pi, let a_1<=...<=a_r and b_1<=...<=b_s be the finite Smith exponents of two integral matrices. The target B is U A V with integral U,V exactly when s<=r and b_i>=a_i for i<=s. Indeed the minimum number of generators of the image modulo pi^n is # {i:a_i<n}; it cannot increase under taking a submodule and then a quotient over the local principal ring. This gives the necessary componentwise inequalities. Sufficiency follows by discarding unwanted coordinates and scaling the retained Smith diagonal entries. Thus the least nonnegative clearing exponent for pi^d B=U A V is max(0,max_{i<=s}(a_i-b_i)), with infinity when the target rank is too large. The empty target has cost zero.

The Smith polynomial P_A(z)=sum_i z^{a_i} is additive under direct sum, multiplicative under Kronecker product, and nonincreasing under integral restriction for 0<=z<=1. It measures generic and residue ranks at z=1 and z=0 and torsion length by its derivative at z=1. Each tensor cut supplies one such monotone. These one-cut restrictions are complete for matrices, but coupled tensor factor maps impose more conditions.

For l>=3 let D_2 be the rank-two diagonal tensor and over F2(t) consider

    W_l(f)=((e0+f e1)^(tensor l)+e0^(tensor l))/f,

with f nonconstant. Its rank-two decomposition has independent columns at every site. The full simple terms of any such length-r full-mode-rank decomposition are unique up to permutation: grouping sites into three groups, the image of a dual flattening is a diagonal matrix space in the two remaining bases. Its only nonzero rank-one lines are its r coordinate lines. The third-group vector of each term is recovered by the dual basis. This proves the uniqueness assertion also over completions.

A simple tensor can be written as a tensor product of integral vectors iff its coordinate content is nonnegative, since one may normalize every factor vector and absorb the remaining integral scalar in one factor. Consequently, from the unit diagonal tensor the exact local cost equals minus the least content among the unique full simple terms. With m=v_p(f), for this example that cost is max(m,-(l-1)m). Every cut of the target has rank two (a 2x2 minor of determinant one) and minimum entry valuation min(0,(l-1)m), giving cut cost max(0,-(l-1)m). Let D be the degree of the poles of f. The product formula gives C=lD and summed max-cut cost (l-1)D. A single global witness using columns f^-1 e0,f^-1(e0+f e1) at one site and e0,e0+f e1 elsewhere has total height lD, so G=C. Tensoring the unique terms proves the exact corresponding costs NlD and N(l-1)D for grouped N powers. The gap per copy D is unbounded.

Two further cautions: ordinary tensor rank can decrease under extension of constants (the F4 multiplication tensor has rank three over F2 and two over F4, with all three cut ranks two). Also scalar invariance and unrestricted integral-local-map monotonicity together imply ordinary fraction-field restriction monotonicity by clearing denominators. Matrices of equal generic rank then become mutually comparable, erasing all Smith information. The height-sensitive resource model is necessary to retain these distinctions.

Full proofs and exact witnesses: ../shtuka-tensor-01, ../shtuka-tensor-02, ../shtuka-tensor-03.

## 3. A global matching barrier

For full-mode-rank diagonal tensors with coefficients a_j,b_j at l>=3 sites, every exact witness matches simple terms by a common permutation p. Factor maps are monomial in the site bases; their term weights multiply to b_{p(j)}/a_j. For a fixed permutation,

    c_{v,p}=max_j(v(a_j)-v(b_{p(j)})).

The lower bound is the sum-of-minimum-valuations inequality; put all coefficient ratios in one factor map to attain the bound at every place simultaneously for that permutation. Therefore

    C=sum_v deg(v) min_p c_{v,p},
    G=min_p sum_v deg(v)c_{v,p}.

Local optimal matching can be achieved by sorting both valuation lists in the same order, by the usual uncrossing inequality for the maximum of two differences. Equality C=G is equivalent to a common minimizer across all places.

On P1 take two coefficients (1,f) and (1,g), where f=t^s(t+1)^s and g=t^s/(t+1)^s. At t=0 the identity matching is optimal with cost zero, at t=1 the swap is optimal with cost s, and infinity costs zero. The two global assignments both cost 2s. At grouped power N, term coefficients are f^k,g^j with k,j Hamming weights. Considering the term with k=N gives a lower bound 2Ns on the combined t=0,t=1 cost for every global permutation; the local optimal permutations are the identity and bit complement, giving C_N=Ns. Identity attains G_N=2Ns. Thus this local/global gap persists extensively over the rational curve.

Full proof and finite assignment solver: ../shtuka-tensor-04.

## 4. Elliptic vector descent, fixed matching and a persistent global square obstruction

On E/F2:y^2+y=x^3 let P=(0,0), Q=(0,1), O=infinity. The divisors are div(x)=P+Q-2O, div(y)=3P-3O, div(y+1)=3Q-3O. Let a=(x,y)^T and b=(x,y+1)^T. The signed local vector cost divisor is P-Q, of degree zero and exact class order three. Every vector local cost equals the source-target content difference by projecting onto a source coordinate with least valuation. A global map

    M=[[1,0],[1/x,1]]

sends a to b and has height two. A matrix of height below two is projectively constant because ratios of entries have pole degree at most its height, and E has no nonconstant function of pole degree one. A constant invertible matrix preserves local contents and therefore cannot send a projectively to b, since P-Q is nonprincipal. A constant rank-one map cannot produce b's nonconstant ratio. Thus C=0,G=2.

For grouped vector powers the exact G_N stays two. To see the upper bound put u=y/x, v=(y+1)/x, w=1/x. The reduced coordinate vectors are (1,u,...,u^N) and (1,v,...,v^N); extracting or replicating repeated coordinates uses constant maps. A scalar (y/(y+1))^k with k=floor((N+1)/3) puts all target coordinates in the Riemann-Roch space L(N(Q+O)+P+Q). Its basis is {u^i,wu^i:0<=i<=N}, by the degree and the fact that w is not in F2(u) (compare valuations of v at the two simple poles Q,O of u). This gives a map with entries in span{1,w}, hence height at most two. For the lower bound, projectively constant maps can only produce coordinate ratios in F2(u), which does not contain v. The same argument extends to diagonal spectator tensors. The regularized gap per copy vanishes.

In contrast, let A=a tensor b tensor a+b tensor a tensor b and B=b tensor a tensor a+a tensor b tensor b. Both have full ambient mode rank. Local integral maps for the identity matching exist: at P normalize a by 1/x, at Q normalize b by 1/x, use the resulting integral unimodular basis to conjugate the swap, and take that swap and its inverse at sites one and two. Elsewhere use M and its inverse. This tensorizes, giving C_N=0; the determinant sum of factor maps for a clearing exponent d is 2^N d, so no negative local cost is possible.

For the global lower bound use normalized columns Z=[[1,1],[u,v]], now with u+v=w,uv=1/w. The weighted complement problem requires L Z^tensor N=Z^tensor N J^tensor N D for arbitrary nonzero diagonal weights. Its exact cost is Nh(w)=2N. Here is the interpolation proof. Expand the first-row weight as a sum of reduced square-free monomials sum_T a_T z_T, with z_i^2+w z_i+1/w=0. The remaining rows are its products with prod_{i in S}(z_i+w). The coefficient of the empty monomial in row T is sum_{U subset T} a_U w^(|T|-2|U|). At a zero of w of order e>0, induction shows v(a_T)>=m_v(L)+|T|e. Choose a nonzero coefficient with maximal support T; the coefficient of z_T in row complement(T) is a_T w^(N-|T|). At a pole of w this gives v(a_T)-m_v(L)>=(N-|T|)(-v(w)). Summing the contributions from zeros and poles with the same a_T in the height formula proves h(L)>=Nh(w). The unweighted shear M^tensor N attains it.

To remove arbitrary common label permutations, note Z^T J Z=wJ and hence Z_N^T J_N Z_N=w^N J_N. If two maps with the same input columns send label s to complementary output labels comp(p(s)),p(s), then J_N L_1^T J_N L_3 is a weighted complement. This follows by pairing the output columns, which gives a diagonal matrix of the products of their weights. Its height is at most h(L_1)+h(L_3). Applying this to sites one and three of A,B proves G_N>=2N; choosing the simultaneous complement permutation and putting M^tensor N at site three attains equality. The fixed identity matching requires two weighted complements, so its exact global cost is 4N. Hence even a common locally optimal matching does not guarantee a globally optimal integral witness, and the height obstruction persists.

Full proofs: ../shtuka-tensor-04, ../shtuka-tensor-05, ../shtuka-tensor-06.

## 5. Weighted complements over rational function fields: exact additivity

For arbitrary distinct nonzero u,v over k(t) in characteristic two, put w=u+v,c=uv. A one-copy weighted complement has coefficient triple (a,b,d), d=wa+cb, with matrix [[a,b],[d,a]] and weights a+bu,a+bv. Write beta_N for the minimum invertible complement height at N grouped copies.

Clear denominators of the primitive plane relation and let M be the kernel over k[t] of the resulting primitive row. It is a free rank-two direct summand of k[t]^3. Choose a basis F1,F2 with independent leading coefficient vectors and degrees d1<=d2, by repeatedly canceling the leading term of one generator using the other (Euclidean degree reduction). Every polynomial linear combination has degree equal to the maximum of the coefficient degrees plus these basis degrees. A primitive polynomial representative has projective height equal to its degree. Direct-summand saturation and leading-coefficient independence persist under tensor products, so the tensor basis gives the same predictable-degree formula with each term degree a sum of its site degrees.

If F1 is invertible (both weights nonzero), F1^tensor N attains Nd1, which is also the degree lower bound. If F1 has a zero weight at label e, the all-e label forces a nonzero coefficient of F2^tensor N, hence height at least Nd2. F2 or F1+F2 has full weights and degree d2, attaining the bound by tensoring. Therefore

    beta_N=N beta_1.

The algorithm uses only a rank-two polynomial basis. The nonzero but singular relaxation can be much smaller. For u=t^a,v=t^b with b>=2a>=2, beta_1=b-a and the minimum nonzero triple degree is min(2a,b-a). At degrees below b-a, the third coordinate t^a A+t^b(A+t^a B) forces A=t^a B, giving a zero weight; at b-a the explicit triple (t^(b-a)+1,t^(b-2a),t^a) attains full weights. The relaxed gap is arbitrarily large for b>3a.

A separate multi-site limitation is that individual weighted complements do not enforce the product of term weights. For u=t,v=t/(t+1), beta_N=0 (the constant upper triangular shear swaps column lines with weights (1+t,1/(1+t))). But for an l-site rank-two orbit with k target orientations complemented, the exact full restriction costs are C_N=G_N=2N min(k,l-k). At t=1 use the all-u input label, at infinity the all-v input label: each local integral witness must supply at least N min(k,l-k) units of valuation when the term products are constrained. At other places the determinant sum enforces nonnegative cost. The unweighted shear on the minority orientation attains these bounds. Thus beta_N alone need not give the global optimum for a multi-site transformation.

Full proofs: ../shtuka-tensor-07, ../shtuka-tensor-09.

## 6. Higher genus: strict subadditivity from two mechanisms

On E/F2, take u=x,v=1+y/x^2. The plane kernel S has degree -4. The three degree-two rational divisor classes exhaust all possible height<=2 coefficient triples, and exact binary coefficient systems in their Riemann-Roch bases have zero kernels. At height three, (1+y,1+x+y,1+x) is a full-weight witness. Extending constants to F4 yields explicit independent full-weight triples of height two whose saturated lines both have degree -2; their nonzero determinant in degree zero makes the direct sum equal S_F4. Projection of any line in a tensor power to a split summand proves beta_N>=2N. Exact size-two and size-three full-weight witnesses attain four and six; tensoring covers every N>=2. Thus beta_1=3 and beta_N=2N for N>=2. This is a constant-field descent obstruction. An exhaustive enumeration of all 18 degree-two rational functions on E/F2 gives 153 pairs, and 36 have this exact cost law, with the splitting lines and all required witness certificates verified individually.

The other example uses u=x,v=y. The plane kernel S has degree -5. Its second absolute Frobenius pullback splits into two copies of O_E(-10O), via the explicit triples

    H0=(1+x^2+x^4,1,x^3+x^4+x^5+(1+x^2)y),
    H1=(x+x^2+x^3+x^4+x^5,1+x,x^4+(x+x^2+x^3)y).

Both satisfy d=(x+y)^4 a+(xy)^4 b, have maximum pole order ten, and have determinant one in the first two coordinates. The map from the two corresponding degree -10 line bundles is an isomorphism by a nonvanishing degree-zero determinant. For any line in S over the algebraic closure its fourth pullback maps to a degree -10 summand, so its original degree is at most -3. Hence S is geometrically stable of slope -5/2. In tensor powers the same argument gives beta_N>=ceil(5N/2).

At N=2, the height-five descent line is alternating and has zero equal-label weights, so beta_2=6. At N=1,3,4,6 explicit full-weight witnesses have respective heights 3,8,10,15. Tensoring blocks gives

    beta_2=6,
    beta_N=ceil(5N/2) for every other positive N.

The six-copy witness and exact degree check are given in 10. This proves genuine geometric subadditivity for a geometrically indecomposable bundle, rather than a splitting obtained merely by extending constants.

Full proofs and algebraic certificates: ../shtuka-tensor-08, ../shtuka-tensor-09, ../shtuka-tensor-10.

## 7. Exact Frobenius descent dimension

For the stable example, even N has integral slope h=5N/2. A minimal-height line T satisfies T^4~=O(-10NO). Since Pic^0(E)(F2) has order three, T~=O(-hO). Its fourth-power tensor in the split basis has constant coefficients e_j in F2. The first two coordinates of H0,H1 give the polynomial matrix G(x) of section 2 of the accompanying 11 report. Descent requires G(x)^tensor N e in F2[x^4] coordinatewise (K/F2(x) is separable, so a polynomial fourth root in K lies in F2[x]). The remaining coordinates are determined by the pulled-back plane equations.

With an infinitesimal eps satisfying eps^4=0, descent is equivalent to invariance under G(x)^(-1)G(x+eps). Its expansion is

    I+eps X+eps^2(Y+rI+r^2 X)+eps^3(YX+rX), r=x+1,

where X,Y are the two nilpotent raising/lowering matrices, X^2=Y^2=0, XY+YX=I. On the tensor space put X_N=sum X_i, Y_N=sum Y_i, Q_N=sum_{i<j}X_iX_j, and B_N=Y_N+Q_N. The coefficient of r in the second infinitesimal term forces e=0 for odd N. For even N one obtains B_N^2=X_N, B_N^4=0 and tensor expansion I+eps B_N^2+eps^2(B_N+r^2 B_N^2)+eps^3 B_N^3. Thus the descent subspace is ker B_N. The identity X_N Y_1+Y_1 X_N=I contracts X_N, so im X_N=ker X_N and rank X_N=2^(N-1). The square of a nilpotent operator with Jordan blocks of length at most four has rank at most half the total dimension, with equality only when every block has length four. Therefore

    dim descent(N) = 0 for odd N; 2^(N-2) for positive even N.

Its even-power spanning set is the image of B_N^3; full-weight avoidance is a separate condition. Under tensoring even blocks B acts by b tensor 1+1 tensor b+b^2 tensor b^2, giving free modules over the explicit four-dimensional Hopf algebra F2[b]/b^4 with this coproduct.

For any rational divisor D of degree h, the original twisted tensor bundle has section-space dimension zero below slope and 2^N(h-5N/2) strictly above it by the split pullback, duality and Riemann-Roch. At exact integral slope the dimension is 2^(N-2) in the class hO and zero in the other degree-h classes. The exact minimal-height descent can be generalized to a saturated bundle whose q-Frobenius pullback is a direct sum of a specified line O(-A). With slope bound ceil(N deg(A)/q), enumerate rational divisor classes D of any candidate height h and solve for coefficients in L(qD-NA) in each split tensor basis. Require the lifted coordinates to belong to K^q and all lifted evaluations to be nonzero. The procedure is finite over finite constants and complete given the splitting and a finite admissible upper bound. At integral slope only classes satisfying q[D]=N[A] have a nonzero coefficient space. The general algorithm and proof are in README.md of 11.

## 8. Relation to classical shtukas, and scope

The classical Drinfeld shtuka has E -> E' <- tau^*E with modifications at specified graph legs. Its local minuscule modification has Smith exponents (0,...,0,1). The relative generic map has signed exponents at the two disjoint legs, and the coefficients can be transported by partial Frobenius. These defects alone do not define an additive global lower bound: e.g. over F4(x), the diagonal map with entry (x-alpha)/(x-alpha^2) satisfies sigma(Phi)Phi=I because coefficient Frobenius exchanges the two legs. Iteration permits cancellation. The height model of this manuscript uses fixed lattices, explicit local maps and global transformation costs; its results do not follow solely from the number of shtuka legs.

The source audit in 01 additionally identified a missing hypothesis in the proposed classical Lean chart-to-sheaf comparison: arbitrary compatible leg ideals in GluedShtuka may be empty or contain multiple points, whereas SchemeShtuka requires global graph sections. A faithful descent theorem needs a geometric cover and compatible actual graph-leg data. That upstream comparison and its two pinned build attempts remain outside the proved results of this manuscript. Absolute shtukas over the integers are a distinct setting; this work does not prove a theorem about them.

The motivation includes arithmetic tensor geometry and the study of scalar-invariant comparison functions. The present deductions use projective coordinate height and the global function-field product formula. They neither verify a comparison theorem from the arithmetic tensor literature nor imply an ordinary tensor-rank or matrix-multiplication-exponent bound. To connect these resource models requires a separate theorem.

## 9. Reproducibility and proof status

Each study directory 01–11 contains its exact executable code, committed evidence, hypotheses and detailed derivations. The JS arithmetic uses integers, finite fields and polynomial/rational function arithmetic; no floating-point solver supports the stated exact inequalities. Independent checks include finite polynomial nullspaces, complete bounded searches, local valuations, all term weights for the specified attaining tensors, and the direct polynomial-versus-Hasse row-space comparison of 11. The finite experiments do not prove the universal statements; the proofs above and in the study reports do.

The Lean finite layers for 08, repaired 09, and 10 have passed pinned CI and standard axiom audits. The 11 abstract linear-algebra theorem is separately submitted. The full geometric results, especially curve function fields, saturated kernel degrees and Frobenius splitting semantics, are not yet kernel-qualified. No repository-wide regression or upstream classical Lean build completion is asserted.

Before external submission: formalize the main theorem dependencies, perform independent semantic review of the stated hypotheses and proof-to-claim links, conduct a prior-art survey (especially vector-bundle Frobenius trivialization, geometric height and tensor restriction costs), add scholarly references, and distinguish finite certificates from general mathematical proofs.
