# SHTUKA-TENSOR-02: valuation-graded flattenings and the exact cost of integral restriction

Date: 2026-12-13. Status: mathematical derivations below; exact finite-field pilot PASS; Lean kernel verification BLOCKED. This is elementary DVR linear algebra assembled into a research interface, not a priority claim or a proof of an absolute-shtuka or OpenAI arithmetic-geometry theorem. Parent study: ../shtuka-tensor-01 at 61ea8ed0db3727ef553a81f26addc1272fb02d23. Upstream Drinfeld-Shtuka is pinned to a553d7b2a2df63d07e7cf7203872f8a6d760c01f. No upstream edits. AGENTS.md absent from the parent tree. Branch based on the first study to keep its unmerged evidence available.

## D1. Smith profile

Let R be a DVR, uniformizer pi, fraction field K and residue field k. For an m-by-n integral matrix A, let a=(a_1,...,a_r) be its nondecreasing finite Smith exponents, where r=rank_K A. Thus invertible integral row and column maps give a diagonal with entries pi^a_i and trailing zeros. Empty profile for the zero map. Let d_j be the least valuation of a nonzero j-minor; d_0=0, d_j=infinity for j>r. By Smith normal form and invariance of determinantal ideals, d_j=sum_{i<=j} a_i. Define

    P_A(z) = sum_i z^a_i,  0<=z<=1, with 0^0=1.
    N_A(h) = # {i : a_i < h}, h positive integer.

Over R=k[[pi]], the k-linear dimension H_A(h) of the image modulo pi^h is sum_i max(0,h-a_i), so N_A(h)=H_A(h)-H_A(h-1). For mixed characteristic replace dimension with R-module length. The proof in both cases is Smith decomposition into cyclic summands R/(pi^(h-a_i)) for a_i<h. For z<1, P_A(z)=(1-z) sum_{h>=1} N_A(h) z^(h-1). For square full generic rank, P_A(1)=r, P_A(0)=rank_k A mod pi, and P'_A(1)=length(coker A)=v(det A). The derivative identity also measures torsion length for rectangular or singular maps (the entire cokernel may have a free summand).

## D2. Exact integral restriction theorem (one cut)

For integral matrices of arbitrary finite positive dimensions, with compatible U,V of the requisite sizes, B=U A V is possible if and only if

    rank_K B <= rank_K A, and b_i >= a_i for every i<=rank_K B.

Proof of necessity: modulo pi^h, image(AV) is a submodule of image(A), and image(UAV) is a quotient of image(AV). Every finite module over R/(pi^h) decomposes into cyclic summands. Its minimal generator number equals dim_k of its pi-torsion (socle). This number cannot increase under submodule inclusion (socle injects), or under a quotient (images of a generating set generate). For image(A mod pi^h) the number equals N_A(h). Hence N_B(h)<=N_A(h) for all h, which implies the componentwise inequality and rank bound. Sufficiency: use Smith bases, discard unwanted nonzero coordinates and scale retained coordinate i by pi^(b_i-a_i); extend with zero rows/columns as needed. Undo the target Smith bases. This proves a complete preorder for matrices with integral restriction, not for arbitrary higher-order tensors.

For any b>=0 integer, consider the equation pi^b B=U A V. If rank B exceeds rank A it is impossible; otherwise the least b is

    c(A->B) = max(0, max_{i<=rank B} (a_i-b_i)),

where b_i denotes the target Smith exponent, not the budget. For rank-zero target use c=0. This is an attained uniform clearing-exponent cost for the specified equation, not the sum of actual denominators of U,V in some implementation. It is subadditive under sequential composition of restriction witnesses and subadditive under Kronecker products by multiplying witnesses. For square full-rank same-size matrices, scalar invariance would erase the information: see D5.

## D3. A valuation-graded family of cut monotones

For fixed z in [0,1], P is nonincreasing under integral matrix restriction by D2, since sorted exponents can only grow or disappear. Direct sum concatenates profiles, Kronecker product adds every pair of exponents: both follow by tensoring or summing invertible integral Smith bases and reordering. Therefore

    P_(A directsum B)=P_A+P_B
    P_(A tensor B)=P_A P_B.

If A is the flattening of an integral tensor along a fixed nonempty proper cut I, local integral tensor maps on the sites give matrix restriction along that cut (transpose on the appropriate side). The same identities and monotonicity hold on these decorated integral tensors, normalized on the diagonal unit tensors. For 0<z<1 and scalar budget d, pi^d B_I=U A_I V implies P_(B_I)(z)<=z^(-d) P_(A_I)(z). The sharper integral test is the full exponent profile:

    d >= max over cuts I of c(A_I -> B_I),

with infinity if any target generic flattening rank is too large. For one cut this is exact by D2. For multiple sites it is a necessary condition only. Even at budget 0, over F2[[pi]], the constant diagonal rank-two tensor and the F4 multiplication tensor from study 01 have identical three cut profiles [0,0]. The latter has rank three over F2, so cannot be an integral restriction of the former (reduce the equation modulo pi). All cut budgets are zero, yet a zero-budget witness does not exist. This establishes a genuine limitation of using cuts alone.

The normalized profile P_A(z)/r multiplies under tensor product for r>0. Its mean exponent mu=P'_A(1)/r adds under tensor products; under direct sums it is rank-weighted. Under tensor powers the normalized exponent distribution is the sum of independent uniform draws from the original profile, a purely combinatorial statement. In particular, the residue rank fraction is multiplicative and may reach zero, while total length is additive only under composition of full-rank square integral maps, or after suitable normalization under tensor product.

## D4. Composition, Frobenius and geometry

For composable integral matrices A,B the Cauchy-Binet formula gives d_j(AB)>=d_j(A)+d_j(B) for j<=rank_K AB. Determinant valuation is additive for square full-rank maps. The profile of a composite is not determined by the profiles of its factors. In rank two take A=diag(1,pi), B=diag(pi,1). A^2 has profile [0,2], AB has [1,1]. The total length is 2 in both cases, but the residue ranks are respectively 1 and 0. This shows that alignment of modifications matters.

Under a local ring map between DVRs carrying pi to a unit times pi'^e (e>=1), invertible Smith changes stay invertible and exponents scale by e; P becomes P(z^e). For a coefficient Frobenius on k[[pi]] fixing the parameter, e=1; for absolute p-Frobenius e=p. On a curve over a finite field, partial Frobenius on the coefficient field may move the leg. Transport the local lattice and uniformizer to the conjugate point before comparing profiles. It is incorrect to multiply every partial-Frobenius exponent by p.

For a classical two-leg shtuka over a finite field extension k of F_q, assume rational distinct legs a,b, smooth proper X_k, vector bundles E,E' of rank r with both cokernels of length one at their specified legs. Consider the generic relative map phi=t^(-1)j:E_K -> (tau^*E)_K. At the pole of j its signed Smith profile is (0,...,0,+1); at the zero of t it is (-1,0,...,0). Elsewhere it is all zeros. Proof: the other modification is an integral isomorphism at each disjoint leg. The local determinant orders sum to zero for these rational points; generally the determinant divisor degree equals the difference of the degrees of target and source determinant lines. Here partial Frobenius preserves degree, as it comes from a base-field automorphism. The weighted sum of absolute local exponents is 2 (degree-one legs); this is a length of a specific presentation relative to lattices, not a lower bound on all equivalent iterated transformations. Signed profiles for fraction-field invertible matrices use Laurent monomials, and scalar multiplication shifts all exponents.

Explicit global rank-two example: X=P1 over F4, with F2 as base field, sigma coefficient squaring, a=alpha, b=alpha^2 where alpha^2+alpha+1=0. Take E=O^2, E'=O(1) directsum O, j=diag(x-a,1), t=diag(x-b,1) using the homogeneous linear sections in the first component. Both maps have simple disjoint rational cokernel legs and are isomorphisms at infinity. In generic bases,

    phi=diag((x-a)/(x-b),1),
    sigma(phi) phi=I.

The conjugation swaps the legs and exactly cancels the two signed profiles. The one-step unsigned length is two, the two-step unsigned length is zero. The orbit identity and simple leg checks are executable; the global sheaf argument is on paper. This rules out an unqualified assertion that local defects must accumulate linearly over Frobenius iterates.

## D5. Scalar-invariance no-go (the bridge's boundary)

Suppose a real-valued tensor invariant f on integral lattice tensors is invariant under multiplication by pi^n, n>=0, and monotone under arbitrary integral local restrictions. Any fraction-field restriction can be cleared of denominators on each local map: if B=(tensor_i L_i) A over K, choose nonnegative e_i with pi^e_i L_i integral. Then pi^(sum_i e_i) B is an integral restriction of A. Consequently f(B)<=f(A). Thus f descends through the freedom to choose integral representatives of fraction-field tensors and obeys ordinary fraction-field restriction. For matrices of the same generic rank, there are fraction-field restrictions both ways, so f cannot distinguish any Smith profiles. In particular P_A(z) for z<1 is not scalar invariant (P_(pi A)=z P_A). Normalizing by generic rank does not fix this.

Integral restriction on lattice-decorated tensors also fails the strong Archimedean hypothesis of the ordinary Strassen preorder: a unit scalar cannot be obtained from pi by integral local maps, even if one is allowed arbitrarily many direct-sum copies of pi (all their entries are divisible by pi). Thus the monotone identities in D3 do not by themselves yield Strassen spectral duality in this category. To retain valuation information one needs a graded restriction cost or an explicit fixed lattice/height budget. A global product formula or norm penalty is a distinct argument; none is proved here.

This is directly relevant to the December 12 OpenAI arithmetic tensor release, which employs both a scalar-invariant geometric functional and local functions with norm-dependent comparison. D5 prevents identifying a single-cut lattice defect with a new scalar-invariant geometric spectral point. It leaves open a height-sensitive multi-cut theory. We have not verified the OpenAI comparison theorem or derived a new transcendence, tensor-complexity or quantum lower bound.

## D6. Reproduction and evidence

Run node exact.mjs (Node >=18; no third-party packages) and compare JSON to evidence.json. Exact F4 polynomials use BigInt coefficient packing and no floating-point arithmetic for field operations. Smith exponents come from enumeration of minors; an independent finite-field Gaussian elimination on block Toeplitz matrices tests truncation lengths and slopes. The complete binary 2x2 degree<=1 domain consists of 256 matrices and 65,536 ordered compositions. Additional F4 matrices are deterministic seeded samples (seed 0x9e3779b9), including rectangular matrices. Kronecker/direct sum pilots are bounded to 48 pairs; denominator certificates are for 11 profiles. These are finite test cases, not exhaustive over all DVR matrices. Formal proofs D1-D5 remain unverified by Lean. Lean/lake/elan absent from sandbox, direct Git DNS resolution failed; GitHub connector was used for commit/push and remote replay. The prior pinned build recipes remain available in study 01.

## D7. Next goal: SHTUKA-TENSOR-03

1. On a Lean-capable host run the two pinned builds from 01, keep complete logs and resolved dependency hashes; if both fail, find the earliest API incompatibility. Audit all new declarations, no sorry or custom axioms.
2. Formalize D1/D2 first: use Smith normal form for finite matrices over a DVR, or first prove the bounded ring R/(pi^h) generator/socle inequalities. Include both directions of the exact matrix factorization preorder, singular and rectangular cases, and the budget formula. Formalize additive/multiplicative cut polynomial rules only after that passes.
3. Build an actual tensor benchmark with fixed lattices, explicit denominator-bounded local maps, and exact restriction certificates. Report the gap between max-cut budget and the true minimal budget, including the rank-two vs multiplication example. The field-level impossibility over F2((pi)) can be checked independently (F4 extension remains a field there); retain infinity as a valid result. Do not infer a finite budget from cut feasibility.
4. Define a multi-place weighted budget on a fixed function-field curve, explicitly account for principal scalar divisors and local map norms, and test opposite Frobenius leg orbits as negative controls. Prove a claimed monotonicity under the specified admissible maps before attempting any Strassen-style duality. Keep scalar-invariant geometric functionals separate from fixed-lattice P.
5. Commit reproducible code, evidence and negative results to research/shtuka-tensor-03 from the current remote head, verify remote SHAs and open a draft PR. CPU-only; no need to allocate a GPU.

References:
- Smith normal form, standard PID result: https://mathworld.wolfram.com/SmithNormalForm.html
- Strassen preorder and spectrum conditions: https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.36/LIPIcs.CCC.2026.36.html
- OpenAI December 12 announcement: https://github.com/openai/math/blob/main/history.md#december-12-2026
- OpenAI, Adelic comparison for tensors and Hodge filtrations (December 11): https://github.com/openai/math/tree/main/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026
- OpenAI, abc preprint, section on arithmetic tensor geometry states the scalar-invariance property of H: https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/build/main.tex
- Classical upstream: https://github.com/wwwourstudio/Drinfeld-Shtuka/tree/a553d7b2a2df63d07e7cf7203872f8a6d760c01f
