# HP-01: Hidden phase state reconstruction and Microcrypt gates

Status: executed CPU pilot, 2026-11-28. No IBM submission. Run:
    node campaign.mjs > replay.json
Compare integer receipts exactly and floating-point residuals to 1e-8.
The campaign uses an explicit seed (0x48101128), integer Walsh arithmetic for
A/B and H, finite-field enumeration for F/G, and double-precision Fourier
calculations for C/D/E. The noise model in B is independent parity-bit flips.
The larger-prime discriminant campaign uses 12 specified values at each of
p=101,257; primes 7,13,31,61 exhaust all nonzero discriminants. No asymptotic
hardness conclusion is drawn from these tests.

## A. Copy-only binary translation theorem
Let N=2^n, psi_s=X^s psi_0, and alpha(u) the normalized Fourier amplitudes of
the public efficiently preparable reference. After Fourier transforming both
registers, apply CNOT from each first-register bit into its second-register
counterpart, measure d in the second register, and Fourier transform the first.
The unnormalized conditional first-register amplitude is
    A_d(u)=alpha(u) alpha(u xor d) (-1)^[s dot (u xor d)].
Translation by d gives A_d(u xor d)=(-1)^[s dot d] A_d(u). Therefore its
Walsh transform vanishes for w dot d != s dot d. This works for complex
alpha too, since multiplication commutes. The second-register outcome has
law P(d)=sum_u |alpha(u)|^2 |alpha(u xor d)|^2.
For bent psi_0, |alpha(u)|^2=1/N and d is uniform. m >= n independent
equations have full rank with probability product_{j=0}^{n-1}(1-2^{j-m});
for m=n+lambda the union bound is at most 2^{-lambda}. Runtime is polynomial
given efficient public reference preparation, including Gaussian elimination.
Only one secret-state copy and one fresh reference copy per equation are used.
No coherent shifted-function oracle and no dual-phase oracle are needed.
Bent-state echo acceptance and the dual attack are independent controls.

For arbitrary translation states, define rho=max_{t!=0}|<psi_0|X^t|psi_0>|.
For each nonzero t, Pr[t dot d=0]=(1+|<psi_0|X^t|psi_0>|^2)/2.
Failure <= (2^n-1)((1+rho^2)/2)^m. Polynomial recovery whenever
1-rho^2 is inverse-polynomial. Identical rays for periodic shifts are an
identifiability failure; security must count any verifying key as success.

The derivative attack observes D_s f(x)=f(x)+f(x+s), invariant under x->x+s.
Its Walsh support lies in s^perp. In Maiorana-McFarland, s=(a,b), this
gives a dot v=b dot w, but b=0 leaves v=0. In general the annihilator of
the sampled span is the full period subgroup of the derivative. Recovering
s up to that ambiguity is all the derivative attack establishes.
The seeded examples: 0/15 full-rank nonzero shifts in each 4-qubit family;
32/63, 56/63, 56/63 in the 6-qubit MM, partial-spread and Niho-exponent
binomial families. 240 shifts and 798720 Bell coordinates were checked,
with all forbidden amplitudes zero. Examples are explicitly verified bent,
not representative samples of all Niho functions.

Lean status: BellSupport.lean is a formalization draft of the reindexing
cancellation and sign-law core. Lean/Lake is unavailable in the execution
environment; native compilation, full normalized measurement theorem and
axiom audit are required before claiming a machine-checked general theorem.

## B. Approximate and noisy states
The overlap bound above is exact for ideal translation states. If each actual
pair of input states differs from the intended pair by trace distance <= eps,
the per-sample total variation error is <= eps; a hybrid gives <= m eps
for m pairs (use eps as the pair error, or add individual input errors).
For persistent parity corruption, exact Gaussian elimination fails and
efficient scalable robust decoding can be LPN-hard. The toy maximum-likelihood
decoder enumerates all 2^n shifts. At n=6,m=14 and 512 trials, success counts
are 511,500,454,388 at flip probabilities 0,.02,.05,.10. Ties are failures.
Noise trials are not hardware predictions.

## C. Legendre Fourier identity
Odd prime p; monic square-free f; encode chi(0)=0 and normalize by sqrt(p-r)
where r is the number of roots. Global sign and square factors must be
excluded or quotiented. Use additive Fourier convention exp(+2 pi i kx/p).
For f=x-a the Fourier coefficients are exp(2 pi i ka/p) chi(k) G(chi)
at k!=0; correction by chi(k) and inverse QFT gives 1-1/p success.
For f=(x-a)^2-D, D!=0, and k!=0:
    sum_x chi((x-a)^2-D)e_p(kx)
      = e_p(ka) sum_{t!=0} e_p(k(t+D/t)/2).
Proof: 1+chi(z) counts square roots of z; the sum of the constant term
vanishes at nonzero k. Parametrize (x-a)^2-y^2=D by t=x-a+y!=0.
The DC coefficient is -1. Changing variables converts the sum to
K(1,k^2 D/4). Its sign and magnitude are unknown. The linear correction
does not remove it. Maximum observed residual < 6e-14. The median decoder
values at larger p depend on the chosen discriminants and floating-point
zeros; rely on the receipt, not earlier unsourced tables.

## D. Known-center multiplicative quotient
Let g generate F_p^*, m=(p-1)/2, and D=D0*g^(2t) where D0 in {1,g}.
After subtracting a and conditioning x!=0, use the reversible map to the
pair {x,-x}, separating and discarding its |+> sign bit. The quotient state
has coordinates v_t(j)=chi(g^(2j)-D0*g^(2t))=v_0(j-t).
Write theta_k(g)=exp(2 pi i k/(p-1)), extending characters by zero at zero
(including the trivial one), and B_k=sum_j v_0(j) exp(2 pi i kj/m).
    B_k=theta_k(D0) chi(-D0)/2 *
        (J(theta_k,chi)+chi(D0) J(theta_k*chi,chi)).
This follows by inserting the indicator of squares (1+chi(z))/2 and
substituting z=D0*u. For nontrivial alpha,beta,alpha*beta:
    J(alpha,beta)=G(alpha)G(beta)/G(alpha*beta).
Exceptional characters use J(1,chi)=-1, J(chi,chi)=-chi(-1).
All |B_k| <= sqrt(p). A diagonal contraction conj(B_k)/sqrt(p) after
the quotient Fourier transform and before its inverse has correct-and-
postselected success ||v_0||^2/p, conditional on nonzero-register entry
and correct guessed class. The p=257 results are .494163 and .498054.
The class guess and conditioning cost are constant for large p.

Coherent implementation plan: uniform multiplicative-character preparation
via reversible exponentiation / discrete log, additive QFT mapping a
nontrivial character to the inverse character with its Gauss phase, then
uncompute the known character. Implement the product/quotient of Gauss
phases coherently controlled by k, use LCU with an ancilla for the sum,
and use an explicit magnitude rotation on exceptional terms. The
numerical receipt checks the identity and the contraction, not a compiled
gate implementation or hardware complexity. Supply register-cleanup and
precision proofs before claiming end-to-end fault-tolerant implementation.
Candidate verification uses additional copies and the overlap bound; try
both discriminant classes on independent copies.

## E. Unknown center
In the Fourier basis, the even centered real phase vector has W(-k)=W(k).
After measuring the unordered pair {k,-k}, k!=0, its relative phase is
exp(-4 pi i ka/p). Conditional state (|0>+exp(-4 pi i ka/p)|1>)/sqrt(2).
DC has probability 1/(p*(p-r)). Pair law is proportional to |K|^2;
the Kloosterman bound gives max mass O(1/p) but does not give a lower
bound at every frequency. At p=257 median TV distance from uniform .4213,
max relative pair mass 3.9396; random X/Y measurements with exhaustive
conditional likelihood decode 89/128,126/128,128/128 at 18,36,72 copies.
The decoder is O(p) per sample, exponential in log p. This is a useful
dihedral-type phase-sample interface, not a uniform dihedral HSP oracle.
An efficient uniformization or robust sieve requires proof; sample a
generalized subset-sum collision in future work, comparing cost against
direct search. Do not silently assume uniform k or access to the unknown D.

## F. Projective stabilizers
Use homogeneous Q_D(x,y)=x^2-D*y^2 and include infinity in the projective
state with amplitude chi(Q_D). The value is independent of representative
since rescaling multiplies Q_D by a square. PGL2 acts by projective
permutations. Matrices satisfying Q_D(Mv)=lambda Q_D(v) stabilize the
state ray (global chi(lambda)). Over an algebraic closure the root pair
is unordered. Its F_p-rational stabilizer is the split/nonsplit torus
normalizer of order 2(p-chi(D)); orbit size p(p+chi(D))/2.
The campaign exhaustively enumerates PGL2 at p=3,5,7,11 in both classes.
No extra phase-ray stabilizers appear in these cases. This finite finding
does not itself prove equality at all primes. To lift an affine copy to a
projective copy, add the known infinity amplitude using an appropriate
preparation oracle, or use the approximate affine embedding (trace
distance O(p^-1/2)); passive-copy exact coherent addition cannot be assumed.
Investigate nonabelian coset measurements and double cosets, with class
guess and projective-state approximation explicitly metered. A small
algebraic orbit relative to the group is not an efficient HSP decoder.

## G. Prime powers and valuation shells
On units of Z/p^n for odd p every quadratic character factors through
mod p, because the kernel of reduction has odd order. The usual imprimitive
Dirichlet character (zero on nonunits) also factors through mod p.
For a unit-modulus angular-component sign, define the sign at zero to be +1.
If f congruent to g mod p^k and f has simple roots mod p, phases coincide
outside {x:v_p(f(x))>=k}. By Hensel, there are <= d*p^(n-k) such inputs.
For uniform states the signed real overlap is >= 1-2d/p^k. When positive
this also lower bounds its magnitude. For m independent copies the trace
distance is <= sqrt(1-(1-2d/p^k)^(2m)) <= sqrt(4md/p^k).
Constant distinguishing advantage thus needs Omega(p^k/d) copies.
824 finite perturbations across p=3,5,7 and n=3 satisfy the bound.
Higher digits are weakly visible even before considering inversion.
Balanced shells keyed by the secret roots require independent preparation
and verification analysis; primitive higher-order characters are a new family.

## H. Classical certification fingerprint gate
For real flat binary phase states, choose a public uniform random matching:
over F_2^n match x with x xor d for uniform d; over F_p match x with r-x for
uniform r. Measure in the symmetric/antisymmetric pair basis, orient a
nontrivial pair uniformly, and give singleton pairs deterministic label 0.
This yields uniform ordered (x,y) and exact label h_k(x) xor h_k(y).
Both the key-known transcript generator and its deterministic verification
are classical PPT when h_k is classically evaluable. Efficient quantum
implementation uses reversible matching arithmetic and a Hadamard on the
orientation bit. For two keys with phase correlation beta,
    Pr[pairwise labels agree]=(1+beta^2)/2.
The receipt verifies this identity for every distinct pair among all 128
binary phase rays on eight coordinates, 8128 pairs.

If all inequivalent keys have |beta|<=rho<1 with 1-rho^2 inverse polynomial,
m=O((log |K|+lambda)/(1-rho^2)) independent labels identify the ray except
with probability <= 2^-lambda. Define a classical function on random
KeyGen coins and independent public pair randomness R returning R and the
labels. A quantum polynomial-time inverter yields a consistent key from the
transcript extracted from copies. With high probability it verifies.
Therefore security of this family implies a quantum-secure classical OWF.
The argument permits key aliases only if an alias verifies. For monic
square-free Legendre polynomials of degree d, complete zeros to +1.
Distinct polynomial product is not a square; Weil gives completed
correlation <= (2d-1)/sqrt(p)+2d/p. Per-copy trace distance of the completed
and original normalized state is sqrt(r/p)<=sqrt(d/p). For exponentially
large p, polynomial d and copies, the hybrid error is negligible. This
rules out this parameter regime as an independent below-OWF route.

Generalize the *screen*: a keyed probability sampler for |amplitude(x)|^2
and efficiently computable amplitude ratios suffice to simulate the
random-pair X/Y measurement: sample a basis coordinate from the Born law,
form its mate, and sample the relative phase label with conditional
probability |a_x +/- a_y|^2/[2(|a_x|^2+|a_y|^2)] (or use +/- i for Y).
This alone is not a universal OWF theorem: also establish efficient
measure-first/ask-later verification, statistical soundness and the
precise classical sampling hypothesis in Carrasco et al.
A hard-looking sampler, tomography failure, or a large path sum is not
a proof of nonsimulability. A known-key inverse circuit is key-first
verification, not automatically measure-first certification.

Next candidate (HP-02H), a research target rather than a secure construction:
    psi_k = D_(h3) H^n D_(h2) H^n D_(h1) |+^n>,
with independently keyed degree-3 diagonal phase polynomials and
noncommuting alternating transforms. Public wrappers of one flat phase
state are rejected by the inverse wrapper test. Screen independent keys
for equivalent rays, public orbit reductions, inverse/cancellation
symmetries, low-degree phase learning, Clifford/stabilizer-rank reductions,
amplitude-ratio and Born samplers, and certification with key-after-
measurement. Also screen efficient classical evaluability of any alternative
certification channel, rather than one proposed channel only.
For each candidate explicitly specify whether key generation, sampling
and verifier are classical or quantum; define a copy-only adversary who
wins on ANY accepting key. A meaningful positive target is a rigorous
oracle-relative separation with no quantum-secure classical OWFs in the
same oracle model; failure to construct a classical simulator is merely
an unresolved gate. A negative result (new simulator or attack) is valuable.
No asymptotic separation or concrete secure candidate has been established.

References (check prior art before novelty claims):
- Russell and Shparlinski, Classical and Quantum Polynomial Reconstruction via Legendre Symbol Evaluation, https://arxiv.org/abs/quant-ph/0212016 (oracle query bound O(d), not efficient decoding).
- Roetteler, Quantum algorithms for highly non-linear Boolean functions, https://arxiv.org/abs/0811.3208 (linear-query hidden-shift attack without dual, oracle model).
- Gavinsky, Roetteler and Roland, Quantum algorithm for the Boolean hidden shift problem, https://arxiv.org/abs/1103.3017.
- van Dam and Seroussi, Efficient Quantum Algorithms for Estimating Gauss Sums, https://arxiv.org/abs/quant-ph/0207131.
- Bruin, On quantum computation of Kloosterman sums, https://arxiv.org/abs/1807.03600.
- Carrasco et al., Instantiating Microcrypt: Obstacles and opportunities via tailored state certification, https://arxiv.org/abs/2609.15842 and https://eprint.iacr.org/2026/2185.
- Bostanci, Chen, Nehoran, Oracle Separation Between Quantum Commitments and Quantum One-wayness, https://arxiv.org/abs/2410.03358.
The literature check is targeted; neither priority of the copy-only
circuit nor an exhaustive absence of nonlinear algorithms is asserted.
