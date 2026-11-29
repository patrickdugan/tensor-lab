# HAD-QFT-05 — Valuation-shell filtering and circuit discovery

Scope: tensor-lab only. Follow-up to HAD-QFT-04 and HAD-QFT-QPU04, using the existing prime-power shell convention in ../qft01/radial_qft.py. No model training, cloud service, or QPU expenditure. This branch is stacked on research/had-qft-orbit-20261127 because its compiler and frozen QPU04 design are required. It does not integrate the divergent main branch.

## 1. Full-space spectral operator and shell compression

Let G = Z/(p^n), N = p^n, and E_j average over cosets of the subgroup of order p^(n-j), j=0,...,n. For x,y in G,

    E_j[x,y] = (p^j/N) 1{x = y mod p^j}.

The E_j are nested orthogonal projections. The positive or negative exponent normalized Fourier transform diagonalizes E_j with multiplier 1{p^(n-j) divides k}. Hence D_0=E_0, D_j=E_j-E_(j-1) are orthogonal spectral projections onto frequencies of additive order p^j. For real gains g_j,

    M = sum_j g_j D_j = sum_j a_j E_j
    a_j = g_j-g_(j+1) (j<n), a_n=g_n
    ||M||_2 = max_j |g_j|.

The kernel numerator is sum_j a_j p^j 1{p^j divides x-y}. Independently the character sum on shell j>0 is p^j 1{p^j divides x-y} - p^(j-1) 1{p^(j-1) divides x-y}; the DC term is 1. This follows by subtracting the roots indexed by multiples of p from the full geometric sum. The implementation tests the integer kernel formula modulo a prime containing a primitive Nth root, across all displacements of each finite test. These are exact modular checks, not a general proof by finite testing.

Let B embed normalized unit-invariant shell states, with w_0=1 and w_j=(p-1)p^(j-1), and Q=B* F B the real symmetric involution from HAD-QFT-04. Unit multiplication preserves additive order and commutes with the filter. Consequently M B = B Q diag(g) Q. The adjacent-rotation factorization Q R=G_0 ... G_(n-1) evaluates this compressed operator in O(n) arithmetic and storage for shell-native input. For a full vector, residue-class sums are built upward once and weighted results propagated downward once, O(N) arithmetic and O(N) storage for fixed p. Conversion from arbitrary full-space vectors remains O(N); projection loses non-invariant information. No general quantum speedup is claimed.

## 2. Exact phase leakage certificate

For any real diagonal generator V=diag(v_x), let P=BB*. Its compression B* V B is diagonal, with shell means mu_j. Because the shells have disjoint supports, the columns of (I-P)VB are orthogonal. Thus

    ||(I-P)VP||_2 = max_j sqrt( mean_{x in S_j} (v_x-mu_j)^2 ).

For the phase gate U=diag(exp(i v_x)), put z_j=mean_{x in S_j} exp(i v_x).
The compression is diag(z_j). The orthogonal leakage columns have squared norms 1-|z_j|^2, giving the exact identity

    ||(I-P)UP||_2 = max_j sqrt(1-|z_j|^2).

The generator bound follows from the variance identity E|X-E X|^2 = (1/2) E|X-X'|^2 and |exp(i a)-exp(i b)|<=|a-b|. For time t, multiply the generator bound by |t|; the phase identity can be tighter. It detects exact radial phases (zero leakage), and measures departures from symmetry before encoding. If L is a product of unitary layers, and epsilon_i bounds the leakage norm of layer i from P, a telescoping comparison with the projected evolution gives full-space norm error at most sum_i epsilon_i on normalized radial inputs; the projected intermediate state is not renormalized and each P U_i P is a contraction. This bounds the unnormalized projected trajectory, not the error of an arbitrary unitary replacement of the compressed diagonal. For arbitrary input, also account for its initial non-radial component.

## 3. Causal triangular restriction

For any ordering of the ambient indices, C(E_j) (including the diagonal) is, after a simultaneous permutation, a direct sum of lower-triangular all-ones m by m matrices divided by m, where m=p^(n-j). Its norm is 1/[2m sin(pi/(4m+2))]. One derivation: the inverse of the unnormalized triangular all-ones matrix is the first-difference bidiagonal matrix; the eigenvalues of its transpose times itself are 4 sin^2((2k-1)pi/(4m+2)), k=1,...,m. Thus

    ||C(M)|| <= sum_j |a_j|/[2 p^(n-j) sin(pi/(4 p^(n-j)+2))].

This certificate is sufficient and can be loose. If 1 >= g_0 >= ... >= g_n >= 0, then all a_j>=0 and sum a_j<=1; the causal map is a contraction. Alternating signed gains provide counterexamples to inheritance of the unmasked norm. The audit evaluates lower estimates via power iteration in natural and digit-reversed order; it makes no numerical upper-bound claim beyond the analytic formula.

## 4. Executed audit

Run with Node.js (no npm dependencies), from this directory:

    node --input-type=module -e "import {runAudit} from './shell_audit.mjs'; console.log(JSON.stringify(runAudit(),null,2))"

AUDIT.json records the functions executed directly in an ES-module-capable JavaScript runtime before commit; the same function source is exported in shell_audit.mjs. Floating point last digits may vary by runtime. No hosted CI or independent Node replay claimed.

16 prime-power cases, 1,755 modular coefficients, max full tree vs dense error 6.22e-15, max shell vs full error 1.34e-15, factorization error 1.12e-16, phase-leakage identity error 4.94e-16. Natural and digit-reversed causal alternating-gain norms have lower estimates 1.13728 and 1.41925 respectively at N=32. The conservative variation bound is 8.01926; the monotone control's upper bound is 0.70193. 15 exact circuit settings across p=2,3,5 and b=1,...,5, 186 full basis columns, max Frobenius error 1.78e-13, seven negative controls rejected. Numerical verification is binary64, not an exact algebraic circuit-equivalence certificate.

## 5. Circuit discovery gym

Track E (exact, all-to-all): use scoreCircuit(p,b,gates) from shell_audit.mjs. It admits X, H, RY, RZ, CX, CZ and explicit global phase. It verifies all columns of the analytic target in binary shell order, preserving global phase, using Frobenius error <=1e-9 as a sufficient operator-norm check. Gray baseline includes binary-to-Gray and inverse conversion, so compare like encodings. It is a regression baseline, not a claim that it beats the recursive compiler. The API can check a supplied graph for gate adjacency. Limit b<=8; use p=2,3,5 for the staged suite. Submit candidate gate lists, not unverified resource claims. Public development b<=4; test transfer at b=5,6; use b=7,8 as a prospective frozen evaluation. Those sizes are public and are not a secret holdout.

Track R (matched approximate, heavy-hex): qft01/QPU04_RESULTS.md reports arm D: 138 logical CX, 199 native CZ (and routed logical CX), spectral error 0.001240603674, analytic bound 0.001639601244. Its replicated hardware endpoint failed. score_qpu04.py is a draft scorer against the same approximate unitary, not an easier target with fresh truncation. It verifies all 128 columns, explicit initial/final logical-to-physical permutations, allowed edges, spectral norm error, phase and zero workspace. A candidate needs fewer than 199 routed CX and a matched-target norm error <=1e-10. A routed improvement requires a separate native transpile and independent verification before any native CZ claim.

    OPENBLAS_NUM_THREADS=1 python score_qpu04.py --self-test
    OPENBLAS_NUM_THREADS=1 python score_qpu04.py candidate.json

The Python scorer and parent integration self-test are unexecuted in the current connector environment. Do not score new circuits or report a routed improvement until that self-test passes. No candidate has beaten the incumbent here.

## 6. Next experiments

- S1: Use the exact phase-leakage certificate to route native radial, partial-character and full-space simulation workloads. For a small prime power compare compressed trajectory error and accumulated leakage bounds under alternating Fourier hopping and off-shell potentials. Freeze phase perturbation schedules and compare exact full-space evolution. Add p=3,5 to test beyond qubit-native dyadic cases.
- S2: Benchmark filtering on genuine hierarchically indexed scientific or circuit-calibration data with a documented hierarchy, a flat baseline, shuffled hierarchies, and held-out observations. Use identical train/test partition and report time including hierarchy construction. Synthetic fixtures alone cannot establish real-data value.
- S3: Run a CPU-only circuit synthesis campaign. Freeze the QPU04 parent, candidate budget, gate grammar, and topology. Use the incumbent as a regression control; compare synthesis strategies under identical budgets. Report failures, all-column verification, resource counts, and native conversion separately. Hardware requires a new explicit owner approval with a frozen plan hash.

No real-data learning benchmark, new hardware job, new quantum advantage result, or priority claim is included in this campaign.
