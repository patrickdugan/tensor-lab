# HAD-QFT-07 — Modulated cosets and sparse symmetry breaking

CPU-only continuation of HAD-QFT-06. No QPU submissions or paid inference.

## Exact mathematical representation

Let N=p^n. For 0<=l<=n, 0<=a<p^l, 0<=b<p^(n-l), define the normalized atom

    A(l,a,b)[a+p^l t] = exp(2 pi i b t/p^(n-l))/sqrt(p^(n-l)),

zero elsewhere. A finite complex linear combination of these atoms represents the state; atoms need not be mutually orthogonal or linearly independent. Merge equal labels by adding coefficients. BigInt labels are exact; coefficients and phase evaluation use binary64. The implementation restricts n log2(p)<=1000 to avoid extreme numeric dynamic range in its intended tests. It does not provide directed-rounding error intervals.

### Fourier closure

For Fourier sign sigma in {-1,+1}, summing the geometric progression in t gives support k congruent to -sigma b modulo p^(n-l). Set a'=(-sigma b) mod p^(n-l). The transform of A(l,a,b) is

    exp(2 pi i sigma a a'/N) A(n-l,a',sigma a mod p^l).

Both Fourier signs preserve the number of atoms, before merging. This includes the relative scalar phases. No ambient vector is allocated.

### Sparse coset projectors and phases

Intersect the supports of A(l,a,b) and a mask x congruent to c mod p^r. Inconsistent residues modulo p^min(l,r) give zero. When r<=l and the residues agree, the atom is unchanged. When r>l, put h=(c-a)/p^l. The restriction is

    p^(-(r-l)/2) exp(2 pi i b h/p^(n-l)) A(r,c,b mod p^(n-r)).

Multiplication by exp(i theta) on the mask is I+(exp(i theta)-1) P_mask; thus each input atom can generate at most one additional atom per mask. Apply the same primitive in Fourier coordinates using the Fourier closure. The resulting algorithm supports sparse position and Fourier phase defects, including individual points, on top of radial hopping. It does not establish closure under arbitrary noncommuting dense operators.

### Overlap and pruning

If two supports are disjoint the overlap vanishes. Otherwise their intersection is the finer coset. Restrict both to the intersection, evaluate their initial phases there, and use character orthogonality on that coset. The overlap is zero unless the modulations agree modulo the finer coset's size. Otherwise its magnitude is p^(-|l-r|/2), with the scalar phase given by the difference of initial character phases. This gives a Gram norm evaluation without an ambient vector, at quadratic cost in atom count.

Dropping a set D of normalized atoms incurs local error <= sum_{i in D}|c_i|. A tighter upper bound is sqrt(sum_i |c_i|^2 + 2 sum_{i<j}|c_i c_j| |<A_i,A_j>|). These bounds hold for arbitrary overlapping atoms. Exact unitary evolution between drops gives a total trajectory error bounded by the sum of local bounds; no renormalization. The implementation greedily drops the smallest coefficients until the requested dictionary size is attained or the budget prevents further pruning. A target size is soft, and intermediate dictionaries may be larger.

## Executed tests

AUDIT.json: 480 Fourier/projection primitive comparisons, 6,400 complex overlap comparisons; maximum errors 1.29e-15, 3.73e-16 and 7.11e-16 for Fourier, projection and overlap respectively. Twelve small pruned trajectories, four exact-expansion reference trajectories with maximum error 2.54e-15. Ten large runs through n=511, four steps each. At p=2,n=511,K=64 the retained dictionary contains 64 atoms, peak 517, pruning certificate 2.0682e-9, 91,667 generated radial terms before merging. The initial state combines a broad modulated even coset and a narrow odd coset, and the schedule includes position masks, Fourier masks and point phases; this is a structured sparse family. No dense reference is available at large n. Norm preservation is a diagnostic, not a proof of fidelity.

PRUNING.json: 96 paired small trajectory tests, including localized and alternating deterministic masks, and six large comparison runs. Absolute Gram majorant pruning attained 24/48 target sizes, the same as L1; for localized cases it retained slightly more atoms on average and had higher mean actual error. For n=511 it tightened the certificate from 2.0682e-9 to 1.5250e-9 at the cost of 407,710 overlap checks, with identical generated-term count and retained atoms. Keep L1 as default for this tested workload; tighter local bounds do not imply global greedy optimality.

## Lazy radial expansion

For the spectral multiplier g_j=exp(-itj) on additive-order p^j frequencies, a coset atom with a!=0 has constant valuation on its support, hence one scalar multiplier. For a=0, use the telescoping expansion of g on nested zero cosets:

    g_{n-l} I + sum_{r=l+1}^n (g_{n-r}-g_{n-r+1}) P_{x=0 mod p^r}

on this atom's support. Truncate after R refinements. The truncated multiplier agrees with the exact multiplier outside the cell x=0 mod p^(l+R+1). Inside that cell both values are unit phases, so their difference is at most 2. The normalized atom has squared mass p^(-(R+1)) in that cell, irrespective of modulation. For coefficient c the omitted vector error is therefore bounded by

    2 |c| p^(-(R+1)/2).

This is a support-based bound, without a geometric-series overcount. Sum over zero-residue atoms. Given total relevant coefficient mass L and per-layer tail allowance epsilon, choose R so 2 L p^(-(R+1)/2)<=epsilon, or keep the full expansion. R=O(log_p(L/epsilon)) for fixed nonzero epsilon; term generation is O(K(R+1)) per radial operation for K atoms, apart from building n+1 gains, integer arithmetic, lookup and other bookkeeping. It is not a complete bound on dictionary size, coefficient mass or CPU runtime. The tail error adds to the pruning error under unitary propagation.

LAZY_RADIAL.json: 36 small direct dense diagonal comparisons that actually omit tails, 24 small end-to-end trajectory checks (these small trajectories did not trigger the lazy cutoff at their selected per-step budgets), 12 large paired comparisons against full projector expansion with pruning. At p=2,n=511, K=64:

| Total tail allowance | Generated terms | Peak dictionary | Combined certificate |
|---:|---:|---:|---:|
|0 (baseline)|91667|517|2.0682e-9|
|1e-6|8306|116|8.4382e-7|
|1e-3|4127|94|7.8765e-4|
|1e-2|2629|86|8.9088e-3|

All large Gram-distance diagnostics respect the sum of the two runs' certificates within tolerance. The Gram diagnostic is subject to cancellation and finite precision. The 11.04x, 22.21x, 34.87x reductions are generated-term counts, not measured time speedups. Large tests have only four steps, and the perturbation schedule is sparse. No general claim about quantum advantage, arbitrary high-entanglement states or efficient quantum state preparation.

## Reproduction and next steps

    node replay.mjs

Compares all three numeric receipts and executes their assertions. A hosted CI workflow is configured; its result must be checked separately. The current campaign executed function source in an isolated JS runtime before publishing.

The next test should use larger families of overlapping defects and record actual CPU time, peak RSS, coefficient mass, and observed dictionary growth across long horizons. Add exact orthogonal recompression of aligned coset atoms or a wavelet dictionary before claiming sustainable compression. The current results do not settle such growth.
