# HAD-QFT-06 — Ambient-free residue-trie evolution

CPU-only tensor-lab follow-up. No QPU jobs or external inference.

## The compact tree

For G=Z/(p^n), K_s consists of units congruent to 1 modulo p^s (s>=1). The nonzero element x=p^a u, p not dividing u, has additive order p^j with j=n-a. Its orbit is the coset x mod p^(a+min(s,j)): unit multiplication reaches every lift of that residue, and preserves the residue. Zero is a singleton. Thus the invariant basis consists of normalized indicators of disjoint cosets, represented by leaves of a pruned p-ary trie traversed least-significant digit first. Stop a branch after the first nonzero digit and min(s,j)-1 following digits, or at depth n. The all-zero branch ends at depth n. Leaf count d_s=p^s+(n-s)(p-1)p^(s-1); node count (p*d_s-1)/(p-1). The radial s=0 basis has n+1 amplitudes and is an isometric restriction of s=1; the implementation lifts to s=1 and restricts after the hop. Each parent orbit consists of equally sized child orbits under any fixed finer symmetry resolution.

Define E_k to average over x mod p^k, k=0,...,n; D_0=E_0 and D_k=E_k-E_(k-1). As in HAD-QFT-05, the spectral multiplier g_k on additive-order k frequencies is M=sum_k a_k E_k, with a_k=g_k-g_(k+1), and a_n=g_n. This holds for complex gains too.

Let b_v be the normalized uniform vector on the cell at tree node v. The coefficient z_v=<b_v,x> is obtained by summing the p child coefficients divided by sqrt(p), starting with the given leaf amplitudes. The contribution a_k z_v b_v from an internal node at depth k is propagated to descendants, each edge multiplying by 1/sqrt(p). At a leaf at depth l the state is already constant on the entire cell. Every E_k for k>=l acts as the identity there, so all remaining contributions telescope to g_l times the leaf coefficient. Add the inherited contribution at this leaf. The two traversals compute the exact full multiplier restricted to the invariant subspace, with O(d_s) complex arithmetic/storage (fixed p); no p^n-sized arrays, integer labels, Fourier matrices or ambient phase tables are needed. Gains require O(n) storage. For arbitrary full-space input this compression may discard information; no claim of general statevector simulation follows.

## Structured phase input and stable certificates

Assume a phase descriptor supplies a phase constant on K_f orbits at known resolution f. To evaluate a coarse orbit moment, average the complex phases of its equally sized finer orbits. If the current resolution is at least f, directly use its phase with zero mathematical approximation error. Otherwise choose the polar unit phase w of the mean z; mean squared chord distance to w equals 2(1-|z|). The implementation computes the squared chord distances directly instead of subtracting nearly equal floating magnitudes, avoiding artificial O(sqrt(machine epsilon)) leakage when the phase is invariant. For a represented normalized state y, the weighted sum of squared orbit errors gives the squared local vector error. Sum local errors under unitary evolution. This is an analytic error certificate evaluated numerically, not a directed-rounding interval certificate.

The adaptive simulator precomputes levels through min(n,3) and maps as needed; it only hops at its current resolution and lifts the post-hop state into candidate levels. The admitted resolution grows monotonically; it does not optimize global error allocation or shrink. Phase inspection costs the number of visited finer orbit labels, including rejected candidates and two-pass moment computation. Precomputed node totals and moment visits are reported separately. With p,f fixed these are O(n) per fixed-length schedule; growth in f remains exponential in f. The phase input contract is essential: obtaining moments for an arbitrary ambient diagonal can cost O(p^n).

## Executed evidence

AUDIT.json contains 20 level settings, 795 complex basis columns against independent ambient Fourier-kernel sums, and 120 adaptive 12-step trajectories against independent ambient reference trajectories. Maximum hopping vector discrepancy 2.23e-14; largest positive observed final-error-minus-certificate discrepancy 2.54e-13, within the specified 1e-9 numerical tolerance. All final certificates stay within the requested caps with the stated tolerance. Four prime bases 2,3,5,7. The 14 large cases use the compact algorithm only, at exponents through 4095. At p=2,n=4095, weak perturbation retains 4096 amplitudes with certificate 0.184648; strong perturbation retains 16376 with mathematical invariance after refinement. Maximum recorded state norm drift across the large tests is below 7.1e-15. No large full-space verification or exact finite-precision arithmetic claim.

## Matched CPU timings

BENCHMARK.json measures a fixed K_3 evolution, same input, multiplier, exact structured phase, and 12-step correctness check. Full baseline is a normalized upward/downward complete binary residue tree (O(N)), not a dense FFT or quadratic matrix multiply. Precompute both phase tables and initial states; both measured loops perform a hop and a phase multiplication with fresh arrays. Five batches per arm, warmups, median per step, fixed repeat counts. Clock Date.now in the current isolated JavaScript runtime; hardware identity and process memory not captured. Setup, conversion and adaptive routing excluded; this is a preliminary steady-state benchmark of one structured family, not a comparison with optimized native libraries.

| n | Ambient N | d_3 | Compact ms | Full ms | Ratio |
|---:|---:|---:|---:|---:|---:|
|10|1024|36|0.060|0.920|15.33|
|14|16384|52|0.076|13.983|183.99|
|18|262144|68|0.090|207.5|2305.56|

Maximum norm discrepancy after 12 steps 2.29e-14. Full tree node counts 2047,32767,524287; compact 71,103,135. The timing ratio is environment-specific; the structural node count reduction is implementation-independent for these trees.

## Reproduce

    node replay.mjs
    node benchmark.mjs

The replay compares the deterministic numeric audit and freshly verifies the 12-step full-tree baseline; benchmark timing values are intentionally not compared to archived times. Hosted replay added to the existing PR workflow. The current commits were executed in an ES-module-capable JS runtime through the repository connector; native Node CI receipt for these commits is a separate gate.

## Next mathematical questions

Arbitrary nonradial Fourier multipliers need not preserve these subspaces. Explore sparse exceptions and coupled conductor blocks, including bounds on the Fourier-side leakage from phase moments. Develop a direct orbit-tree transform for approximate invariant initial states when a compact generator or sufficient statistic is provided. For useful speed claims beyond this family, include end-to-end moment acquisition and adaptive routing time, compare native NumPy/compiled kernels, and study independent structured scientific inputs.
