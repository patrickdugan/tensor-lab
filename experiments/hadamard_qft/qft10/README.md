# HAD-QFT-10 — Sibling coalescence and reversible local refinement

CPU only, following HAD-QFT-09. No QPU or paid inference.

## Local unitary rotation

At child depth l>=1, write a_t=a+p^(l-1)t for 0<=t<p and 0<=a<p^(l-1). Fix a child character label b modulo m=p^(n-l). The p child atoms A(l,a_t,b) are orthonormal. The p parent atoms A(l-1,a,b+km), 0<=k<p, are also orthonormal. Restriction of the kth parent atom to child t has coefficient

    U[t,k]=exp(2 pi i (b+km)t/(pm))/sqrt(p).

Indeed, substituting x=a+p^(l-1)(t+p u) gives the phase exp(2 pi i (b+km)t/(pm)) times exp(2 pi i b u/m), and the normalization factor is 1/sqrt(p). Consequently U is a diagonal phase times a normalized p-point DFT, hence unitary. For sibling coefficient vector c, the full parent representation is d=U* c. If d has exactly one nonzero entry, p siblings can be replaced by a single parent atom in exact arithmetic. More generally, retaining any subset J of parent modes incurs exact local norm error sqrt(sum_{k not in J}|d_k|^2). This remains a valid local bound even when other parts of the total dictionary overlap this subspace, because only the local group contribution is changed.

Implementation computes the parent rotation, ranks parent magnitudes, and evaluates the residual directly in the child basis against the selected parent modes. Missing siblings are treated as zero. Accept only if the number of retained parent terms is strictly less than the number of present child terms and the residual fits the remaining allowance. All accepted local residuals are summed; this uses the triangle inequality, so it does not assume that residuals from different local merges are orthogonal. Numeric coefficients are binary64, with BigInt labels. Evaluated residuals are numerical versions of the analytic bound, not interval certificates. Even theoretical exact merges can have a small positive numerical residual. A zero numerical tolerance is not guaranteed to recover every mathematically exact split.

The bottom-up sweep groups sibling modes by parent cell and child frequency. Newly formed parents may be merged with existing parent labels and examined at the next depth. Each accepted merge strictly decreases term count before any further cancellation. The sweep can stop at a work guard, returning the already completed, individually bounded local changes. Its counter includes scanned input modes and conservative arithmetic counts for rotations and residual evaluations, but excludes allocation, sorting, and depth traversal bookkeeping. It is not a memory cap or an instruction count. The same construction in Fourier coordinates, composed with the inverse Fourier transform, can coalesce in the other domain. Full-sibling replacements on an initially orthogonal dictionary preserve orthogonality to all outside modes: the new vectors lie in the span of the complete replaced group. Missing-sibling replacements do not necessarily preserve global orthogonality. The general evolution policy uses the L1 bound or invokes a fresh orthogonal conversion when appropriate; it never assumes arbitrary coalesced output is orthogonal.

## Primitive evidence

COALESCE.json: 42 split-recovery fixtures (21 single, 21 overlapping) over seven settings p=2,3,5,7 and exponent through 127. All single-mode fixtures recover one atom; the overlapping fixtures reduce their split representation, but three p=3,n=4 examples end with five terms instead of their original four. The initial attempt to require original count for overlapping inputs failed. That is a genuine limitation of greedy local sparsification, not a state-equivalence failure. The largest example p=5,n=127 reduces 500 terms to four with reported residual sum 2.45e-15. Its ambient vector is never materialized; analytic rotation and Gram-norm diagnostic apply. Small cases compare dense vectors.

288 perturbed-sibling trials, 117 accept at least one merge. Some include missing sibling coefficients. Two negative/work-cap controls pass. Maximum positive observed actual-error-minus-certificate discrepancy 2.663e-16. Large norm agreement is a diagnostic only.

## Long-horizon policy comparison

HORIZON.json: 33 trajectories, 11 schedules from HAD-QFT-09, 128 requested steps each. Same initial states, masks, target/hard limits, total pruning allowance 0.07 and tail allowance 0.03. Baseline is the HAD-QFT-08 full partition gate, without the separately reported finite-capacity rescue. The two challengers:

- pre: if the raw post-evolution dictionary exceeds K, run a two-domain coalescence sweep with one quarter of the remaining per-step pruning allowance, work guard min(10000,32K), and then run the gated policy on the new representation. Compare against the original gated candidate by retained count then local bound; accept only if better.
- orth_then_coalesce: after the existing gated candidate (possibly L1, despite this historical mode label), if its retained count exceeds K, spend the remaining per-step pruning allowance on a two-domain sweep with the same work guard. Accept only a strict reduction.

Both challengers receive additional search work beyond baseline. The pre arm may run a second gated search. The work counters from different primitives do not represent equal CPU costs. Timings are exploratory, include dense validation when available, and were measured in the same isolated JavaScript runtime. No process RSS or independent hardware benchmark.

| policy | completed | steps | counted search work | proposed merges | admitted sweeps |
|---|---:|---:|---:|---:|---:|
|gated|10/11|1297|185671|0|0|
|pre|10/11|1297|569920|501|205|
|orth_then_coalesce|10/11|1297|392075|18|18|

Neither variant changes completion or final retained count for any of the eleven workloads. Both still stop at step 17 on the small alternating-depth case; the separate HAD-QFT-09 finite-capacity fallback is available for that case. In the p=2,n=31 mixed case, pre increases cumulative certificate from 0.0180013 to 0.0261331 and increases generated work. The primitive is useful for explicitly fragmented inputs; inserting generic sweeps into evolution does not establish a gain. Retain the prior gate as default. The admission heuristic and fraction 1/4 were chosen for this experiment rather than optimized or independently confirmed.

## Replay and next direction

HAD-QFT-09 hosted run 46175643803 verified strict primitive and long-horizon receipt match, zero mismatches. The known HAD-QFT-08 path-dependent hybrid discrepancy remains documented.

Run:

    node replay.mjs

Primitive residual comparisons are strict within numerical tolerances; trajectory replay separately requires matching completion and stopping outcomes, hard state caps and local/cumulative error checks, and logs all receipt divergences. New hosted run status is separate. No claim of strict cross-runtime reproduction until a receipt exists.

Future direction: use orthogonal wavelet/packet rotations selected by predicted *future* work, or coalesce on explicit inverse/refinement events instead of scanning every step. A multiresolution packet dictionary may have multiple equivalent representations; globally optimal sparse selection is not established by these local operations. Long-horizon evidence still concerns structured sparse masks, not arbitrary quantum circuit simulation.
