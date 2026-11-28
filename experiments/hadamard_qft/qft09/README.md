# HAD-QFT-09 — Frequency-aware orthogonal recompression

CPU-only continuation of HAD-QFT-08. No QPU or paid inference.

## Exact collision criterion

For normalized modulated coset atoms A=(l,a,b), B=(r,c,d), their inner product is nonzero iff both
a=c mod p^min(l,r) and b=d mod p^(n-max(l,r)). The first condition is support intersection, the second is equality of the restricted Fourier character on that intersection. This also describes intersecting rectangles of fixed area in the dual residue-coordinate phase space. BigInt tests decide both exactly.

Maintain a pairwise orthogonal accepted dictionary. If a pending atom equals an accepted label, merge coefficients. Otherwise find a colliding accepted atom. Remove it, retain the finer atom and split only the coarser atom along the nested path to the finer support, emitting sibling pieces along the way. Each restriction is an exact normalized Fourier atom with the scalar from HAD-QFT-07. Return the pieces to the pending queue; they may collide with other modes. Every split increases depth and no split goes deeper than the largest initial depth. The operation terminates in exact arithmetic on a finite system: one can view each original atom as a finite tree of descendant pieces at that maximum depth, and every split consumes an internal node, with merging only reducing terms. A work guard stops the actual search earlier without mutating the input. The invariant is equality of the total represented vector and pairwise orthogonality of the accepted set. At completion, Pythagorean pruning applies.

The same algorithm can run after Fourier transform and return by inverse transform, using the exact atom closure and preserving relative phase. Neither choice is claimed minimal.

## Frequency-selective reconstruction

FREQUENCY.json: 96 random small dictionaries, 320696 pairwise checks across position/dual outputs and structured examples, max dense reconstruction error 4.841e-16, max Pythagorean discard discrepancy 1.666e-16. Work-guard isolation passes. Mean full partition size 25.427, frequency-aware 21.719. Structured examples consist of 16 or 32 broad modes and one fine defect whose character conflicts with one broad mode. These intentionally favor selective refinement and are not random large states.

| p,n | depth | input | full partition | frequency selective |
|---|---:|---:|---:|---:|
|2,31|20|17|336|36|
|2,127|100|33|3232|132|
|3,127|100|33|6432|232|
|5,127|100|33|12832|432|

Large examples check exact pairwise orthogonality and numerical Gram norm agreement; no ambient reference. The equality of the represented state follows from the restriction identity. For these examples the scan may take more work than full partitioning despite output savings. The frequency method is complementary to the trie.

## Depth/residue index

INDEXED.json: retain accepted atoms in per-depth hash buckets by position and frequency. For an accepted depth r<l, look up the exact position prefix of the query; for r>l, look up the exact frequency prefix. Test the other coordinate on bucket candidates. Same depth needs only the equal-label lookup. Maintain both indexes under insertion, removal and cancellation.

96 matched small cases, 191528 pairwise output checks including large cases; max reconstruction discrepancy 4.81e-16. Across small cases the scan made 66062 pair comparisons and used 82244 counted work units; indexed 15368 pair comparisons and 48661 counted units (including bucket probes and two index updates per insertion/removal). Counters describe operations, not equal-time units or a wall-clock speedup. For all four constructed large cases the index used more counted work than the scan. Largest case used 114064 units; the initial 100000 guard aborted, so the structured benchmark used 300000 for both. Default operational cap is unchanged. Depth probes and bucket aliasing remain expensive on deeply nested families.

## Matched long-horizon transfer

HORIZON.json: 44 runs, 11 workloads and four policies, 128 requested steps each, 0.07 pruning plus 0.03 lazy tail budget, same soft and hard state limits within each comparison. Seven third-seed variants of HAD-QFT-08 families and four new alternating-depth workloads (depths 1, floor(n/2), n rotate among the three phase masks). Ordinary L1, previous full-partition gate, selective scan gate, selective indexed gate. All gates try conversion only if L1 misses K and use the same 32K work guard, pre-prune <=4K and retained <=0.8*L1 admission conditions. Work counters count different operations and are not equivalent CPU budgets. Timing receipts are exploratory Date.now, include validation and exclude no relevant performed work; no hardware identity or RSS measurement.

| policy | completed workloads | completed steps | conversion work | conversion admissions | conversion guard stops |
|---|---:|---:|---:|---:|---:|
|L1|8/11|1166|0|0|0|
|full gate|10/11|1297|185671|324|102|
|frequency scan|8/11|1166|247143|0|359|
|frequency index|8/11|1166|228844|86|236|

The frequency methods fail to rescue the small mixed workloads under the same guard. Indexed rescues the p=5 broad representation count (25 versus 51) but the full gate achieves that with less conversion work. All policies stop after 17 steps on the new 2^7 alternating-depth workload. The sparse frequency splitter is useful for certain static inputs but is not an improved default evolution policy at these budgets. Keep the full gate as incumbent. All completed trajectory certificates are checked, with dense references for N<=128.

## Post-hoc finite-capacity rescue

A separate correctness safeguard is possible when the ambient dimension N fits the hard state limit H. A full orthogonal partition can have at most N nonzero atoms, by orthogonality in N dimensions, even if the original dictionary has more than N terms. When the gated candidate would exceed H and N<=H, allow a full partition attempt with work cap 10000 and accept a valid orthogonal output within H, even if the usual improvement margin is missed. The orthogonal pruning error still fits the original per-step allowance. The extra work cap is an explicit new policy choice; it is not an equal-work competitor to the original four arms.

RESCUE.json: six small alternating-depth workloads, including the development failure, three additional seeds and two new dimensions. The prior gate completes 1/6; rescue 6/6. Development 2^7 progresses 17->128 steps, 128 final amplitudes, 111 rescues; the three fresh seeds progress 20,18,17->128. The p=5,N=25 hard-cap case progresses 9->128. The p=3,N=81 case already completes. All dense error bounds pass. This is a fallback to full finite state capacity, not compression. It does not apply when N>H, and the work cap can still fail.

## Hosted replay status

HAD-QFT-08 original strict receipt comparison failed on GitHub run 46174442597, at LONG_HORIZON.rows.17.peak. Run 46175297297 passed strict primitive checks and a separately defined trajectory invariant replay, requiring identical completion/stopping outcomes, state caps and error bounds. Fourteen path-dependent field differences were logged, confined to one hybrid row (peak 116 vs archived 117; cumulative bound 0.01627879 vs 0.01618268). The archived isolated-runtime receipts were preserved. This is not strict cross-runtime equality. The divergence is consistent with FP-sensitive greedy decisions; the exact cause was not isolated. The revised test records all observed discrepancies rather than silently accepting identical-receipt claims. HAD-QFT-09 hosted replay likewise distinguishes strict primitive comparisons and trajectory invariants.

## Reproduce

    node replay.mjs

No new hardware experiments. Next research: exact local sibling coalescence and an orthogonal wavelet/packet normal form that can undo refinement, with certified bounds on search work; separate process RSS/timing trials. Frequency-only splitting without coalescence has not established a long-horizon advantage.
