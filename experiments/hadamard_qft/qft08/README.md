# HAD-QFT-08 — Orthogonal coset recompression and long-horizon stress

CPU only. Builds on HAD-QFT-07. No QPU or paid inference.

## Construction

A modulated coset atom A(l,a,b) is supported on a residue class modulo p^l. Two support cells are disjoint or nested. Build a residue trie whose internal nodes are proper ancestors of at least one input atom support. Propagate every local Fourier coefficient through each split using the exact child-restriction identity from HAD-QFT-07; merge identical local labels at each node. At a terminal cell, distinct modulations are orthogonal by character orthogonality. Terminal cells are disjoint. The resulting dictionary is therefore an orthonormal family, and its sum equals the original vector in exact arithmetic. This includes exact cancellation of redundant representations. The conversion is not a minimum-size decomposition. A deep defect can force a broad atom to split into many cells.

The squared norm of any discarded subset of the orthogonal dictionary is exactly the sum of squared coefficient magnitudes. Use this L2 quantity as the local error allowance, and add it to the cumulative tail and pruning error budget by unitarity of the intended full evolution. The L1 bound from HAD-QFT-07 remains valid for the original, possibly overlapping representation.

The work guard counts ancestor-path insert attempts, trie visits, projected coefficients, and terminal emissions; it is a bounded search heuristic, not a byte-level memory bound. The conversion returns failure without modifying the input if the guard is exceeded. All mathematical identities are implemented in binary64 complex arithmetic with exact BigInt labels; no directed-rounding certificate or universal floating-point error bound.

ORTHOGONAL.json: 96 randomly generated small input dictionaries across p=2,3,5, 46,007 pairwise orthogonality checks, maximum dense reconstruction error 3.97e-16, maximum observed overlap zero, maximum norm discrepancy 5.56e-16. Every L2 discard was compared against dense state difference. Exact cancellation and work-cap controls pass. Conversion expands the input count by a mean factor 2.142, maximum 5.529, in these fixtures.

## Long-horizon protocol

Seven deterministic workloads, each with 128 requested steps (one radial Fourier multiplier and three sparse phase masks, including one in Fourier coordinates, per step). Mask depths are near n for localized schedules, varying up to five for mixed schedules, and one or two for broad schedules. Each step's mask parameters are generated from a fixed seed and step number. Same initial state and schedule across policies. Lazy radial tail allowance 0.03 in total, per-step allowance 0.03/128; pruning allowance 0.07 in total, per-step allowance 0.07/128. Target sizes K=16,24,64 are soft; the experiment stops before admitting a state exceeding a hard retained dictionary limit (96 or 256). Intermediate dictionaries can exceed this limit. The aborted transition contributes attempted work/peak statistics but is not included in the retained trajectory certificate. Orthogonal conversion work cap 10,000.

Policies: ordinary L1; orthogonal conversion then L2 (fallback to L1 on conversion cap); greedy hybrid choosing smaller retained count and then lower local bound. For N<=128 use independent dense DFT evolution at every completed step and verify cumulative error. For larger systems check Gram norm, budget, and state representation statistics; there is no dense fidelity reference. Peak coefficient mass, generated terms, conversion work and stopping reason are in LONG_HORIZON.json.

| system/family | L1 steps | orth steps | hybrid steps |
|---|---:|---:|---:|
|2^6 mixed|29|128|128|
|3^3 mixed|122|128|128|
|5^2 broad|128|128|128|
|2^31 localized|128|15|128|
|2^127 localized|128|13|57|
|2^31 mixed|128|128|128|
|3^31 broad|128|128|128|

Orthogonal conversion reduces overcompleteness on small systems, but fragments deep localized supports. Greedy hybrid can make harmful choices because small current size does not imply small future size. On 2^31 mixed the orthogonal policy reduces peak coefficient mass from 13.48 to 5.44 but generates more radial terms. On 2^127 localized the L1 policy completes with 64 atoms and certificate 0.025597; orth and hybrid stop. On 3^31 broad L1 finishes with 44 atoms whereas orth retains 64. No general bounded-growth claim.

## Selective gate

After examining the original seven workloads, add a conservative admission rule:

1. Compute the L1 candidate.
2. If it meets K, use it without orthogonalization.
3. Otherwise try orthogonalization with work limit min(10000,32K).
4. Accept the orthogonal candidate only if its pre-prune size is at most 4K and its retained size is at most 0.8 times the L1 candidate size.

This rule is heuristic and was chosen using the development suite. Apply it to the seven original schedules and a new deterministic seed per family (original seed +100003), with an L1 comparison on the new seeds. GATE.json records all 21 outcomes. The gated policy completes 7/7 on each set; L1 completes 5/7 on new seeds. All four large new-seed workloads take precisely the L1 path, including localized 2^127; the three small workloads admit orthogonal states. For the new-seed mixed 2^6 and 3^3, L1 stops at 30 and 95 steps, while gated completes 128 with 48 and 27 retained atoms respectively. Gated broad 5^2 finishes with 25 atoms vs L1's 51. The target remains soft, and this is seed transfer on the same workload families, not blind family-level confirmation. The gate is a suitable default for this suite only.

TIMINGS.json and GATE_TIMINGS.json contain exploratory Date.now wall times in the isolated JS runtime. The original hybrid localized 2^31 took about 1.67 s vs L1 0.19 s due to attempted conversion work; gated avoids those attempts. Timings include audit work and dense checks where present, do not control runtime hardware, and are not comparable across stopped and completed runs without accounting for completed steps. Peak process RSS was not available in this environment. Counts measure dictionary state, not bytes of all live objects. Hosted replay verifies numerical results, not timing reproducibility.

## Reproduction

    node replay.mjs

All deterministic receipts are checked; timestamps are excluded. Prior HAD-QFT-07 hosted CI succeeded. New hosted CI status must be checked separately.

Next research: a frequency-aware local basis that splits only overlapping nonorthogonal modes, rather than the entire support partition; a hierarchical phase defect representation with local orthogonal rotations; fixed independent long-horizon workload families, process-isolated RSS and timings. The current results establish a useful bounded admission policy, not sustainable compression for arbitrary noncommuting evolution.
