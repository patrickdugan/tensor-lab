# HAD-QFT-12 — Rollout-free structural admission

CPU-only follow-up to HAD-QFT-11. No QPU or paid inference.

## Exact next-radial generation count

Write a current position-domain normalized modulated coset atom as A(l,a,b), with coefficient c. Under positive Fourier transform its support residue is (-b) mod p^(n-l), its support depth is n-l, and its coefficient magnitude is unchanged. Thus the Fourier atom has zero support residue iff b=0. For a nonzero support residue, radial multiplication produces one term. For a zero residue, lazyRadial emits one base term plus min(R,l) nested projector terms, with global cutoff R determined by

    L = sum_{A: b=0,l>0} |c_A|,
    R = least nonnegative integer up to n with 2 L p^(-(R+1)/2) <= epsilon,
        or n if no smaller R qualifies.

Here epsilon is the per-step tail allowance. The cutoff does not depend on the radial angle. The generated term count, before identical labels merge, is exactly

    G(M) = |M| + sum_{A in M: b=0} min(R,l).

This assumes the canonical dictionary of nonzero terms, the HAD-QFT-07 lazyRadial expansion, and exact arithmetic. For the implementation, floating point rotation of coefficients can affect cutoff selection on exact threshold boundaries. This counts generated terms, including terms that vanish or merge. It is not a count of surviving atoms or a lower bound on arbitrary simulation algorithms.

Evaluate G with two scans of the dictionary and a cutoff loop, without a Fourier transform, radial expansion, or dense state. PRIMITIVE.json verifies generation and cutoff equality against actual lazyRadial calls in 168 random dictionary fixtures (p=2,3,5 and exponents through 255). Zero term-count discrepancies.

## Direct admission policy

Reuse the event schedule from HAD-QFT-11: a known initial fragmentation event (dual-domain coalescence candidate), and one Fourier-domain orthogonalization candidate at step four if n>=31. Skip Fourier conversion if the extra generated terms predicted by G are less than twice the current atom count. Use the previous conversion guard min(10000,32K), where K is the soft atom target. Reject unavailable, empty or hard-cap-exceeding candidates.

Define the one-step proxy S(M)=6|M|+G(M). After a candidate conversion, compute its proxy. Admit if S falls, the candidate has at most 3K atoms, and

    min(16,T-t) * (S(M)-S(candidate)) > W_observe,

where W_observe includes the modeled scans, candidate conversion and dictionary-sized Fourier transform proxies. Then immediately run the original gated evolution from the selected representation. No competing rollout is evaluated. The coalescence residual is charged to the first step's pruning allowance. Unsuccessful conversion and observation costs are included in paid_work. Geometry work counts scans and cutoff iteration; other metering follows HAD-QFT-11. The factor 6, credit horizon 16, pressure threshold and 3K gate are heuristic choices, not mathematical future-cost guarantees. A decrease in G is a certificate about the next radial generation only. The 16-step amortization rule is an extrapolation.

## Matched campaign

CAMPAIGN.json: 30 workload configurations, three policies each, 90 trajectories. Nine development cases from HAD-QFT-11, thirteen transfer cases (nine new seeds plus four additional settings), eight horizon cases at 32 or 256 steps. The transfer families remain related to prior development. Same initial states, known operator schedules, hard and soft caps, pruning allowance 0.07 and lazy-tail allowance 0.03 across paired arms. No finite-capacity fallback. The incumbent and early planner are unchanged; the direct policy has zero competing rollouts. Small-state trajectories use independent dense references, large-state trajectories use analytic error budgets and Gram-norm diagnostics without dense fidelity comparison. Initial fragmentation setup is excluded symmetrically.

| set | configurations | incumbent paid work | early paid work | direct paid work |
|---|---:|---:|---:|---:|
| development |9|1879403|1117622|1136312|
| transfer |13|3081304|1919250|1901048|
| horizon |8|2490962|1532003|1514169|

All 90 complete. Direct reduces transfer work about 38.3% relative to incumbent and about 0.95% relative to early lookahead; on horizon variation about 39.2% relative to incumbent and 1.16% relative to early. On development direct costs 1.67% more than early. Direct switches more often and can select a worse future trajectory despite a better immediate score. A localized p=2,n=31 fragmented input regresses versus incumbent; initial coalescence can prevent the later useful Fourier conversion. Do not claim a per-instance speedup or a universal switching certificate.

Exploratory single sequential Date.now run per arm in the same isolated JS runtime: transfer totals incumbent 4269 ms, early 2416 ms, direct 1873 ms; horizon 3682,1945,1848 ms. These are uncontrolled runtime observations, not independent process benchmarks. Work units mix different primitives and are not exact CPU instructions. Peak process RSS, hardware identification, order randomization and independent repeated timings are outstanding.

## Post-hoc initial fragmentation ablation

ABLATION.json: eight new fragmented configurations, four policies, 32 trajectories. Compare incumbent, early lookahead, direct, and direct with initial coalescence disabled (fourier_only). Same inputs and budgets. All 32 complete.

| mode | paid work |
|---|---:|
|incumbent|2715676|
|early|2063264|
|direct|1297806|
|fourier_only|2092079|

The full direct policy has the best aggregate on this ablation, driven in part by the large n=255 alternating-depth case (incumbent 1084654, direct 282799, error certificate 0.07675808 -> 0.00038043). However, direct regresses on both p=2,n=31 localized cases; Fourier-only solves those regressions. Conversely, removing coalescence prevents a useful Fourier conversion in the p=3,n=127 mixed and p=2,n=255 alternating-depth cases. No uniform initial-event policy is established. This ablation was motivated by the primary campaign and is not an independent preregistered confirmation. Preserve the full direct policy as an experimental candidate, not a globally safe default.

## Reproduction

    node replay.mjs

The replay checks primitive generation counts, exact workload identity, completion, caps, cumulative budgets, norm/dense diagnostic tolerances, direct event logic and zero competing rollouts. It logs differences from archived runtime receipts; the aggregate transfer claim is checked separately. Prior HAD-QFT-11 hosted run 46176499613 passed trajectory/accounting and transfer gates (38.036% modeled-work reduction, 9 wins), with strict receipt match false (149 differences). New hosted replay status must be checked separately.

Next: derive an operator-dependent admission rule for the initial fragmentation event, with a prospective evaluation and controlled CPU/RSS benchmarks. The initial event changes later dictionary geometry, so the one-step proxy cannot certify its long-term benefit. A lower bound on avoided subsequent work under a frozen operator class would be a stronger result than tuning more thresholds. No general quantum simulation speedup, rigorous floating-point interval certificate, or arbitrary-state compression claim.
