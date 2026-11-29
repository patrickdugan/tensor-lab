# HAD-QFT-16 — Symbolic phase prefixes and mask-localized omitted mass

CPU-only continuation of HAD-QFT-15. No QPU jobs or paid inference.

## Scope

The comparator is the HAD-QFT-15 baseline: adaptive lazy radial expansion in Fourier coordinates, arbitrary Fourier coset phase masks, arbitrary conjugated position coset phase masks, and budgeted L1 coefficient deletion. It does not include arbitrary orthogonal repartitioning. Reuse the twelve HAD-QFT-15 configurations and their known schedules, two symbolic prefix settings for each applicable configuration. No claim of independent family-level transfer.

Let x=p^(-1/2). The full symbolic shadow B evolves under the radial multiplier and zero-residue Fourier masks; it omits all other frequency masks and all position masks. The prospective uncertainty E bounds canonical coefficient l1 distance from the actual baseline X to B. All phases and coefficients are evaluated in binary64; exact identities refer to mathematical arithmetic. No interval rounding certificate.

## Closed-form source contributions

Let H be the cumulative radial angle and Z_h the accumulated phase angle of zero-residue masks of depth h. The phase on valuation shell k (including zero at k=n) is

    F_k = exp(i[-(n-k)H + sum_{h<=k} Z_h]).

For an initial source A(l,0,b) of coefficient c, the full nested expansion at the current time contains c F_l at its root, and, at depth k=l+r>l,

    c x^r (F_k-F_(k-1))

on A(k,0,b mod p^(n-k)). Telescoping the restrictions on every valuation shell proves the identity. Nonzero-residue sources have fixed valuation and receive a single scalar phase. All source contributions are merged as complex coefficients at equal canonical labels, including collisions between different initial depths. This identity replaces iterative full source propagation with evaluation at requested depths.

Retain relative source depths r<=D; the prefix S is not a physical projection or orthogonal truncation. It is a coefficient approximation to the exact full symbolic B. Uniform omitted coefficient mass is bounded by

    tau = sum_{zero roots with n-l>D} 2|c| x^(D+1)/(1-x).

This bounds the canonical difference after source merging by the triangle inequality. Therefore ||X-S||_1 <= E+tau. The initial B equals X exactly, even though the uniform tau can be nonzero. The refined scheme below removes this artificial initial uncertainty.

Maintain cumulative H and a sparse map of nonzero mask-depth offsets. Reconstruct needed phases in depth order, then evaluate and merge only the prefix contributions. Cache the result until a phase update changes it. The prefix uses at most O(K(D+1)) contributions and O(K(D+1)+Z) stored data for K initial labels and Z mask breakpoints, apart from the existing prime-power context and audit receipts. Sorting the breakpoints and occupancy items and revisiting sources incur additional cost. The certificate does not enumerate ambient p^n labels; validation may materialize the full zero-path shadow through depth n, which is a separate audit computation.

## Radius propagation and cutoff interval

Use the HAD-QFT-15 collective occupancy bound with S and total radius E+tau. The actual zero-residue nonsingleton mass is at least max(0,L(S)-E-tau), giving an adaptive cutoff floor Rlo; its corresponding upper endpoint gives Rhi. The full shadow mass is at most L(S)+tau. Under a radial angle theta with beta=|exp(i theta)-1|, propagate

    E' <= [1+beta*x/(1-x)] E
          + beta*(L(S)+tau)*x^(Rlo+1)/(1-x),

omitting the second term if Rlo=n. This bounds the discrepancy between the baseline's actual truncated radial coefficient map and the full radial map of the conceptual shadow B, because all omitted descendants begin beyond the lower cutoff. The shadow update is just H += theta. Unlike HAD-QFT-15, no shadow rollout at a guessed cutoff is needed.

For any mask with chord magnitude delta, its coefficient map has induced l1 norm at most 1+delta*x (also under Fourier conjugation). A zero-residue Fourier mask is included exactly in the shadow by updating Z_h. For any omitted mask, charge

    E' <= (1+delta*x) E + delta * (sum_{A in S} |S_A| ||P A|| + tau).

Here P is the coset projector in the appropriate domain, and the sum of magnitudes bounds the coefficient injection, since each source term projects to at most one normalized restriction. Add the known baseline per-step pruning allowance. Stop forecasting when the total radius reaches 2; future contribution to the generation lower bound is zero. The audit executes the baseline independently to check actual cutoff, coefficient difference, and generated terms.

## Phase-aware omitted mass and reverse support intervals

The uniform tail can be tightened without expanding omitted depths. At depth k>l,

    |F_k-F_(k-1)| = chord(H + Z_k),

with chord(t)=2|sin(t/2)|. Away from the sparse breakpoints it is simply chord(H). A source tail sum therefore decomposes into a geometric series and a correction at each breakpoint. Source tails are summed conservatively without assuming their cancellations.

For the mask-specific injection, intersect the omitted zero path of each source with the support of the mask. For a Fourier mask of depth h and nonzero residue a, only k<=v_p(a) intersects, and each projection multiplies magnitude by x^(h-k). For the zero residue all depths intersect, with projection factor x^max(0,h-k). In position coordinates the inverse-Fourier support is b mod p^(n-k). If the mask residue is incongruent to b modulo p^h, intersection requires n-k<=v_p(a-b); otherwise all depths intersect. Projection factor is x^max(0,h-(n-k)). Multiplying by the source weight x^(k-l) makes the range weight constant, geometric with ratio x, or geometric with ratio x^2, on at most two contiguous depth ranges. Compute the finite series and add breakpoint corrections only for depths within each range. This is a reverse-support query for possible omitted contributions to a mask, not a complete backward dependency graph through arbitrary noncommuting operators.

Use the dynamic phase tail in the cutoff interval and occupancy radius, and the mask-localized tail instead of uniform tau in the omitted-mask injection. In exact arithmetic the sum is nonnegative; the binary64 implementation clamps a tiny negative roundoff residual to zero. Numerical validation tolerances do not constitute rigorous outward rounding.

## Executed results and accounting

PRIMITIVE.json: 60 diagonal source fixtures (eight diagonal updates each) across p=2,3,5, maximum full symbolic-vs-explicit coefficient l1 discrepancy 5.12e-16; all prefix-tail checks pass.

CAMPAIGN.json: 19 trajectories at relative depth D=min(n,16) or min(n,32), unique settings only. TAIL.json: 19 trajectories at D=min(n,12) or min(n,24), unique settings only, plus 6432 exhaustive small mask support/phase-tail checks, maximum observed excess 4.17e-17. These are matched configurations, not a new independent statistical sample. All baseline runs and ledger checks pass. Small baseline states are checked against dense DFT evolution in the coarse symbolic audit; the refined audit checks coefficient/cutoff and tail bounds against the same baseline and full analytic zero-path shadow. The large states lack an ambient reference. The strong prior-family fixtures still exhaust the uncertainty radius early.

The first localized-tail audit accidentally mutated its reference dictionary via a shallow Map copy. The comparison was corrected by cloning atom records through add. A second accounting defect allowed the occupation work field to overwrite the total observation work, and the audit's precheck populated a cache before charging reconstruction. Both were corrected, then the numerical work receipts were regenerated. The earlier intermediate work counts are superseded by these final receipts.

The modeled ledger work counts source/depth scans, phase reconstruction and breakpoint sorting, cutoff scans, occupancy sorting proxy, tail-range and breakpoint visits, mask-prefix projections, and radius updates. It does not count all arithmetic or allocation operations, BigInt complexity, cache traffic or actual CPU cycles. The candidate work is the prior modeled fixed-packet construction, generated terms and mask checks.

Selected matched weak phase fixture p=2,n=127,T=32 (actual baseline 17904 generated terms, 714 pruned terms):

| ledger | lower bound | ledger work | candidate work | net after charges |
|---|---:|---:|---:|---:|
| explicit track (QFT15) |5481|105508|3060|-103087|
| symbolic D=32 |5447|18341|3060|-15954|
| phase-aware D=12 |5009|8555|3060|-6606|
| phase-aware D=24 |5469|14401|3060|-11992|

The depth-12 phase-aware option reduces modeled ledger work 12.33x and retains 91.4% of the explicit ledger's lower bound. The depth-24 option retains 99.78% at greater cost. All 38 tested admissions remain negative after ledger and candidate charges. The improvement concerns the cost of the certificate itself. No profitable switch, measured CPU speedup, or independent process RSS result is established.

## Next direction

The symbolic shadow is now inexpensive enough to motivate analytic occupancy over geometric coefficient intervals. Instead of reconstructing and sorting every protected label, use sparse phase breakpoints, source-modulation collision depths, and a dual fractional-knapsack threshold. For a deletion budget E and weights g_i, any lambda>=0 yields the surviving-work lower bound sum_i min(g_i,lambda*|c_i|)-lambda*E. Integrate it over geometric runs and use a small number of candidate thresholds, with all observation work charged. Strong noncommuting defects still cause early abstention, and arbitrary representation rewrites remain outside the comparator. Another direct optimization is aggregating the radial generation kernel before emitting repeated descendant labels; that would change the baseline cost and requires a separate matched benchmark.

## Replay

    node replay.mjs

Replay checks primitive identities, cutoff and coefficient bounds, all support-tail checks, baseline completion and the charged-work admission results. Floating receipt differences are logged separately. Prior HAD-QFT-15 hosted run 46250061316 passed. New HAD-QFT-16 hosted status is a separate gate. No incumbent change.
