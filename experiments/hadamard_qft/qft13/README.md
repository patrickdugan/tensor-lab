# HAD-QFT-13 — Restricted-class future radial work certificates

CPU-only continuation of HAD-QFT-12. No QPU use or paid inference.

## Scope

The certificate applies to an initially single normalized modulated Fourier-domain atom supported on the zero residue modulo p^l, with modulation b, coefficient magnitude one, and a known schedule of radial Fourier multipliers and nested zero-residue phase masks. All mask and radial angles are integer multiples of 2*pi/q with a fixed integer q. Global scalar phases are harmless. The baseline repeatedly invokes the existing lazyRadial expansion and phaseMask, with no pruning, repartitioning or intervening nontrivial position-space masks. The result is about generated radial terms for that particular algorithm; it does not lower-bound all simulators or the general HAD-QFT-12 incumbent.

## Prefix persistence and exact lower bound

Let m=n-l and let A_r denote the restriction of the initial atom to the zero cell at depth l+r, normalized, with its modulation reduced modulo p^(m-r). The normalized child restriction coefficient is p^(-r/2), without an additional phase for a zero residue. A diagonal multiplier constant on the valuation shells has unit phases f(r) on the exact depth-r shell, with f(m) the phase at zero. Its exact nested projector expansion acting on the root has coefficients

    c_0=f(0),
    c_r=p^(-r/2)*(f(r)-f(r-1)), 1<=r<=m.

This follows by telescoping on each exact valuation shell. For cumulative diagonal evolution, f is the product of the successive shell phases. All radial expansions and nested zero-coset masks move terms only to equal or greater depth. In particular the root coefficient retains magnitude one. The global cutoff of each lazyRadial invocation is therefore at least the root-only cutoff R (least nonnegative integer up to n satisfying 2*p^(-(R+1)/2)<=epsilon, or n if none smaller). For every prefix r<=min(R,m), all contributions to its coefficient arise at smaller or equal depth and use relative depths <=R. They are never omitted by the radial cutoff. Induction gives the same coefficients on that prefix as the full exact expansion. Pruning would break this argument and is forbidden in the baseline.

Let Delta_r(t) be the integer modular difference of the cumulative phase exponents on shell r and shell r-1 before step t. A radial angle 2*pi*h/q increments every Delta_r by h; a zero-coset phase mask of angle 2*pi*v/q at depth l+r increments only Delta_r by v. Consequently prefix r is occupied exactly when Delta_r(t) is nonzero modulo q. Every such atom generates at least 1+min(R,m-r) terms in the next radial operation. Including the persistent root, we obtain

    B_t = 1+min(R,m) + sum_{1<=r<=min(R,m), Delta_r(t)!=0} (1+min(R,m-r)).

Sum B_t over all future radial calls to get a lower bound on baseline generation. The proof is in exact mathematical arithmetic. The implementation computes phases and weights in binary64; threshold boundary rounding is not interval certified. Exact modular occupancy is an analytic lower bound; in floating-point execution, tiny numerical cancellation residues may produce extra terms (seen in cancellation controls), and the empirical checks ensure the observed count never violates the bound on the tested fixtures.

## Stable candidate and charged work

Split the root along its zero-residue path for d levels, retaining every nonzero sibling. If d<m, discard the remaining zero cell, whose vector norm is exactly p^(-d/2). If d=m, retain the singleton zero cell, giving zero switch error. The retained dictionary has K=(p-1)d+1{d=m} atoms. Each retained support is contained in one valuation shell, including the singleton when present. Every allowed frequency mask is constant on every retained support. Hence all future operations multiply each coefficient by a scalar unit phase; there is no extra radial expansion and K terms are generated per step. The switch error stays fixed under the exact diagonal unitaries.

Choose the smallest d up to m meeting the switch allowance (or d=m for exact full split). Construction uses p*d projector calls. A conservative charged generation comparison is sum B_t - T*K - p*d. This mixes generated-term and projector-call counts under an explicitly chosen unit-work model; it is not a runtime lower bound. The candidate is not renormalized.

## Sparse modular histogram

The first implementation scans all protected prefixes each step. To avoid this, decompose Delta_r(t)=H(t)+O_r(t) mod q, with common cumulative radial increment H and a per-prefix mask offset O. Maintain a histogram keyed by O, storing the sum of weights 1+min(R,m-r) and occupancy counts. All prefixes with zero Delta are in one bucket at -H mod q. Subtract its weight from the total, add the root contribution, then update H and the buckets for just the masks at protected depths. Integer modular operations are exact for the validated safe integer inputs. This computes the same lower bound with O(T+R+E) histogram operations, plus O(d) cutoff-selection work, using O(R) mutable state (the audit also retains O(T) step receipts). BigInt label processing, dictionary/hash overhead, phase schedule construction and binary64 coefficient operations are not captured by this complexity statement.

The fast certificate charges a modeled observation count R+d+rmax+T+maskEvents+2*updates for cutoff/depth scans, initial buckets, step observations, masks and two bucket changes per nontrivial update. The admission test is positive net savings after this charge. This is a precise test under the declared work model, not a full CPU cost certificate.

## Executed evidence

RESTRICTED.json: 16 single-root workloads, monotone and alternating-sign cancellation schedules, p=2,3,5, exponent through 255, up to 256 steps. All baseline generated counts meet the per-step lower bound; candidate count and dictionary size stay fixed with zero tail error. Small ambient cases compare dense state vectors every step; large cases use analytic construction and Gram norm diagnostics. The four operator applicability controls pass.

PHASE_COUNT.json: fast certificate matches the direct per-prefix certificate in all 16 original workloads; 24 additional signed/wrapped modular phase schedules (q=5,7,13) agree with the direct count and satisfy the observed per-step baseline bounds. Two malformed/out-of-class schedule controls reject. Fast admission after its modeled observation charge accepts 12/16 original cases and 12/24 wrapped controls.

Selected monotone schedules (switch cap 0.01, baseline total tail allowance 0.03):

| p,n,T | observed baseline generated | candidate generated | retained atoms | certified lower bound on baseline generated | net lower bound after modeled conversion and observation |
|---|---:|---:|---:|---:|---:|
|2,31,64|29929|896|14|28627|27241|
|2,127,128|385739|1792|14|92610|90232|
|3,127,128|250509|2304|18|36720|33894|
|5,127,128|177963|3072|24|18300|14738|
|2,255,256|1755773|3584|14|214484|209914|

The binary n=255 candidate has switch error 0.0078125. The larger observed generation difference is not the certified lower bound. Small prime-base cases can be unprofitable after observation costs. Cancellation controls have a smaller mathematical lower bound; their binary64 baseline can retain redundant near-zero terms and therefore generate more than the exact prefix count.

## Applicability to the previous campaign

The prior HAD-QFT-12 CAMPAIGN.json contains 30 distinct workload configurations, totaling 3,968 schedule steps. Using the same scheduler, the restricted-class guard rejects every step because each contains a nontrivial position-space phase mask. None is covered by this theorem, even before checking the single-root/no-pruning preconditions. The certificate does not establish prospective savings for those earlier experiments. The coverage audit uses the actual frozen schedule parameters, not inferred operator labels. No default policy is changed.

No new independent CPU/RSS benchmark, arbitrary-state theorem, QPU result, or priority claim. The next useful mathematical problem is to extend prefix protection to sparse noncommuting masks by a leakage/perturbation certificate, or find a short exact invariant operator interval within a broader schedule. Generic greedy representation switching remains heuristic.

## Reproduction

    node replay.mjs

Replay checks integer lower-bound and admission counts, per-step certificates and dense-reference tests, and logs any differences from archived binary64 receipts. Hosted run status is separate. HAD-QFT-12 hosted run 46246873860 completed successfully before this work.
