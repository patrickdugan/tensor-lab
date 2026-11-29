# HAD-QFT-15 — Multi-source sparse coefficient ledger

CPU-only continuation of HAD-QFT-14. No QPU jobs or paid inference.

## Scope and exact coefficient model

A dictionary denotes a vector as a finite sum of normalized modulated coset atoms. Equal atom labels are merged coherently. A source ledger retains separate complex contributions from each initial atom, but computes all mass, cutoff and occupancy bounds using their sum. In particular it does not count different source contributions to the same label as separate occupied baseline atoms.

This campaign applies to a declared baseline consisting of lazy radial Fourier multiplication, arbitrary Fourier coset phase masks, arbitrary position coset phase masks implemented by Fourier conjugation, and L1 coefficient deletion at the end of each step. Both the actual baseline and ledger live in Fourier coordinates between steps. The baseline uses its own adaptive radial cutoff and greedy L1 prune with soft target K. It does not use the original gated orthogonal repartitioning policy. The prior-family fixtures reuse the original scheduler and initial-state construction with new seeds and 16-step horizons. Thus they test the relevant operators and L1 pruning, not exact replay of the entire HAD-QFT-12 policy.

Exact re-expressions of a vector can change its canonical coefficient map substantially because the dictionary is overcomplete. The ledger cannot pass through an arbitrary orthogonal/coalescence rewrite on the basis of a state error bound. Such a rewrite needs a coefficient-space displacement bound, explicit transformation of the ledger, or a reset at a known dictionary. This remains a limitation.

## Unknown adaptive cutoff and uncertainty radius

Let X be the actual canonical coefficient map, C the coherently merged shadow map, and E>=||X-C||_1. The zero-residue coefficient mass of X (excluding depth n) lies between max(0,L(C)-E) and L(C)+E. The lazyRadial cutoff is monotone in this mass for a fixed tail allowance. Compute Rlo and Rhi from these endpoints. Every possible actual cutoff lies in this interval.

The radial coefficient map at a fixed cutoff has induced l1 norm at most

    alpha = 1 + beta*x/(1-x),
    x = p^(-1/2), beta = |exp(i theta)-1|.

Each zero-residue parent emits a base phase and descendants with coefficient magnitudes bounded by beta*x^j times the parent's magnitude. Propagate the shadow at Rlo; bound the discrepancy with any actual cutoff <=Rhi by summing the possible extra descendants of each coherently merged shadow coefficient:

    E' <= alpha E
          + beta sum_{A: a=0} |C_A| sum_{j=Rlo+1}^{min(Rhi,n-l_A)} x^j.

This follows by inserting the actual-cutoff linear map of C between the actual and shadow outputs. It uses no observed future cutoff. For arbitrary coset phase masks, the coefficient-map norm is at most 1+delta*x, delta=|exp(i theta)-1|: contained/disjoint atoms have scalar action, and partial intersections add a normalized restriction with depth increment at least one. The bound is preserved under Fourier conjugation because the atom transform is a label bijection with unit-modulus scalar factors.

The track mode propagates every source through each mask. The ignore_position mode omits position masks in the shadow and adds an error injection bounded by delta times the sum of magnitudes of projected *merged* shadow atoms in position coordinates. The actual baseline still executes all masks. Both modes trim the shadow after each primitive to at most shadowCap distinct merged labels, by deleting those labels from every source. Add the discarded merged coefficient l1 mass to E; exact cancellation labels can be removed at zero cost in exact arithmetic. The baseline's known per-step L1 pruning allowance is added to E regardless of the actual future amount deleted. This makes the ledger prospective conditional on the frozen schedule and initial dictionary. The audit separately executes the actual baseline and compares coefficient distance and cutoff intervals. It does not supply baseline cutoffs or pruning outcomes to the ledger.

Stop forecasting when E reaches the chosen radius limit 2; subsequent lower-bound contribution is zero. This is conservative abstention. Source entries and transient dictionaries may exceed the shadow label cap; the cap is not a byte-level memory guarantee.

## Collective occupancy certificate

For each shadow label i with magnitude a_i>0, define g_i=1+min(Rlo,n-l_i) if its support residue is zero, and g_i=1 otherwise. An actual dictionary missing that label must spend a_i of the l1 coefficient-error allowance. Therefore the absent subset D satisfies sum_{i in D} a_i<=E. Let L* be the maximum possible lost work sum g_i over such subsets. The next actual generated-term count is at least sum_i g_i-L*. Unknown extra actual labels can only increase generation.

Upper-bound L* with fractional knapsack (sort by decreasing g_i/a_i and spend the mass allowance). The resulting lower bound, conservatively integer-rounded, can be combined with the individual test sum_{a_i>E} g_i. This is sound in exact arithmetic for the declared coefficient comparator. It captures cases where many individually uncertain atoms cannot all disappear together. A global state-vector error cannot substitute for E. A strict arithmetic interval version would need directed rounding for magnitudes, sorting ties, cutoff comparisons, and accumulation; the current binary64 implementation is checked numerically with tolerance.

## Executed ledger evidence

LEDGER.json: 12 configurations x two shadow modes = 24 trajectories. All completed their declared 16 or 32 baseline steps without hitting the retained-state guard (512). The shadow uses 32 merged labels and a 2.0 radius stop; tail and pruning budgets each 0.03. All verified cutoff intervals, coefficient l1 bounds, collective generated-term lower bounds and small dense vector checks passed. The six weak-perturbation configurations have complete shadow coverage in both modes. Stronger prior-family schedules exhaust the coefficient radius after 2 to 6 steps. The prior-family comparator performs only L1 deletion, so these are not claims for orthogonal repartitioning.

Example: binary n=127, two phase-shifted zero roots, 32 steps, track mode. Actual baseline generated 17904 radial terms with 714 L1 pruning removals. Individual occupancy lower bound 3672; collective 5481 (49.26% stronger), ledger work 105508 modeled units. The ignore-position version obtains the same bound with modeled work 105161. Thus the explicit source-aware ledger itself costs much more than the lower bound on avoided work. This is a useful mathematical certificate, not an efficient admission mechanism yet.

## Fixed packet candidate for general masks

Split each zero-residue nonsingleton Fourier atom along its zero path, retaining nonzero sibling cells. Choose a common refinement limit using total root coefficient mass and switch allowance; retain the singleton at full depth, otherwise discard the remaining zero tail. The sum of omitted normalized atom coefficient magnitudes bounds the initial vector error. Keep other atoms unchanged. Candidate source terms may overlap; they are not claimed orthogonal. All retained atoms lie inside a valuation shell, so radial hopping acts on each by a scalar.

For any position or Fourier coset mask, let f be the squared fraction of a normalized atom supported inside the mask. Compute f from exact residue intersection and relative cell sizes. The mean phase on the atom is z=(1-f)+f*exp(i theta). Replace the mask action on this individual term by the constant unit phase u=z/|z| (arbitrary unit phase when z=0). The squared local atom error is

    (1-f)|1-u|^2 + f|exp(i theta)-u|^2 = 2(1-|z|).

Evaluate the chord-distance form for numerical stability. Fully contained or disjoint terms are exact; partial intersections incur the above residual. Multiply by the coefficient magnitude and sum across terms and masks; add the initial split error. Exact target unitarity gives a bound on the trajectory vector error via telescoping. The scalar replacement on a set of overlapping terms need not be a unitary on their span; the proof only uses constant per-term magnitudes and target unitarity. No renormalization. The forecast is computed from geometry and the known masks without an ambient state or baseline rollout.

CANDIDATE.json: 12 counterfactual fixed-dictionary runs on the track-ledger configurations. Eight have state-error certificate <=0.03, including binary n=127 prior-family localized and alternating-depth schedules (13 source atoms; error about 0.009375). Four stronger/broader configurations fail the accuracy gate. Dense checks on small systems and final Gram-distance checks against the pruned baseline pass within tolerance. Large-system results use analytic vector bounds, not independent ambient fidelity references.

The conservative admission objective subtracts candidate generated terms, candidate mask checks, splitting projector calls, and all ledger observation/propagation work from the certified baseline generated-term lower bound. These heterogeneous operation counts are an explicitly declared model, not elapsed CPU costs. The candidate mask-check count assumes its geometry/phase work can be reused at execution, rather than charging the audit's duplicate forecast and verification. No candidate has positive net modeled savings after the ledger charge, even if accurate. For the n=127 weak fixture the generation lower bound exceeds candidate generation by 4521, but charged net is -103087. The accurate prior-family candidates are promising for representation construction, not certified profitable switches. Do not change the incumbent.

## Independent controls

The collective occupancy relaxation is tested on 96 deterministic small fixtures by exhaustive enumeration of 6984 feasible absent subsets. It improves the individual lower bound on 74 fixtures; maximum slack from the exact subset optimum is four generated terms. In the source-cancellation control 16 separately propagated terms reduce to two merged labels. Counting source terms independently would overstate occupancy.

No new QPU, general quantum simulation claim, controlled CPU/RSS benchmark, or exact floating-point certificate. The main bottleneck is that an explicit source ledger propagates and sorts many terms just to establish a conservative work bound. Next research direction: a symbolic coefficient ledger based on phase-residue breakpoints for zero-path terms and a small reverse-reachable boundary around protected labels, avoiding full shadow propagation. For arbitrary strong defects and representation rewrites, report abstention or reinitialize an observed ledger rather than extrapolate an invalid coefficient radius.

## Replay

    node replay.mjs

Replay checks trajectory completion, coefficient and cutoff bounds, dense checks, collective occupancy, candidate admission outcomes and archived workload identities. Exact numerical receipt differences are logged separately. Prior HAD-QFT-14 hosted run 46249019771 passed; HAD-QFT-15 hosted status is a separate gate.
