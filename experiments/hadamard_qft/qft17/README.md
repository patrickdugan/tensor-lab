# HAD-QFT-17 — Geometric-run occupancy and compiled collision geometry

CPU-only continuation of HAD-QFT-16. No QPU or paid inference.

## Comparator and scope

The baseline remains the HAD-QFT-15 canonical Fourier-domain dictionary with adaptive lazy radial expansion, arbitrary position/Fourier coset phase masks, and budgeted L1 coefficient deletion. The symbolic shadow includes radial and zero-residue Fourier masks, ignoring other masks with a coefficient-l1 error injection. The full shadow is now represented by intervals of magnitudes, not a prefix approximation; there is no omitted-prefix error. Arbitrary dictionary repartitioning remains outside the baseline. Exact arithmetic identities are checked in binary64, without directed-rounding intervals.

## Geometric runs and coherent collisions

Let x=p^(-1/2), H be cumulative radial angle, and Z_k be the accumulated angle of zero-residue masks at depth k. The diagonal shell phase F_k satisfies F_k/F_(k-1)=exp(i(H+Z_k)). A zero-residue root A(l,0,b) with coefficient c contributes c F_l at depth l and c x^(k-l)(F_k-F_(k-1)) at k>l, with descendant modulation b mod p^(n-k). A nonzero-residue root remains at fixed label and coefficient magnitude.

Two zero-root descendants at depth k have the same label precisely when b_i=b_j mod p^(n-k). The first possible collision depth is n-v_p(b_i-b_j), treating zero difference as valuation n. Root activation, root depth successor, collision depth, mask breakpoint and breakpoint successor delimit intervals. Within any nonsingleton interval the active source groups stay fixed and no root activation or nonzero Z_k is inside it. At left endpoint a, define for each coherent group

    D_a = sum_{l_i<a} c_i x^(a-l_i),
    C_a = sum_{l_i=a} c_i.

After factoring out the common unit phase F_a, the combined coefficient is C_a+D_a*(1-exp(-i(H+Z_a))). For a nonsingleton run C_a=0, and the magnitude at k is its left-end magnitude times x^(k-a). The modulation label is the representative b reduced modulo p^(n-k). Root depths and phase breakpoints are singletons. Use a stable real component 2 sin^2(delta/2) and imaginary sin(delta) for 1-exp(-i delta). Coherent complex addition precedes taking magnitudes. This representation is exact in mathematical arithmetic, even with overlapping initial roots and cancellations.

The full shadow's zero-residue nonsingleton mass is the sum of the corresponding geometric series. Mask-specific mass is the sum of coefficient magnitude times normalized atom projection norm. For zero-residue Fourier runs a nonzero mask residue intersects only k<=v_p(a_mask); a zero mask residue intersects every depth. Projection factor is x^max(0,h-k). For a position mask, the inverse Fourier support is b mod p^(n-k), intersecting the mask when n-k<=v_p(a_mask-b) if the residues differ modulo p^h. Projection factor is x^max(0,h-n+k). Consequently the weighted run mass is a sum of at most two finite constant/geometric series, with ratios 1, x or x^2. Nonzero-residue singleton runs use the exact HAD-QFT-15 mask geometry. This avoids reconstruction of individual full-shadow coefficients for observations and defect injection.

## Collective occupancy without sorting the coefficient list

Let a_i be the magnitude of canonical shadow label i, g_i=1+min(R,n-l_i) for zero-residue labels and 1 otherwise, and E a bound on actual coefficient-l1 distance to the shadow. R is a lower bound on the actual radial cutoff, derived from max(0,L_shadow-E). If D is the absent-label set, sum_{i in D} a_i<=E. For any lambda>=0,

    sum_{i not in D} g_i >= sum_i min(g_i,lambda*a_i)-lambda*E.

Proof: for surviving labels min(g_i,lambda*a_i)<=g_i; for absent labels it is at most lambda*a_i. Sum and subtract the budget. This is a feasible dual bound to the fractional deletion problem; maximizing over lambda would recover the continuous relaxation. The implementation tests a single lambda=3(R+1)/E, or the three factors 1,3,8, taking the maximum of these bounds and the individually protected label count. At E=0 all nonzero shadow labels survive. Conservative integer floor and small numerical slack are used. This is a threshold heuristic for evaluating a valid lower bound, not a claim of optimal lambda.

On a run, g(k) is first constant R+1, then n-k+1. In the constant region lambda*a(k)/g(k) decreases geometrically. In the affine region while g>=4, consecutive ratios multiply by x*g/(g-1)<1 for all p>=2. Thus there is at most one threshold crossing in each of these pieces. Find it by binary search, use arithmetic sums for the saturated weights and geometric sums for unsaturated magnitudes; evaluate the last <=3 affine weights separately. The individually protected labels likewise form a prefix of a run. All operations are independent of the number of individual coefficients except for logarithmic threshold searches; the initial prime-power context itself still stores n+1 powers/weights.

## Full-shadow radius and work accounting

The actual cutoff is between the cutoffs obtained at max(0,L_shadow-E) and L_shadow+E. As in HAD-QFT-16, after radial angle theta,

    E_new <= (1+chord(theta)*x/(1-x))*E
             + chord(theta)*L_shadow*x^(R+1)/(1-x),

with omitted-cutoff injection zero if R=n. For each mask use the induced coefficient-map factor 1+chord(theta)*x. For ignored masks add chord(theta) times the exact full-shadow projected coefficient-mass sum described above. Add the known per-step L1 pruning allowance, abstain at E>=2. The forecast uses only initial roots, known schedules and error allowances. The audit independently executes the actual baseline; no observed future cutoff or prune decision enters the forecast. The full shadow can be reconstructed for audit only, and the selected run builder is checked at pre-step against that shadow.

The first implementation builds interval geometry at each phase update. The compiled implementation caches the static root groups and their C_a,D_a coefficients for each interval; rebuilds geometry only when a new mask breakpoint appears. Between changes, evaluate the common phase increment and complex magnitudes, with no need to sort cumulative phase offsets or enumerate individual depths. A fresh audit view is separate from the runtime cache. This can still cost O(K^2) collision discovery for K initial zero roots, and the number of intervals can grow with mask breakpoints and root pair collisions. The work model counts the existing radial cutoff loops, geometry scans, sorting proxies, group and phase evaluations, mask-run visits, threshold probes, and radius updates. It omits some constant arithmetic, allocation and BigInt bit costs; it is not a complete CPU or memory cost model. Counts for different primitives are heterogeneous. All admitted savings are relative to this declared model and baseline, not a universal runtime lower bound.

## Executed evidence

PRIMITIVE.json: 96 multi-root fixtures with 576 phase snapshots, 4608 full-shadow mask-mass comparisons, 20736 direct dual-sum comparisons against explicitly reconstructed coefficients. Max magnitude-l1 discrepancy 3.25e-15; max mass discrepancy 2.23e-15; max projected mask mass discrepancy 1.78e-15; max dual-sum discrepancy 4.55e-13. The fractional dual is compared to the prior fractional sorting bound, allowing a one-term rounding tolerance in that comparison; the mathematical bound is derived directly. Actual generated count must exceed the lower bound at every verified step.

CAMPAIGN.json: 24 matched forecasts on the 12 QFT16 configurations, one- and three-threshold policies. All baseline and coefficient checks pass; no positive net admissions with the uncompiled builder. In the weak binary n=127 phase fixture, the one-threshold full-shadow ledger certifies 5469 terms at 5892 modeled ledger work and six peak runs; three thresholds yield the same lower bound with extra work. Strong prior-family schedules still abstain within two to four steps.

COMPILED.json: 12 matched compiled forecasts and eight forecasts on four new deterministic, weak-defect, four-root fixtures (uncached versus compiled). All selected-builder magnitude and baseline coefficient bounds pass. For the existing n=127 phase fixture the compiled builder certifies 5469 terms, with ledger work 3867, candidate work 3060, net -1458. Relative to HAD-QFT-15 explicit track ledger work 105508 and protected count 5481, this is 27.28x lower modeled observation work and 99.78% retained lower bound. Relative to HAD-QFT-16 depth-12 phase-aware 8555 work and 5009 bound, compiled intervals improve both modeled observation work and lower bound. No new positive admission on the matched twelve.

Two new binary four-root fixtures yield positive modeled net savings after the compiled ledger and fixed-packet candidate charges. These fixtures deliberately test the weak-defect structured class at larger n; they are not a blinded external sample.

| p,n,T | baseline observed terms | certified lower bound | compiled ledger work | candidate work | net lower bound | candidate error |
|---|---:|---:|---:|---:|---:|---:|
|2,255,64|54956|30849|12111|12928|5810|0.00763986|
|2,511,64|54504|26791|12126|12928|1737|0.00748870|
|3,127,32|15824|5905|5088|8120|-7303|0.00803584|
|5,127,32|10802|3168|4477|11340|-12649|0.00698733|

The uncompiled variants of the two binary fixtures have negative modeled net results (-789 and -4862). Thus the cache, rather than an altered accuracy requirement, enables the admissions under this model.

EXECUTE.json: the fixed-packet candidate is executed in one pass while accumulating the per-term polar phase approximations and their error certificate, so its phase checks need not be separately paid in a production implementation. The four new roots fixtures and two independent small-dimensional controls pass. Binary n=255 and n=511 retain 64 source terms and generate 4096 radial terms each. Their final Gram distances to the separately pruned baseline are 0.00647 and 0.00626, respectively, within the combined mathematical error bounds. These are large-state diagnostics, not independent ambient-space fidelity checks. Small N=128 and N=81 controls compare the executed candidate directly against dense DFT evolution. The ledger's lower bound uses the existing generation algorithm; a faster baseline kernel would require a new comparator.

There are 44 forecast trajectories and six candidate-execution audits. No controlled timing/RSS benchmark, universal quantum simulation claim, or rigorous floating-point interval certificate. New admissions are model-specific; no default policy change. Next: use a sparse event sweep to update the compiled group topology incrementally, evaluate admissible windows on held-out stronger defect schedules, and compare the entire admitted simulator against the original baseline using randomized repeated process-level CPU and memory measurements.

## Replay

    node replay.mjs

Checks primitive identities, actual selected-builder magnitudes, cutoff and coefficient bounds, occupancy lower bounds, exact modeled accounting, admissions, and executed candidate error bounds. Floating receipt discrepancies are logged separately. HAD-QFT-16 hosted replay 46255351959 passed before this extension; new hosted status is separate.
