# HAD-QFT-14 — Perturbative prefix persistence under sparse noncommuting defects

CPU-only continuation of HAD-QFT-13. No QPU use or paid inference.

## Domain and comparator

Initial Fourier-domain state is one normalized atom A(l,0,b), 0<=l<n, with m=n-l. Each step consists of a radial Fourier multiplier with angle 2*pi*h/q, finitely many zero-residue Fourier phase masks at integer multiples of 2*pi/q, then arbitrary position-coset phase masks. The q and integer phase inputs satisfy the safe-integer guards in cert14. The baseline uses the existing lazyRadial adaptive cutoff and phaseMask primitives, with no coefficient pruning, orthogonalization or repartitioning. The candidate is the truncated shell split from HAD-QFT-13 and ignores the position masks; their effect is charged by an analytic state-error bound. This is an extension to a restricted noncommuting operator family, not a certificate for the full prior campaign.

## Support geometry and candidate state error

Reference atom r is the normalized restriction of the root to depth l+r, r=0,...,m. Its inverse Fourier transform has position support x=b mod p^(m-r). For a position mask x=a mod p^h, define r0=0 if a=b mod p^h; otherwise r0=max(0,m-v_p(a-b)), where the mismatch ensures v_p(a-b)<h. The supports are disjoint exactly for r<r0. If they intersect, the norm of the projection of a normalized atom onto the mask is p^(-max(0,h-m+r)/2), since the squared mass is the relative coset size. The projection of any reference atom with r>=r0 is therefore bounded by eta=p^(-max(0,h-m+r0)/2).

The shell candidate retains p-1 nonzero sibling atoms at each refinement r=1,...,d, each coefficient magnitude w_r=p^(-r/2). If d=m it also retains the zero singleton, of magnitude w_m; otherwise its initial discarded norm is w_d. Each candidate sibling inverse-Fourier position support has the same residue b modulo p^(m-r), regardless of its modulation. Nested zero-residue Fourier masks and radial hopping only multiply the candidate coefficients by phases. Hence for r0>d a position defect is exactly disjoint from all retained atoms, including their phase-evolved state. For r0<=d, bound the candidate's projected norm by the sum of its atom projection norms (and at most 1), including the singleton if present. With delta=|exp(i theta)-1|, ignoring the mask incurs local vector error at most delta times that projected norm. Sum these errors and the initial discarded norm under the exact unitary evolution, using the triangle inequality. No renormalization. This bound may be very conservative, especially on masks that touch the main coset. In admitted fixtures all defects were disjoint from the candidate.

## Coefficient-space shadow certificate

State norm proximity cannot establish label occupancy in an overcomplete dictionary. Use the canonical coefficient map (equal labels merged) instead. Let X_t denote the actual baseline dictionary; construct a mathematical shadow B_t beginning at the same root, using the *actual realized* radial cutoff at every step and the same zero-residue Fourier masks, but omitting position defects. The shadow is a conceptual proof device: the certificate does not simulate it or inspect the actual cutoff. Only the audit constructs it for verification.

Let E bound the ordinary coefficient l1 distance ||X-B||_1, and W bound the weighted shadow mass sum_r rho^r |B_r|, with rho=p^(1/4). Put x0=p^(-1/2), x=rho*x0<1. The initial bounds are E=0,W=1.

For a radial angle theta, set beta=|exp(i theta)-1|. On any atom, the radial coefficient map emits one scalar of unit modulus and at most one descendant at each relative depth j, of magnitude at most beta*x0^j times the original coefficient. A nonzero support residue needs only the scalar. Thus its induced coefficient-l1 norm is at most 1+beta*x0/(1-x0), regardless of cutoff. On the shadow, weighted mass amplification is at most 1+beta*x/(1-x). Multiply E,W by the respective factors. A nested zero-residue Fourier phase mask with chord magnitude delta has the respective upper factors 1+delta*x0 and 1+delta*x: disjoint and contained atoms have scalar action, while a partial intersection emits one extra normalized restriction of relative depth at least one.

For a position mask, Fourier and inverse Fourier are bijections of atom labels with unit scalar phases. Thus the induced coefficient-l1 norm of the conjugated mask is at most 1+delta*x0. The difference between its action and identity on a single reference atom is a single term of magnitude delta times its projection norm, whether fully or partially contained. By the support geometry, only reference depths r>=r0 contribute. Their unweighted coefficient mass is at most rho^(-r0) W, and the projection fraction at most eta. Therefore

    E_new <= (1+delta*x0) E + delta * eta * rho^(-r0) W.

The shadow is unchanged by this mask, so W is unchanged. Iterate for all defects. The bound E is nondecreasing. No state-vector-to-coefficient inference is used.

While E<1/2, the actual coefficient at the reference root has magnitude >1/2 (the shadow root has magnitude one). Thus the actual adaptive cutoff is at least R0, the least nonnegative integer up to n such that p^(-(R0+1)/2)<=epsilon, where epsilon is the fixed per-step tail allowance. Because all earlier E also stayed below 1/2, every shadow prefix through r<=min(R0,m) is preserved by all prior radial expansions: no contributions from shallower ancestors into this prefix can be cut off. It has exact restricted-class coefficient magnitude

    2*p^(-r/2)*|sin(pi*Delta_r/q)|,

where Delta_r is the integer cumulative phase difference from HAD-QFT-13. If this magnitude exceeds E, the corresponding actual canonical coefficient is nonzero. Every such protected atom generates at least 1+min(R0,m-r) terms in the next lazyRadial call. The root generates at least 1+min(R0,m). When E reaches 1/2, the certificate contributes zero further lower bound. This is conservative abstention, not a claim that the actual root or all prefixes disappear.

Sum protected term counts across the schedule, subtract the candidate's K*T generated terms and p*d construction projections, then subtract the explicitly metered observation work. Admission requires positive remaining modeled savings and candidate state-error bound <=0.03. This is a generated-term/work-model certificate for the declared baseline, not a general CPU lower bound. The observation counter covers selected scans, phase updates and bound operations; BigInt valuation, schedule construction, arithmetic costs, sorting, memory and mask visits are not fully priced. Per-prefix checks are O(T*R0) in this implementation. A stronger bound on elapsed CPU work would require additional assumptions and metering.

## Executed evidence

GEOMETRY.json: 28,435 exhaustive small-coset support tests on p=2,3,5, covering all mask residues and all reference depths for the tested exponents, with zero discrepancy against the independently executed Fourier/projection primitive. 11,643 intersections, 16,792 disjoint cases.

PERTURB.json: 13 complete trajectories, including unperturbed, far position defects, and near position defects. The audit builds the actual baseline, realized-cutoff shadow and candidate independently from the certificate. At every step it verifies the coefficient distance, weighted shadow mass, generated-term lower bound and constant candidate size. Dense full-space references for N<=128 verify state error, and nonzero dense commutator examples verify the operators can be noncommuting. Large cases use coefficient-ledger verification, analytic error bounds and Gram diagnostics, not a dense fidelity reference. The first audit attempt failed because it referenced the wrong field (tail instead of bound) of lazyRadial; that interface error was corrected before the successful run. Analytic identities concern exact arithmetic; binary64 checks allow explicit numerical tolerances and do not establish directed-rounding intervals. Tiny coefficient certificates below machine precision are mathematical bounds, not precision guarantees.

Six profitable cases admit under the declared modeled work and state-error gates. Seven abstain, including near defects that invalidate the root floor and small cases where observation costs exceed certified savings.

| p,n,T | defects | observed baseline terms | candidate terms | certified net after modeled observation/conversion | candidate error |
|---|---:|---:|---:|---:|---:|
|2,31,32|4|24830|448|10024|0.0078125|
|2,127,64|8|326777|896|29246|0.0078125|
|2,127,128|8|721912|1792|70813|0.0078125|
|2,127,64|64|336899|896|28910|0.0078125|
|3,127,128|8|471235|2304|25757|0.00712778|
|2,255,128|16|1497256|1792|70765|0.0078125|

In the every-step binary n=127 fixture, position phase magnitude is 1.2 radians at a point far from the initial coset; these operators do not commute with a nonconstant radial Fourier multiplier (a point projector is dense in Fourier coordinates). The candidate ignores all 64 defects exactly because their supports are disjoint. Baseline peak canonical dictionary size is 255; candidate 14. Baseline accumulated tail allowance used 0.0227254. The much larger observed generated-term difference is not the certified lower bound. The negative near-defect controls deliberately produce conservative state error estimates exceeding 0.03 and root-floor loss from step one. The candidate is still evaluated as a counterfactual for small-system correctness checks, not admitted.

## Prior workload applicability

The 30 frozen HAD-QFT-12 configurations contain 3968 steps, all with position defects, and 3376 also with nonzero-residue Fourier masks (592 have zero-residue Fourier masks). The latter count is only a necessary-condition observation. The prior trajectories use nonsingle-root initial states, adaptive pruning/repartitioning, and arbitrary phase angles, so none of the full prior workloads is certified by this theorem. Do not change the incumbent based on the new restricted fixtures.

No independent process timing/RSS benchmark, general quantum speedup, arbitrary-state theorem, or hardware claim. The next research target is a sparse source-aware shadow ledger for multiple initial roots and nonzero-residue frequency masks, with an explicit treatment of coefficient pruning or a different representation-independent work objective.

## Reproduction

    node replay.mjs

The replay verifies support identities, workload identities, per-step generation and coefficient bounds, state-error diagnostics, and the recorded admissions. Differences in numeric execution receipts are logged separately from analytic/invariant gates. HAD-QFT-13 hosted run 46247810746 passed before this work; HAD-QFT-14 hosted status is a separate gate.
