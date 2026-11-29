# HAD-QFT-11 — Predictive packet representation selection

CPU-only follow-up to HAD-QFT-10. No QPU or paid inference.

## Objective and switching cost

The previous coalescence and orthogonalization primitives change the representation of a state but can change future evolution cost. We test a finite candidate set, rather than optimize the unrestricted wavelet-packet tree. At a block boundary, alternatives are keep, position-domain orthogonalization, Fourier-domain orthogonalization mapped back by the inverse Fourier transform, and bounded two-domain sibling coalescence. The orthogonalization identities and residual bounds are those established in HAD-QFT-07 through 10.

For horizon H=4, simulate the same next operators and the same gated pruning policy on each candidate. Prefer greater feasible block completion, then lower modeled committed work (switch work + rollout work). Commit the winning simulated trace directly, without recomputing it. Coalescence error is charged to the first admitted step's pruning allowance. Each branch must respect the original hard state cap and per-step tail/pruning allowances. This objective is local to a block; it does not guarantee a globally optimal trajectory.

Work accounting:
- Transition work counts radial gain setup (n+1), Fourier/phase dictionary-size proxies, generated radial terms, a sort-work proxy n*ceil(log2(max(n,2))), and the existing orthogonal conversion counters.
- Candidate conversion work, screening work, discarded rollouts and the selected rollout are all counted in total paid work.
- Paid work = committed work + planning work, including attempted work on the final stopped block.
- These are modeled operation counts. They do not represent equal-time primitive instructions, actual monetary spend, exact CPU cycles, or a complete memory/allocation accounting.

The screened variant first detects large coefficient mass or missed dictionary targets, plus complete sibling groups. It then estimates the radial expansion cost using the lazy cutoff and current atom labels, with a simple dictionary-size proxy for subsequent operations. A candidate is skipped unless its estimated H-step savings exceed conversion work. This estimate is a heuristic, not a sound lower bound on future runtime. The known deterministic operator schedule is available for lookahead; no access to the dense reference is used by the planner.

## Matched block-planning comparison

PLANNER.json: 14 workloads, 128 requested steps each, H=4, three modes (incumbent, lookahead, screened), 42 trajectories. Eleven workloads use the HAD-QFT-09/10 schedules; three include deliberately fragmented initial states (exact split of the initial dictionary). The same fragmented input is supplied to every arm. Total allowances are 0.07 pruning and 0.03 lazy radial tail; hard and soft limits are unchanged within each workload. No finite-capacity rescue is used. Dense reference checks at every selected step for N<=128; large states have analytic error bounds and Gram norm diagnostics, without dense fidelity reference.

| policy | completed | steps | committed work | planning work | paid work | switches |
|---|---:|---:|---:|---:|---:|---:|
|incumbent|13/14|1681|2554269|0|2554269|0|
|lookahead|13/14|1682|1653859|5520076|7173935|121|
|screened|13/14|1682|2334262|1345643|3679905|38|

Repeated full planning reduces committed work but costs 2.81x incumbent overall. Screening still costs 1.44x overall. Both planners advance the failed small alternating-depth workload from 17 to 18 steps, without completing it. Neither is an improved default. We observed several persistent beneficial Fourier re-expressions after the first four evolution steps, particularly for large n.

## Post-hoc early-event policy

EARLY.json: a rule chosen after inspecting the above development runs. At an explicitly known initial fragmentation event, try one bounded dual-domain coalescence candidate; after step four, for n>=31, try one Fourier-domain orthogonal candidate. Compare the candidate against the incumbent over the same four-step block, include conversion in the selection objective, meter both branches, and reuse the winning block. No repeated search thereafter. This policy does not assume future savings are guaranteed. The schedule and hard caps are unchanged; initialization fragmentation cost is not in the paid-work proxy (initial state construction is the same in each paired arm). For the event candidate, the dual sweep overhead is a dictionary-size proxy and its returned residual is charged to the step budget.

Nine development pairs and thirteen new transfer pairs (nine new seeds of the same families plus four additional settings, including n=255). Both arms finish all 128 steps in all 22 pairs. This is a targeted transfer suite for n>=31 selected after observing development results, not a preregistered random sample or a blinded external evaluation.

| group | pairs improved | incumbent work | early paid work | reduction |
|---|---:|---:|---:|---:|
|development|7/9|1879403|1117622|40.53%|
|transfer|9/13|3070741|1902760|38.03%|

On the transfer suite, four cases regress by 0.88% to 4.49% in modeled work. The p=2,n=127 localized case improves from 387523 to 142064, with error certificate 0.02558515 -> 0.00087426; the p=2,n=127 alternating-depth case improves from 215344 to 75748; the new p=2,n=255 mixed case from 317759 to 150616. All cumulative budgets and Gram diagnostics pass. Some certificates increase within the budget, e.g. fragmented p=2,n=31 localized. No claim of uniform accuracy improvement.

Exploratory Date.now timings in the same isolated JS runtime, one sequential run per arm: development sum 2489 -> 1248 ms, transfer sum 4266 -> 2384 ms (1.79x ratio, 44.1% reduction). These include the branch searches, execution and audit checks, but are not controlled CPU benchmarks. Fixed execution order, JIT/warmup, scheduler effects and unknown host configuration are confounders. No peak RSS measurement.

## Reproduction and limits

    node replay.mjs

Replay checks workload identity, completion/stopping, hard caps, cumulative budgets, norm/dense diagnostic tolerances, exact paid/committed/planning accounting, and the claimed early transfer aggregate threshold. It also logs all differences from the original floating-point receipts, separately from invariant success. Hosted run status is separate. The previous HAD-QFT-10 hosted replay (46176130249) had zero receipt mismatches.

The next question is whether the durable saving can be predicted from the structure of the current dictionary without even running a four-step competing branch. A useful admission bound would compare expected future generated-term savings against actual switch and observation cost, and abstain on unsupported regimes. Test alternative switch times and longer horizons prospectively, with independent process timing and memory receipts. Preserve negative results from repeated planning.

No general quantum simulation speedup claim. The evidence is limited to structured radial hopping and sparse phase masks on prime-power residue spaces, binary64 arithmetic, and analytic approximation bounds without rigorous floating-point rounding intervals.
