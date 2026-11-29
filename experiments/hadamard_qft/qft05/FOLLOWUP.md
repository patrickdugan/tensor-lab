# HAD-QFT-05 follow-up: adaptive sectors, real calibration and native rewrite

2026-11-28. CPU-only; no external inference or QPU calls. Three separate studies. The ES-module functions were executed directly before committing, using repository-provided input text where applicable. Hosted Node/Python replay is configured separately; no hosted success is asserted here.

## S1: state-weighted, unitary-preserving approximation

Let K_s be units congruent to 1 modulo p^s, with K_0 the whole unit group. In the additive-order j shell, orbit labels for K_s are the unit residue modulo p^min(s,j). For 1<=s<=n, the invariant space has dimension d_s=p^s+(n-s)phi(p^s); d_0=n+1. These spaces are nested; K_n={1}. The Fourier transform intertwines unit multiplication with inverse multiplication, so a radial Fourier multiplier preserves every invariant space.

For a phase layer U and orbit O_j with normalized indicator b_j, let z_j=mean_{x in O_j} exp(i v_x). Projected compression has diagonal entries z_j. A unitary replacement instead uses w_j=z_j/|z_j| (any unit phase if z_j=0). On one orbit the squared norm of the phase replacement error is 2(1-|z_j|), by expanding the squared difference. It is the minimum among all constant unit phases on that orbit. The projection error is 1-|z_j|^2. For an arbitrary reduced state y, disjoint orbit supports give the exact state-dependent squared local error sum_j |y_j|^2 times the corresponding squared orbit error. This is a coherent operator approximation, with phase retained.

Use the exact full-space unitary at each step and a unitary replacement within the current invariant subspace. After any isometric lift to a finer orbit partition, the represented state is unchanged. Triangle inequality and full-space unitarity give the global error bound as the sum of local errors evaluated on the approximate states, including numerical tolerances in the implementation. For projected (nonunitary) layers the same telescoping comparison holds, but compressed norms can shrink. No renormalization is applied. The certificate does not require access to the exact trajectory.

The audit uses a fixed 12-step hopping-and-phase schedule on (p,n)=(2,7),(3,4),(5,3),(7,2), three seeds, five perturbation scales, radial projected/polar, fixed partial, and two adaptive budget policies. The full-space hopping kernel is constructed by direct character sums, independently of the nested subgroup formula. Every column of the reduced hopping embedding is checked. The adaptive policy grows the retained invariant space monotonically, choosing the smallest available refinement with remaining cumulative error budget. The full ambient space is always the fallback. It does not shrink or look ahead.

300 trajectories, 3,600 steps. Max local error identity discrepancy 5.56e-16. Max hopping intertwining discrepancy 1.06e-13. All 120 adaptive trajectories respect their 0.05 or 0.20 bound within numerical tolerance. At perturbation 0.05 and cap 0.20, mean dimension fraction is 10.56%, mean final error 0.07242, max 0.12737. At perturbation 0.20 and cap 0.20, mean dimension fraction is 53.02%, mean error 0.13688, max 0.16598. Fixed partial at the latter scale gives lower mean error (0.11104) but lacks the 0.20 cumulative certificate on average (0.40094). The adaptive heuristic can spend its budget too early and is not optimal. Phase schedules depend on unit residue up to s=3, explaining why exact partial symmetry can survive even for large perturbations. The dimension fraction is an unweighted mean of per-trajectory fractions, not measured time, memory, gate count or FLOPs. Dense references and full-vector phase inspection remain in the audit. Future value requires compact inputs or cheaply available orbit phase moments and a fair runtime benchmark.

## S2: real-data hierarchy is weak in the tested workload

Three immutable archived Kingston snapshots (02:01, 10:52, 11:35 Philippine time; 156 qubits, 176 undirected couplers). Build balanced nested graph-distance partitions from topology only. Predict missing log readout errors at the current snapshot using previous-qubit values and observed residuals. Freeze model settings on the first transition (16 masks); evaluate on the later transition (32 masks, 39 held-out qubits each). Compare last snapshot, global residual mean, graph k-nearest-neighbor residual mean, hierarchical shrinkage, and four deterministic permutation controls with the same hierarchy sizes. Source blob IDs and all seeds are in CALIBRATION.json.

Test log MAE: last 0.238371; global 0.233846; kNN 0.238215; hierarchy 0.237573; shuffled 0.242466, 0.236599, 0.240302, 0.239860. Hierarchy improves over last by only 0.335%, loses to global by about 1.59% relative, and loses to one shuffled hierarchy. In raw error units hierarchy is also worse than last (0.0035974 versus 0.0035119). Both hierarchy and shuffled variants select the strongest tested shrinkage, 32. Do not claim real-data advantage. This is a generic topology-derived hierarchy, not a claim the device has a p-adic group structure. Two unequal calibration intervals, one device, one later snapshot; masks overlap and are not independent replications. No statistical significance claim, prediction of a completely unobserved future snapshot, or kernel speed claim.

## S3: native rewrite, no improvement on the frozen target

Read the archived D_edge_basis0 QASM between its two barriers. Seven physical wires; 199 CZ. Local gates on disjoint wires can be grouped into 2x2 blocks. Conjugation of a diagonal block by CZ leaves it unchanged; conjugation of an antidiagonal block on one endpoint introduces a Z on the other. All CZ gates commute. This permits removal of identical CZ pairs around such an interval, inserting the corresponding single-qubit corrections (with explicit phase). Dense full-column simulation checks the result. The monomial classifier uses binary64 tolerance and final whole-operator acceptance threshold 1e-9 Frobenius norm.

Four toy controls pass, including noncommuting rejection, multi-CZ conjugation, and grouping two SX into X. On the actual 199-CZ circuit no rewrite applies under this grammar: 199 -> 199. All 128 columns match exactly in this run (no changes). This does not prove a lower bound or rule out stronger phase-polynomial or alternative routing synthesis. The native exported operator is compared to itself, phase-preservingly; no fresh native transpilation, independent hardware validation or matched routed-CX challenger victory. The separate Python matched-target scorer and its frozen incumbent self-test are included in the hosted replay workflow but were not executed in the connector runtime.

## Reproduction

From this directory:

    node replay.mjs
    OPENBLAS_NUM_THREADS=1 python score_qpu04.py --self-test

The first command rechecks four receipt files and source blob hashes. The second requires the parent compiler and NumPy/SciPy. CI definition is .github/workflows/had-qft05.yml. No claim that CI passed until a successful job receipt exists.
