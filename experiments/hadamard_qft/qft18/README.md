# HAD-QFT-18 — End-to-end admission and independent radial sweep comparator

CPU-only continuation of HAD-QFT-17. No QPU use or paid inference.

## Production admission path

The hybrid first runs the compiled geometric-run forecast from the initial canonical dictionary and frozen schedule. It does not call the baseline, reconstruct the audit shadow, or inspect future actual cutoffs/pruning decisions. Accumulate the same protected radial generation bound and ledger work as QFT17. Form the stable split once; candidate work is projection count plus source terms times the number of radial calls and masks. If the modeled net is positive, execute the candidate in one pass, accumulating the state error bound simultaneously with its final amplitudes. Accept only if the state bound fits 0.03. Otherwise run the original baseline from the untouched initial state. Failed observation and candidate attempts are real overhead. The final endpoint is returned by the chosen path.

The gate is valid for the original QFT15 expansion and L1 deletion comparator. It does not certify net runtime savings, or savings against the new radial sweep. The candidate source terms and merged canonical endpoint size are distinct quantities. Peak dictionary counts are algorithmic telemetry, not process memory.

## Aggregated radial comparator

For each zero-residue atom at depth l, coefficient c, modulation b, cutoff R, and q=min(R,n-l), the original expansion contributes a base term and, at each target depth k=l+1,...,l+q, a normalized zero-cell restriction:

    c x^(k-l) (g_(n-k)-g_(n-k+1)),   x=p^(-1/2),

to modulation b mod p^(n-k). Here g_j=exp(-i theta j). At a fixed k the gain difference is common to all parents, so aggregate the coefficients before emitting a target label. Nonzero-residue atoms and base terms are unchanged.

Maintain an active map of modulations at depth k. Moving to k+1 decays the complex sum by x and reduces its label modulo p^(n-k-1); combine colliding groups. Add a parent's start at l+1 with coefficient cx, and subtract its expiry at l+q+1 with coefficient c x^(q+1). Track the number of active parent intervals per group and delete an empty group even if roundoff leaves a residue. Inductively the active sum is the sum of exactly the eligible parent contributions at the current depth. Multiply by the common gain difference and emit one term per nonempty group. Keep the same cutoff, tail bound, mask primitives and greedy L1 deletion. This is equivalent in exact arithmetic; binary64 summation/subtraction order can differ and is tested rather than assumed bitwise equal. No rigorous floating-point error certificate.

The sweep counts legacy logical generated terms and actual grouped emissions separately, plus active-map/event visits. It does not promise a universal asymptotic improvement: many noncolliding modulations or sparse depth ranges can increase sweep overhead. The loop covers the interval from first to last event, and setup still allocates the depth gains. The existing cutoff and state error certificate applies in exact arithmetic to both implementations.

## Numerical checks

AUDIT.json: 144 matched primitive checks across p=2,3,5 and n through 511, including zero tail allowance and randomized overlaps. Equal legacy logical count and cutoff, same analytic tail bound. Maximum coefficient-l1 difference 8.993e-17; maximum independent dense primitive difference 2.296e-16. Six full endpoint comparisons (two original admitted fixtures, two fresh seeds, ternary and strong-defect reject controls). Both full paths agree within their combined state bounds; the sweep endpoint Gram distances from legacy are below 2.01e-16 for these fixtures. Four admitted binary cases, two rejected controls. The rejected hybrid runs return the exact legacy endpoint. Large endpoint comparison uses Gram diagnostics, not ambient dense fidelity.

| id | legacy emissions | sweep emissions | hybrid emissions | hybrid admitted | hybrid error certificate |
|---|---:|---:|---:|---|---:|
|admitted255|54956|5467|4096|yes|0.00763986|
|admitted511|54504|5452|4096|yes|0.00748870|
|fresh255|54956|5467|4096|yes|0.00761527|
|fresh511|54440|5450|4096|yes|0.00738051|
|ternary|15824|2336|15824|no|0.02008725|
|strong|10603|1264|10603|no|0.02584917|

The fresh cases use the same weak-defect family with new seed coefficients (and a changed strength for fresh511). They are seed/parameter transfer, not independent family-level confirmation. Certificate work for the four admitted fixtures is included in the timing path, not only the candidate execution.

## Isolated-process benchmark protocol

Run `node replay.mjs` and `node benchmark.mjs /tmp/had-qft18-benchmark.json` on Linux. The separate hosted workflow runs this protocol with Node 22, five independently spawned worker processes per configuration and mode, each executing three complete independent solves. The six configurations and three modes are interleaved in deterministic randomized order within every repetition. No warmup is excluded. No affinity pinning; the host model, allowed CPUs, runtime version, OS and memory are reported. The timed region starts before context/input construction and ends after the solver returns; includes admission, failed/fallback work and all state updates. Endpoint hashing happens outside that region. Report median/min/max wall and process CPU time per solve; separate parent-observed process wall time includes Node startup, imports, hash and exit. Peak RSS is Linux post-exec VmHWM in KiB, including imports and three solves, not incremental state storage. The original hosted workflow revision used getrusage maxRSS; the updated worker uses VmHWM after the local observation of an inherited high-water floor. Fresh processes avoid cross-mode heap reuse; repeated solves in a process still experience JIT and GC. Endpoint digests and receipt checks guard the measured work. No timings are asserted by numerical replay.

The benchmark workflow is independent of the long historical replay; it emits a JSON log record and uploads the raw JSON artifact. The workflow is configured for reproducibility, but a successful run and actual measured receipt are required before reporting performance. No benchmark result should be inferred from modeled counts. The stronger sweep is a separate comparator: the original admission certificate has not been rederived for its cost. 

## Local reconstruction measurement

The hosted run was queued during this investigation. A local concatenated reconstruction of the committed solver functions was executed under Linux Node 22.16.0 on an AMD EPYC 9V74, with cgroup quota four CPUs and 4 GiB memory. The reconstruction matches the 18 solver mode receipts (discrete metrics and admissions exactly, rounding differences in numerical fields). It is not byte-identical to the repository module graph; these are exploratory local measurements. The independent hosted exact-module result remains separate.

Five fresh workers per case and mode, three solves per worker, 90 processes and 270 solves, with seeded random order inside each repetition. No excluded warmup or CPU affinity pinning. Endpoint digest and receipt were identical across repeated workers in each arm. The initial trial's getrusage maxRSS field had a parent-process high-water floor. Repeated the entire randomized protocol using post-exec /proc/self/status VmHWM. Report the second trial, archived with all 90 samples in LOCAL_BENCHMARK.json. Full local receipt and reconstruction hashes are included. The RSS is process-wide including Node, not incremental simulator storage.

| case | legacy wall ms | sweep wall ms | hybrid wall ms | hybrid vs legacy | hybrid vs sweep | legacy / sweep / hybrid VmHWM KiB |
|---|---:|---:|---:|---:|---:|---:|
|admitted255|28.502|18.731|11.939|2.39x|1.57x|39772 / 40036 / 36448|
|admitted511|32.210|19.589|10.522|3.06x|1.86x|41936 / 39912 / 36632|
|fresh255|28.652|18.942|10.398|2.76x|1.82x|39700 / 39724 / 36392|
|fresh511|34.120|19.385|11.739|2.91x|1.65x|40556 / 39800 / 36608|
|ternary|13.369|9.874|16.866|0.79x|0.59x|39424 / 38432 / 40068|
|strong|15.402|10.588|15.635|0.99x|0.68x|38840 / 37896 / 38976|

All four admitted cases show median wall and CPU gains over both comparators; the two rejected controls demonstrate real fallback overhead. No speedup guarantee against sweep follows from the original certificate. The result motivates making the faster sweep the fallback and testing a separate conservative admission test for sweep work, with a frozen protocol across broader operator families. The present selector and certificate are unchanged.
