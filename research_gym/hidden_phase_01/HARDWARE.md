# HP-01 hardware preregistration (proposed; NOT submitted)

Total budget: 260 IBM-reported QPU seconds, including calibration/control
jobs if charged. Reserve 180. First two blocks each capped at 40 seconds.
Actual accounting and backend availability must be checked by local agent;
a wall-clock or shot-count proxy does not establish a QPU-seconds cap.
Stop before submitting any job whose conservative estimate exceeds its
remaining block. Never auto-use the reserve. Use existing tensor-lab
hardware tooling, credentials loaded from the local environment, no secret
printing. Freeze circuit hashes, backend, layouts, seeds, shots, predicted
durations, decoder and reporting rules before submitting.

## Block 1: bent-state controls and cross-state Bell
n=4 primary, n=6 only if cost and connected topology permit.
Use the seeded truth tables/parameters in results.json and public preparation
of f. Build independent secret/reference preparations. Secret shifts must
be blinded to the decoder and disclosed only to the scorer.
Echo: undo candidate preparation and report P(all-zero); wrong key controls.
Dual: ideal truth-table dual used as positive control, not needed by attack.
Derivative: multiply by public phase, apply H, sample Fourier vector; report
orthogonality and equation rank, including s=(a,0) in MM.
Bell: two n-qubit registers, H on both, n transversal CNOTs from first to
second, H on first, measure w,d. This is a 2n-qubit circuit; use n=4 for
8 qubits, n=6 for 12. No ancilla or controlled SWAP needed for the
measurement. The second-register readout can be deferred to end.
Record parity mismatch, d histogram, TV from uniform, recovery vs
m=n,n+2,n+4,n+8 using predeclared exhaustive ML at toy width. Distinguish
readout-only mitigation (if used) from raw results; count ties as failures.
Include ideal circuit statevector reference and bit-order checks, negative
reference control and matched entangling-depth control.

## Block 2: linear Legendre positive control
p=7 (3 data qubits), p=13 (4 data qubits) if compile cost permits.
Embed F_p in the binary register. Prepare normalized chi(x-a) (zero at
the root and all padded basis vectors). Use block-diagonal exact p-point
QFT on valid subspace, identity on padding, and correct by chi(k) at
k!=0, arbitrary unit phase at k=0/padding. Inverse QFT. Compare empirical
key probability with 1-1/p, report padding leakage separately. Check
the gate-level simulation before transpilation and after transpilation
using the actual final layout. Record native two-qubit gates, depth and
shots. No hardware claim of asymptotic efficient implementation from
a synthesized dense toy unitary.

## Reserve and stop
Do not spend reserve on quadratic center brute-force recovery or claims
of cryptographic hardness. HP-01D's diagonal matched filter is numerical;
only compile if the coherent Gauss-phase implementation and ancilla
uncomputation pass CPU checks. HP-02H is theoretical until a concrete
candidate and a certification protocol pass the classical simulator audit.
Produce receipts with job IDs, reported QPU seconds, total remaining,
compiler version, raw counts, circuit hashes and per-condition confidence
intervals. Zero hardware use is a valid outcome if checks fail.
