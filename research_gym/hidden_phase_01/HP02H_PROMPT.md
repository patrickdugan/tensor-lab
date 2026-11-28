# Agent handoff: HP-02H / hardware follow-through

Work in patrickdugan/tensor-lab on research/hidden-phase-01-20261128.
Start at research_gym/hidden_phase_01/{README.md,campaign.mjs,results.json,BellSupport.lean,HARDWARE.md}.
Rebase or branch safely if main changes; preserve concurrent work.

Goal: Find a state ensemble that survives the copy-only orbit attack and
the classical-certification-to-OWF implication. A rigorous kill result
is a successful outcome. Do not claim Microcrypt security based on
small-state simulations, an unknown decoder, or high circuit depth.

1. Replay node campaign.mjs; compare integer results exactly and numeric
   results within tolerance. Build BellSupport.lean with pinned Mathlib;
   eliminate any compile errors without sorry or new axioms. Extend to
   normalized measurement probabilities and the overlap/rank bound.
2. Read Carrasco et al. arXiv:2609.15842, Roetteler 0811.3208,
   Gavinsky/Roetteler/Roland 1103.3017, and Bostanci/Chen/Nehoran
   2410.03358. State the exact oracle models and hypotheses. Separate
   new proofs from previously known results.
3. Implement HP-02H candidate U_k=D_h3 H^n D_h2 H^n D_h1 acting on |+>,
   where independent keys select degree-3 Boolean phase polynomials.
   Build 4,6,8,10-qubit CPU statevector fixtures with fixed public seeds,
   plus single-phase, public-wrapper and Clifford-only negative controls.
   Freeze key distribution, key lengths, copy budgets, and equivalence
   classes. Separate held-out candidate keys from development keys.
4. Audit public unitaries that undo layers, translation or phase
   orbits, affine equivalences, derivative/phase learning, Bell
   sampling, stabilizer reductions, and key aliases. Define success
   as ANY key accepted by the verification circuit. Compare overlap
   distributions and rank; distinguish oracle access from passive copies.
5. Construct a measure-first/ask-later certification protocol with a
   computationally efficient classical verifier and quantify soundness,
   completeness, and copy/gate costs. Try classical sampling attacks:
   stabilizer decomposition, tensor contractions, amplitude ratios,
   Born sampling, and alternative sufficient certification transcripts.
   A simulator for a valid certification protocol kills the below-OWF
   route under the theorem's hypotheses. A failed simulator is not a
   nonsimulability proof. If certification fails, document why and reject
   or revise the candidate.
6. Test whether any surviving candidate has a credible oracle model
   where quantum-secure classical OWFs fail and a copy-only OWSG survives.
   Write an explicit reduction or obstruction; distinguish a conjecture
   from a theorem. No assumed qOWF, PRF, or PRS may serve as an independent
   below-OWF construction.
7. Independent parallel mathematical track: E/F. Analyze the actual
   nonuniform Kloosterman reflection sample law; test a robust dihedral
   sieve with honest time/memory bounds and a PGL double-coset reduction.
   Do not assume uniform frequencies or exact projective extension of
   passive copies. D: build coherent controlled Gauss phase circuit
   with LCU, exceptional characters and register cleanup; verify against
   exact p=7,13 numerical matched filters.

Hardware follow-through: CPU-first. Use HARDWARE.md, check remaining
IBM QPU balance and actual metering. Cap bent pilot at 40 seconds,
linear Legendre pilot at 40 seconds, preserve 180 of the original 260.
Do not spend reserve without separate authorization. Use 8-qubit
Bell (n=4) primary, 12-qubit (n=6) optional only after cost/layout
checks; freeze ideal statevector, shot allocations, hashes and
decoder before submission. Report raw counts, parity error, recovery
vs copies, QPU usage, controls and job IDs. If backend timing cannot
be capped conservatively, skip submission. Never print API tokens.

Deliver: HP-02H/REPORT.md, reproducible CPU scripts and tests, machine-
readable receipts, Lean proof/audit, candidate decisions with explicit
kill gates, and separate hardware receipts if any. Commit and push a
reviewable branch/PR. No new hardware jobs beyond the caps.
