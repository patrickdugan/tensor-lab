# HP-01H extension: delocalized-state certification and cubic phase gauges

Executed: node h_audit.mjs; see h_results.json. 87,040 complex-pair
probability/score terms and 3,136 cubic phase gauge checks. Numeric
maximum fidelity identity residual 1.56e-15.

## Delocalized amplitude certification theorem
Consider normalized states a,b on N=2^n coordinates, with a the keyed
target and b the measured state. Let L bound N max_x |a_x|^2.
Choose uniform XOR matching d and an independent X/Y basis bit j.
Measure each two-dimensional block {x,x xor d} in its relative X or
Y basis; orient the reported ordered pair uniformly, reversing the
Y outcome sign when reversing orientation. On singleton pairs
(d=0), report X label c=+1, Y label uniform. The probability law for
ordered x,y, basis j, sign c in {-1,+1} is
    P_b(x,y,j,c) = (|b_x|^2+|b_y|^2+2c R_j(b_x conj(b_y)))/(8N),
where R_0=Re and R_1=Im; the Y basis convention is chosen accordingly.
Define the score
    S_a(x,y,j,c) = 2N c R_j(a_x conj(a_y)).
Summing over c and j gives
    E_b[S_a] = sum_{x,y} Re(a_x conj(a_y) conj(b_x) b_y)
             = |<a,b>|^2.
Linearity extends this expectation to mixed input density operators.
The score lies in [-2L,2L]. For independent copies, additive
epsilon accuracy with failure delta requires O(L^2 epsilon^-2
log(1/delta)) samples. The measurement is key-independent and score
evaluation occurs after the candidate key is supplied. The real-only
version uses X and score N c a_x a_y bounded by L.
This is a measure-first/ask-later fidelity certificate when L is
polynomial and sqrt(N)*a_x is classically computable to polynomially
many bits of precision given x and key. Uniformly sampling x and
accepting with N|a_x|^2/L simulates Born sampling with expected L
trials. Truncate polynomially with negligible error. For the rest
of the classical transcript, choose uniform d and j, form the pair
from the sampled coordinate, orient fairly, and sample c with
    P(c | x,y,j) = 1/2 + c R_j(a_x conj(a_y))/(|a_x|^2+|a_y|^2).
Zero-mass pairs are never drawn. Approximate evaluation errors may
be made negligible by sufficiently fine scaled additive precision,
sampling via unnormalized nonnegative approximate weights and clipping.
Thus if the ensemble has classical PPT KeyGen, polynomial worst-case
delocalization (or a justified negligible exceptional-key treatment),
classically evaluable scaled amplitudes, and OWSG security, the
efficient classical simulation and certification gates in Carrasco
et al. (arXiv:2609.15842, Theorem 6.4) apply, subject to matching the
paper's security/correctness definitions. It implies quantum-secure
classical OWFs. The certificate is an information-theoretic theorem;
efficient classical computation of its score is a separate hypothesis.
No claim is made that a classically hard amplitude evaluation alone
implies Microcrypt or that there cannot be a different efficient
certification protocol for the same family.

## Alternating cubic phase state
Let h1,h2,h3 be independent degree <=3 Boolean polynomials with no
constant terms; include linear and quadratic terms. Define
    |psi(h1,h2,h3)> = D_h3 H^n D_h2 H^n D_h1 |+^n>.
Two exact key gauges arise for every t:
    A_t: (h1+ell_t, h2(.-xor-t), h3+ell_t)
    B_t: (h1(.-xor-t), h2+ell_t, h3),
where ell_t(x)=t dot x and shifted polynomials are normalized at zero
by dropping the constant term. Proof: H Z_t = X_t H and H X_t = Z_t H;
D_{h(.-xor-t)} X_t = X_t D_h, up to the dropped global phase.
Gauge A follows by pushing X_t across the middle diagonal and H,
then cancelling Z_t at the last diagonal. Gauge B pushes X_t from
the first phase state through H and cancels Z_t at the second
diagonal. Both preserve the state ray and the allowed degree.
A_t alone gives at least 2^n distinct key representatives for each
ray, since it changes the linear coefficients of h1 injectively.
Do not claim the exact combined orbit size without studying
stabilizers. Quotient this gauge before measuring key entropy or
inversion; any verifying alias wins the OWSG game.

16 sampled keys per width n=4,6,8,10. All tested gauge aliases had
fidelity 1. Mean L = 4.0781,6.2422,8.4570,13.3213; max L =
6.25,10.5625,12.25,25 respectively. This is finite evidence of
delocalization, not a uniform polynomial bound. Largest fidelity
among 120 independent pairs per width = .390625,.134827,.030899,.009537.
Near orthogonality of sampled distinct keys is not a hardness result.

## Next gate (HP-02H)
Prove or refute a typical/worst-case polynomial bound for L. Quotient
the A/B Pauli gauge, including stabilizers and other identities.
Determine whether scaled amplitudes for this family or another
certification channel have efficient classical evaluation and sampling.
The alternating cubic state remains a research target: it has neither
an efficient classical score implementation nor a proven lower bound
against one. Establish a suitable verifier or a kill result. Do not
extrapolate finite gauge/overlap statistics to security.
