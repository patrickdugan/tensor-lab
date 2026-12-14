# SHTUKA-TENSOR-14: evaluation-kernel dominance and exact full-weight counts

Parent: SHTUKA-TENSOR-13 at c86e2d0d1558ed11e92b14c3d6e5aaa92f6797c0.
Scope: exact weighted complements in the fixed-coordinate projective-height
model on the ordinary elliptic curve E/F2: y^2+xy=x^3+1. The all-power
bundle and dimension results of 13 are used as mathematical theorems.
This study gives an exact finite counting algorithm, a complete set of
finite certificates through N=8, and a conjecture for larger powers.
No general all-N dominance or all-N count formula is claimed proved.
No assertion concerning ordinary tensor rank or absolute shtukas.

## 1. Results and the remaining conjecture

Take u=x, v=y, w=x+y, c=xy. The saturated coefficient plane bundle S
is the degree-minus-five stable kernel of (w,c,1). For even N, put
h=5N/2 and d=2^(N-2). Study 13 gives two rational classes with
nonzero sections at integral slope: D_O=hO and D_P=(h-1)O+P,
where P=(0,1) is rational two-torsion. Each section space has binary
dimension d; the Q and R classes have dimension zero.

Let V_{N,t}=H^0(E,S^(tensor N)(D_t)), for t=O,P. For a binary label l
of length N, define the F2-linear evaluation e_l:V_{N,t}->K=F2(E)
as the corresponding diagonal weight, evaluating the first-row
coefficient tensor at x or y in each site. A full-weight vector is one
with e_l(v)!=0 for every label l. We include the zero section in total
section counts; full-weight counts necessarily exclude it.

**Finite theorem.** For N=2,4,6,8 and either t=O,P,

    ker(e_l) subset ker(e_0) for every binary label l,

where e_0 evaluates every site at x. In fact the all-y label has the same
kernel as e_0. The number of full-weight vectors is therefore exactly

    F_{N,t}=2^d-2^(d-r_{N,t}),

with r_{N,t}=rank_F2(e_0). These ranks and counts have been computed and
certified from the complete finite coefficient spaces:

| N | twist | d | equal-label rank r | full-weight count | total sections |
|---:|:---:|---:|---:|---:|---:|
| 2 | O | 1 | 0 | 0 | 2 |
| 2 | P | 1 | 1 | 1 | 2 |
| 4 | O | 4 | 1 | 8 | 16 |
| 4 | P | 4 | 1 | 8 | 16 |
| 6 | O | 16 | 1 | 32768 | 65536 |
| 6 | P | 16 | 2 | 49152 | 65536 |
| 8 | O | 64 | 2 | 13835058055282163712 | 18446744073709551616 |
| 8 | P | 64 | 2 | 13835058055282163712 | 18446744073709551616 |

Thus N=6 has 32,768 full-weight vectors in the O twist and 49,152 in the
P twist. At N=8, in either twist exactly 3*2^62 =
13,835,058,055,282,163,712 of the 2^64 vectors are full-weight. The N=8
count is an exact rank calculation; it does not enumerate 2^64 vectors.

**Conjecture for every positive even N.** The kernel containment persists,
and

    r_{N,O}=floor(N/4), r_{N,P}=floor((N+2)/4).

If both assertions hold, the full-weight fraction is
1-2^(-r_{N,t}) and approaches one with N. The calculations in this report
establish this law only at N=2,4,6,8. The general claim about ranks and
kernel containment remains open. In particular a limit of the fraction
does not follow from the observed values alone.

## 2. Exact first-row solver

The coefficient triple (a,b,d) obeys d=wa+cb. The complement weights
are a+bx and a+by. For N copies the generic plane tensor is determined
by its 2^N coefficients indexed by binary strings (the first row of
the corresponding matrix). Every coefficient indexed by ternary digits
0,1,2 can be reconstructed by substituting w and c on the axes with
digit 2. Explicitly, for a ternary word let I be its set of digit-two
positions and J its set of digit-one positions. If F_B is the binary
coefficient at the set B, the reconstructed coordinate is

    C_{I,J} = sum_{A subset I} w^(|I|-|A|) c^|A| F_(J union A).

This formula is exact, since it is the tensor product of the two-column
embedding of the generic plane into the three-coordinate space. Conversely
all plane tensors arise uniquely in this way. It eliminates the raw
3^N * h unknowns in the earlier coefficient solver, replacing them by
2^N * h unknowns. It does not reduce the worst case to polynomial time.

Work in the affine ring R=F2[x,y]/(y^2+xy+x^3+1), with unique reduced
form A(x)+B(x)y. The facts used from 12–13 are div(x)=2P-2O,
pole orders 2,3 for x,y at O, and the local point P=(0,1).
For both twists encode every binary coefficient with common denominator x.
The available numerator basis in the O twist is x times the monomials
x^i, x^i y of pole order <=h. In the P twist it is x times the monomials
of pole order <=h-1 together with y+1. These are exactly the
Riemann-Roch bases of D_O,D_P multiplied by x, of dimension h.

All reconstructed numerators lie in R. For a reduced numerator A+B y
the exact admissibility tests are:

- O twist: x divides A and B; the pole order at O of A+B y is <=h+2.
- P twist: A(0)+B(0)=0; the pole order at O of A+B y is <=h+1.

Proof: the denominator x has zero of order two at P and pole of order
two at O. No other finite places can introduce a pole. In the first
twist, regularity at P means the numerator is divisible by x in the
affine coordinate ring (equivalently its P order is >=2, because
div(x) has no other finite support). Divisibility in the unique reduced
basis is divisibility of both A and B. In the second twist a pole of
order at most one at P requires the numerator to vanish there, i.e.
A(0)+B(0)=0. At O the leading pole orders of nonzero A and B y
have different parity and cannot cancel, so one tests every forbidden
high-degree polynomial coefficient independently. This proves necessity
and sufficiency of the displayed tests.

The script first precomputes every reduced polynomial product of each
basis numerator with w^a c^b for a+b<=N. It then generates binary
coefficient equations by applying the tests above to every ternary
coordinate. This is an exact linear system in h*2^N binary variables.
It uses polynomial bit arithmetic with the curve relation, not a
finite approximation to the function field. Echelon elimination gives
a basis for the entire solution space (each free-variable assignment
lifts uniquely by back substitution). Every basis vector is checked
against every original equation. For N<=6, independent direct
reconstruction of all 3^N coordinates verifies membership in the
appropriate Riemann-Roch space without reusing the forbidden masks.

The ranks of the eight systems agree with d=2^(N-2) from the abstract
decomposition of 13. For N=8 there are 5,120 unknowns, 87,480 nonzero
equations and rank 5,056 in each twist. The earlier raw system would
have 131,220 unknowns (20*3^8).

## 3. Evaluation maps and exact nonvanishing counts

Given a basis of the complete solution space, represent a section by
its d binary coefficients. A label evaluation is a reduced pair of
polynomials divided by x. It is zero exactly when both numerator
polynomials vanish. Thus every coefficient of each polynomial gives
one binary row in the matrix E_l of e_l. We keep all nonzero original
rows, use Gaussian elimination to compute their rank, and preserve an
explicit row-span certificate.

In the implementation, one computes all label evaluations by applying
the two substitutions (a,b)->(a+bx,a+by) along each tensor axis. This
requires O(N*2^N) function-field operations per basis vector, rather
than explicitly summing 2^N terms at each label. All operations are
exact in the reduced affine ring because the common denominator x
can be carried unchanged. For N<=6, the result is independently checked
by summing every binary monomial at every label.

For any two binary matrices E_i,E_j, the inclusion of their row spaces

    row(E_j) subset row(E_i)

implies ker(E_i) subset ker(E_j): every row of E_j is a linear
combination of rows of E_i. The converse also holds by elementary
finite-dimensional duality. In every one of the eight cases, for
every label l, each pivot basis row of E_0 is an explicit XOR of
original rows of E_l. evidence.json stores the row masks and the
indices in every XOR; row_replay.mjs independently checks these
combinations, the ranks, and the resulting counts. This proves
dominance rather than merely comparing dimensions. The label 0 is
itself part of the evaluation family, hence

    union_l ker(E_l)=ker(E_0).

The complement of that subspace has cardinality 2^d-2^(d-r).
At N<=6 the exact code also independently enumerates all 2^d
coefficient vectors and checks the all-label condition against the
all-x condition. At N=8 the linear certificates are sufficient; no
sampling or incomplete enumeration is used. The equality of the
all-y kernel to the all-x kernel follows from the certified containment
and equality of their ranks.

In these bounded cases the rank at a label depends only on its
Hamming weight, as is also implied by permutation of tensor sites.
The exact ranks by weight 0,...,N are:

| N | twist | ranks by Hamming weight |
|---:|:---:|---|
| 2 | O | 0, 1, 0 |
| 2 | P | 1, 1, 1 |
| 4 | O | 1, 2, 2, 2, 1 |
| 4 | P | 1, 2, 2, 2, 1 |
| 6 | O | 1, 3, 3, 4, 3, 3, 1 |
| 6 | P | 2, 3, 4, 4, 4, 3, 2 |
| 8 | O | 2, 4, 5, 6, 6, 6, 5, 4, 2 |
| 8 | P | 2, 4, 5, 6, 6, 6, 5, 4, 2 |

The equality of rank histograms in some cases is not enough to
establish dominance; the row-space certificates are the essential
additional step. A rank-two evaluation is not a hyperplane over F2:
its zero set has codimension two.

### General exact counting algorithm, without a dominance assumption

For arbitrary positive even N the same finite reconstruction and
linear system give a complete basis of each section space. Let L be
the finite set of binary labels and let r(J) be the rank of the
stacked evaluation rows for J subset L (r(empty)=0). Inclusion-exclusion
then gives

    F = sum_{J subset L} (-1)^|J| * 2^(d-r(J)).

Proof: the intersection of the zero sets for labels in J is the
kernel of the stacked matrix, with dimension d-r(J); inclusion-
exclusion on their union gives the formula. Duplicate kernels may be
removed, as may any kernel contained in another one. This is an exact
algorithm for every finite N, but potentially doubly exponential in N;
it is not claimed efficient in general. The greatest-kernel theorem
at N<=8 reduces this count to one rank calculation.

## 4. A general lower bound from tensor products

Let F_{N,t} be the exact full-weight count at integral slope in
a fixed representative D_t. For N and M positive even, the full-weight
products of sections give

    F_{N+M,t} >= sum_{i+j=t mod 2} F_{N,i} F_{M,j},

where labels O,P correspond to 0,1. To check injectivity of the products,
note that every nonzero section at the minimal height has actual
content divisor exactly its chosen representative: that divisor is
bounded above by the representative and has the same degree, since
a lower height would contradict the geometric lower bound. For two
nonzero pure tensors to be equal up to a rational scalar, their two
factors must be projectively equal separately. Projectively equal
factors have the same divisor class, so distinct class assignments
cannot collide. Within a fixed representative the scalar relating
projectively equal vectors has zero divisor and is a nonzero constant.
Over F2 this constant is 1. Thus products from distinct input tuples
remain distinct after the fixed rescaling by x when two P twists
are combined. Their weight evaluations are products of nonzero values.
This proves the convolution lower bound.

For example, using the exact eight-copy counts gives for each twist

    F_{8k,t} >= 2^(k-1) (3*2^62)^k = 3^k * 2^(63k-1), k>=1.

The lower bound is a guaranteed family of actual full-weight vectors.
It does not by itself imply an asymptotic lower bound on their fraction
among all sections, whose ambient dimension is exponential in N.
The conjectured stronger proportion is therefore left separate.

## 5. Negative control: pair matchings do not generate the full space

A tempting shortcut uses only the two degree-five two-copy sections
J (alternating, O twist) and T (full-weight, P twist) from 12.
Their binary first-row blocks are [0,1,1,0] and [a,b,b,1],
with a=x^2+x+p, b=x+p, p=(y+1)/x. For each perfect matching of N
sites, take every parity-compatible assignment of J or T to its
pairs, multiply them as tensors, and normalize each product to the
desired twist by the power x^floor(number of T factors/2).
This produces valid section vectors but does not span all sections.

pairing_control.mjs enumerates all perfect matchings for N<=8, uses
the exact two-copy evaluations and common denominator x^(N/2),
and computes the binary span rank of their complete evaluation tables.
This rank equals their section span rank because the product
evaluation matrix is invertible over K (x!=y). The results are the
same in both twists:

| N | generator count per twist | span rank | full dimension |
|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 |
| 4 | 6 | 3 | 4 |
| 6 | 60 | 10 | 16 |
| 8 | 840 | 35 | 64 |

Thus merely using pair products misses actual sections. The observed
span ranks are one half of the central binomial coefficient; no
all-N formula for this subspace has been proved. During exploration
we also tested certain products of four-copy witnesses and pair
blocks; these restricted generator sets still failed to span the
six-copy space in some cases. The committed exact solver avoids
assuming any such generation statement. The pairing negative control
is independently reproducible and is stored in pairing_evidence.json.

## 6. Verification

Run the scripts with Node >=18, without dependencies:

    node exact.mjs > /tmp/shtuka14.json
    cmp /tmp/shtuka14.json evidence.json
    node row_replay.mjs
    node pairing_control.mjs > /tmp/shtuka14-pairing.json
    cmp /tmp/shtuka14-pairing.json pairing_evidence.json

All binary polynomial arithmetic is exact. The pilot covers the
complete section spaces in the two permissible twists at N=2,4,6,8.
The independent direct checks cover all basis vectors and all labels
through N=6; N=8 is certified by the exact row systems, all
nullspace equation checks and inclusion certificates. No function-
field sampling, guessed low-degree ansatz, or floating-point rank
calculation is used.

| Verification | Count |
|---|---:|
| Nonzero reconstruction coefficient equations | 190680 |
| Nullspace basis equation checks | 11435100 |
| Independently reconstructed basis coordinates | 23994 |
| Independent direct label evaluations | 2184 |
| Label evaluation ranks | 680 |
| Explicit evaluation row-span implications | 1252 |
| Exhaustively enumerated coefficient vectors, N<=6 | 131108 |

EvaluationCertificates.lean submits the generic soundness of binary
row-sum certificates, the greatest-kernel equivalence, a finite
binary-vector-space cardinality theorem, and the exact dominant-kernel
count formula, using the pinned Lean 4.34.1 and Mathlib
d13f23b723b8a846827a245b89c10fc7d3f11612. It also submits 79 finite
batches covering all 1,252 XOR implications. Each batch checks the
actual supplied source-row sums coordinatewise using the soundness
lemma, not a numerical rank approximation. The exact correspondence
between function-field coefficient extraction and the raw rows is
checked by the JS arithmetic and justified mathematically; it remains
outside the Lean qualification. The full geometric proof and all
source-to-row and rank completeness arguments are not yet formalized
in Lean. A successful CI run would qualify only its stated declarations.

Study 13's documentation-inclusive head run 49184256585 completed
both jobs successfully. Study 12 and study 11 had already passed
their repaired Lean layers. A fresh local environment check confirmed
Node v22.16.0; Lean and Lake are absent; direct Git upstream DNS
resolution failed ("Could not resolve host: github.com"). Parent tree
has no AGENTS.md. This branch is stacked in the authorized tensor-lab
repository; no edits to upstream. The complete repository regression
and both pinned upstream builds remain outstanding. The manuscript
still requires independent semantic and prior-art review.

## 7. Continuation SHTUKA-TENSOR-15

The central open theorem is the all-power dominance and rank conjecture
in section 1. The finite proof at N=8 has reduced 256 label conditions
to one distinguished evaluation, with exact count 3*2^62 per twist.

1. Derive a coordinate-compatible explicit trivialization of the
   ordinary unipotent extension U over the degree-two étale torsor,
   and of the rational two-torsion line after the inseparable cover.
   Use End(S)=U directsum (U tensor P0) from 13 to construct an
   evaluation-aware basis for all even tensor powers. Do not infer
   dominance from abstract module multiplicity alone. Pair matchings
   are insufficient, as shown by the negative control.
2. Prove or disprove row-space dominance for every label and the
   predicted all-equal ranks floor(N/4), floor((N+2)/4). Investigate
   whether specialization and higher jets at the divisor x+y=0 can
   recover distinguished evaluations from mixed ones. Extend exact
   tests past N=8 only with explicit resource caps; preserve the
   complete rank and zero-weight certificates. If dominance fails,
   use the intersection-lattice count formula instead.
3. Qualify the new Lean layer, then connect its finite row matrices
   to a formal function-field polynomial model. Run the original
   upstream builds separately. Audit every declaration and retain
   failures with exact reasons.
4. Update the manuscript, distinguishing the finite verified
   full-weight counts from the conjectured asymptotic proportion.
   Preserve code, evidence and negative results in a separate branch,
   verify remote replay and provide commit-pinned links. CPU only.
