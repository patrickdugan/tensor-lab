# SHTUKA-TENSOR-16: complete four-event intersection census and sharp N=20 nonvanishing bounds

Parent: SHTUKA-TENSOR-15 at 0bd4f8371113fa569069dc2b073fc724d7b35eb7. Date: 2026-12-14. We work with the ordinary elliptic curve E/F2: y^2+xy=x^3+1 and the fixed-coordinate projective-height weighted-complement model of 12–15. The geometric descent and minimal relation ideal of 15 are mathematical inputs, not Lean-qualified geometry. This study establishes exact finite intersection ranks up to order four, with complete replayable rank witnesses, and rigorous upper and lower bounds for the first full-weight count beyond the dominance regime. No exact total count or priority claim.

## 1. Main result

At N=20 in the trivial integral-slope twist, the height is 50, and the binary dimension of the section space is d=2^18=262144. The all-x evaluation has rank five. There are M=binom(20,6)=38760 mixed labels whose zero-evaluation kernels can extend beyond the all-x kernel. Let F denote the actual number of full-weight sections.

**Theorem (computer-assisted exact interval).**

    L * 2^262055 <= F <= U * 2^262055,

where

    L=599272991867395688686944256,
    U=599272991961433236560494936.

Equivalently the full-weight fraction F/2^262144 lies in [L/2^89,U/2^89]. A convenient outward-rounded decimal enclosure is

    0.9681777353503 <= F/2^262144 <= 0.9681777355023.

The exact interval width in fraction units is

    (U-L)/2^89 = 94037547873550680/2^89
                < 1.52e-10.

Thus the full-weight percentage is between 96.81777353503% and 96.81777355023%. This is a rigorous interval, not a floating-point estimate of an exact count. The section space has enormous cardinality, so the integer uncertainty remains large despite the narrow relative interval. The P twist at N=20 has the exact fraction 31/32 from study 15.

The new ingredient is the following complete finite classification of the joint count-map ranks, proved by analytic rank upper bounds and explicit independent-column witnesses for every incidence orbit:

| Number of distinct labels | Incidence condition | Joint rank | Target attainable? | Number of unordered families |
|---:|---|---:|:---:|---:|
| 1 | generic | 26 | yes | 38760 |
| 2 | generic | 47 | yes | 751149420 |
| 3 | generic | 68 | yes | 9704302711320 |
| 3 | triangle | 64 | no | 47028800 |
| 4 | generic | 89 | yes | 94025677061375640 |
| 4 | triangle | 85 | no | 1822695201600 |
| 4 | xor_all | 84 | yes | 93699005400 |
| 4 | xor_empty | 84 | yes | 277263875070 |

Here generic means no nonempty subfamily has symmetric difference empty or the whole 20-site universe. Triangle means the family contains three distinct labels with empty symmetric difference. The two xor cases in the order-four census mean the symmetric difference of all four labels is respectively the whole universe or empty. No other possibilities occur for at most four distinct six-subsets.

In particular all pairs of additional bad events are independent after conditioning on the distinguished diagonal fiber. Triple independence fails on the empty-xor triangles, where the joint bad event is impossible. Four-set xor relations create additional positive correlations. The bounds use these actual correlations, not an independence or Poisson approximation.

## 2. The affine event model

Study 15 gives a coordinate-compatible basis for every integral-slope section after the multiplication-by-two cover. Here p=(N/2+t) mod 2=0. Binary words of even weight are paired with their complements, with equal coefficients and one free bit per orbit. Write W for that binary vector space, of dimension 262144.

For a six-subset B of the 20 sites (the y positions), group a word's ones by the counts i outside B and j inside B. The contribution of one complementary-word orbit to the count polynomial is

    Z^i W^j + Z^(14-i) W^(6-j).

In this formula W as a polynomial variable is separate from the vector space W. Choose one lexicographically earlier point from each non-fixed allowed complementary count pair (i,j), with i+j even. There are 26 such pairs. The fixed center (7,3) contributes zero. This identifies the count-polynomial space C with F2^26. The map c_B:W->C is onto: a count pair is realized by choosing a subset of the appropriate sizes inside and outside B, and the complementary word supplies the paired monomial. Different count pairs can be assigned independently.

The minimal relation of the two rational evaluation ratios from 15 has bidegree (14,6). At these label counts the only possible relation polynomials in the count space are zero and the nonzero relation R. It has the 12 complementary-pair representatives

    [(0,2),(1,3),(2,0),(2,2),(2,6),(4,0),
     (4,2),(4,4),(4,6),(6,2),(6,6),(7,1)].

In the coordinate ordering used in evidence.json this is the vector with bitmask 0x343c5a2. Its diagonal specialization is Z^4+Z^6+Z^8+Z^12+Z^14+Z^16, nonzero. Therefore the additional exclusions beyond the all-x kernel are precisely the events

    A_B={e in W : c_B(e)=R},   |B|=6.

A mixed label with a different number of y sites is dominated by the all-x evaluation at N=20,t=0 (study 15). For a six-subset, a zero mixed weight with zero count polynomial is also already excluded by all-x. Every event A_B lies outside the all-x kernel and inside the same nonzero all-x count-polynomial fiber, since its diagonal polynomial is R(Z,Z).

Write c_{B_1,...,B_q} for the stacked map to C^q. The intersection of A_{B_1},...,A_{B_q} is empty if (R,...,R) is outside the image. Otherwise it is an affine translate of the kernel, with size 2^(d-r) when r is the rank of the map. Dividing by 2^d gives its exact relative size 2^-r. This follows from ordinary binary rank-nullity, and the generic affine-fiber cardinality theorem is separately submitted to Lean. No expansion of the 262144-dimensional domain is required.

## 3. Incidence shapes and complete orbit coverage

For an ordered q-tuple of distinct six-subsets B_i, partition the 20 coordinates into the 2^q membership cells. The size vector s indexed by binary membership masks is a complete invariant under permutations of the 20 sites: equal cell sizes allow a coordinate bijection mapping all labelled sets. Permuting the q labels permutes bits of the cell index. A canonical representative of an unordered-family orbit is the lexicographically smallest cell-size string under those bit permutations (base 21 digits for counts 0 through 20).

For each fixed ordered cell-size vector, the number of labelled ordered families is 20! / product(s_i!). If the orbit under permutations of labels has size o, the number of unordered families in the canonical incidence orbit is

    (20! / product(s_i!)) * o / q!.

Division is exact because all q labels are distinct; the label-permutation action on actual ordered families is free.

The generator starts from the unique one-label shape [14,6]. To add a sixth-sized subset to a q-family, split each cell of size s_i into s_i-u_i and u_i, where 0<=u_i<=s_i and sum u_i=6. Reject a new label equal to an existing one and canonicalize under the permutations of q+1 labels. This construction is exhaustive by induction (remove one label from any target family). It gives exactly 1,6,73,2942 orbit types for q=1,2,3,4.

The independent rank-certificate replay does not rely on that enumeration procedure for completeness. It verifies validity and canonicity of every supplied shape, absence of duplicates, and its exact family count from the displayed multinomial formula. The disjoint orbit counts sum to binom(M,q) at every order. Thus the supplied orbits cover the entire finite family set even if the generator were incorrect. The two implementations use different pivot orderings and verify the source/target relation binding separately.

## 4. Analytic upper ranks and consistency obstructions

For a count polynomial in C, use five diagonal-coordinate functionals D_k, k=0,2,4,6,8: sum its coefficients whose minimal total count min(i+j,20-i-j) is k. These are the coefficients of the five independent univariate reciprocal pairs; the total count ten pair specializes to zero. For an individual input word, the five diagonal values are independent of B. The diagonal map C->F2^5 is onto. All q blocks must therefore have equal diagonal coordinates, giving 5(q-1) independent linear constraints. The image rank is at most

    26q-5(q-1)=5+21q.

For additional constraints define P_k for k=2,4,6,8,10, supported on the indicated minimal total count. For k<10 multiply the count-pair coefficient by j mod 2; for k=10 multiply by (j mod 2)+1. Complement changes j to 6-j, preserving parity, and at the fixed center (7,3) the last multiplier is zero. Thus all five functionals are well-defined on C, including a word mapped to zero in the fixed center. The ten rows D_k,P_k are independent: distinct total-count strata have disjoint supports, for k=2,4,6,8 both j parities occur and P_k is nonconstant on the stratum; the k=10 functional is nonzero while every D_k vanishes on that stratum. The explicit 26-bit row masks and their independent-rank check are in evidence.json.

Suppose a nonempty subfamily indexed by J has symmetric difference empty or the whole universe. Then for any even-weight word, the sum of j_B mod 2 over B in J vanishes, because it is the parity of the intersection with that symmetric difference. On the count strata k=2,4,6,8 this gives four independent relations

    sum_(B in J) P_k(c_B(e))=0.

If the subfamily has even cardinality there is also the k=10 relation, since the additional +1 terms cancel for an even number of labels. Each relation is independent of the common diagonal constraints and the other parity relations: one can vary a vector in the kernel of the diagonal map in a single participating block so as to vary any selected parity functional while leaving the others fixed. This follows from independence of the ten rows. Thus a triple dependency imposes four more constraints and a quadruple dependency five.

For at most four distinct six-subsets, there is at most one nontrivial subfamily with symmetric difference empty or the universe. Supports of size one or two cannot give such a relation (sets are nonempty proper, distinct, and two six-sets cannot be complementary in 20 sites). Two distinct supports of size at least three would have symmetric difference of size at most two, yielding an impossible second relation. A triple cannot have symmetric difference the universe because its total membership count is 18. The only cases are the generic, triangle, xor-empty and xor-all types in the theorem. These arguments give a proved rank upper bound for **every column** of every such shape.

For the relation target R the five diagonal values and five parity values in the displayed order are respectively

    (0,0,1,1,1),
    (0,1,0,1,1).

The repeated target always satisfies the common diagonal constraints. In a triangle the sum of its three P_4 values is one, contradicting a necessary constraint. In a four-label xor relation all repeated parity values sum to zero. Thus the triangle case is inconsistent. When the rank upper bound is attained, the image equals the subspace cut out by these independent constraints, so every other repeated target is attainable. This also follows directly from the explicit basis-column reduction in the certificates.

## 5. Lower ranks by explicit count-profile witnesses

For each incidence shape s, a binary input word can have any cell counts z_i with 0<=z_i<=s_i, subject only to even total k=sum z_i. Every such profile is realized by an actual even word. Its column in C^q is obtained by letting j_B=sum of z_i for cells in B and i_B=k-j_B, and placing the corresponding canonical count-pair unit vector in each block (zero at (7,3)). Conversely all columns from input words have exactly this form. Complement words give the same columns, so the profile collection spans the image of the actual section-space map.

The exact generator searches these profiles until it reaches the analytically established upper rank of section 4. Each independent pivot is stored as an actual profile index: mixed radix with digit z_i of base s_i+1, then encoded in four base36 characters. The product of the bases is at most 2^20, so this encoding is lossless. The number of even profiles is (product(s_i+1)+[all s_i even])/2. The witness search may stop early only when it attains the proved upper bound. It attains that bound in every one of the 3022 incidence orbits; no rank-deficient or unqualified case is dropped.

The certificate files rank-certificates-0.json through rank-certificates-6.json supply the actual witnesses for each orbit. The independent verifier rank_replay.mjs decodes each index, reconstructs its column, checks the even-word count constraint and all the analytic upper constraints, and checks independence using **lowest-bit pivots** (the generator uses highest-bit pivots). It separately verifies independence of the stacked analytic constraint rows, and reduces the repeated target in the witness column span. This is a lower-rank certificate for the exact finite matrix, combined with the all-column upper proof above. Completeness of orbit coverage is independently checked by total counts (section 3).

| Order | Canonical orbits | Total even profiles across orbits | Profiles examined | Independent witness columns |
|---:|---:|---:|---:|---:|
| 1 | 1 | 53 | 26 | 26 |
| 2 | 6 | 1839 | 631 | 282 |
| 3 | 73 | 121018 | 47260 | 4960 |
| 4 | 2942 | 21932356 | 8854089 | 261688 |

No hidden probabilistic rank assumption is used. We do not claim a general closed-form rank theorem for five or more simultaneous labels.

## 6. Independent exceptional counts and the conditional model

Let M=38760. Every triangle B_1 xor B_2 xor B_3=empty is determined by a pair with intersection size three; the third set is their symmetric difference. Counting ordered choices and dividing by six gives

    T=M * binom(6,3) * binom(14,3) / 6 = 47028800.

Every four-family containing such a triangle contains only one (two triangles would force a repeated set). Its count is T(M-3)=1822695201600.

For a quadruple with empty xor the fourth set is the symmetric difference of the first three, which must have size six. For full xor it is the complement of their symmetric difference, whose size must be fourteen. The fourth is distinct from the first three in either case: equality would force a pair of the other sets to be equal or complementary. Each valid ordered triple determines an ordered quadruple, and every unordered four-family has 24 orderings. Summing the complete three-label census by the number of odd membership cells thus gives

    Q_empty = 277263875070,
    Q_all   = 93699005400.

These independent counts agree exactly with the four-label orbit census. All other families are counted by subtraction from binom(M,q). In particular the number of consistent generic triples is 9704302711320, and of generic quadruples is 94025677061375640.

Because A_B is contained in the common nonzero diagonal fiber of codimension five, its conditional probability in that fiber is 2^-21. Any two distinct A_B have joint codimension 47, hence conditional probability 2^-42, proving conditional pairwise independence. Generic triples have conditional probability 2^-63; empty-xor triangles have zero joint probability. Generic quadruples have conditional probability 2^-84; four-set xor cases have 2^-79 (32 times the generic joint probability), and triangles within quadruples have zero probability. These are exact conditional probabilities for the uniform section distribution. They exhibit the failure of higher-order independence and explain why a naive independence model cannot give the exact count.

## 7. Bonferroni interval

Let epsilon be the relative size of the union of all the A_B in the full section space W. It is the extra singular fraction beyond the all-x kernel's relative size 1/32. For q=1,...,4 define S_q as the sum of the relative sizes of all q-fold intersections over distinct unordered families. Using the theorem,

    S1=M/2^26,
    S2=binom(M,2)/2^47,
    S3=(binom(M,3)-T)/2^68,
    S4=94025677061375640/2^89
       +(Q_empty+Q_all)/2^84.

All terms are exact rationals, with common denominator 2^89. Their numerators are

    S1: 357497900148491110318080
    S2: 3303590085948793159680
    S3: 20351397839650160640
    S4: 94037547873550680

For an individual section in k events, its contribution to S_q is binom(k,q). Pascal's identity implies the pointwise bounds

    k-C(k,2)+C(k,3)-C(k,4) <= 1_(k>0)
                             <= k-C(k,2)+C(k,3).

Indeed for k=n+1 the lower alternating sum is 1-C(n,4), the upper is 1+C(n,3), and for k=0 both are zero. Sum these inequalities over all sections and divide by 2^d; double-counting incidences justifies the intersection sums. We get

    S1-S2+S3-S4 <= epsilon <= S1-S2+S3.

In dyadic numerator form,

    354214567422834093768360 / 2^89 <= epsilon
         <= 354214661460381967319040 / 2^89.

The full-weight fraction is 31/32-epsilon, since the additional exclusions are disjoint from the all-x kernel. This proves the exact enclosure in section 1. For reference the corresponding conditional extra-failure probability within the common nonzero diagonal fiber is approximately 0.018312464, bounded by 32 times the two displayed fractions. The fraction of full-weight sections is approximately 96.81777354%, with the certified outward rounding stated there.

This tightens the old union bound of SHTUKA-TENSOR-15. It does not resolve the exact count: higher-order intersections can change the value within the certified interval. The use of four moments has made the remaining uncertainty in the fraction smaller than 1.52e-10.

## 8. Verification and qualification

Run from this directory with Node >=18 and no dependencies:

    node exact.mjs > /tmp/shtuka16.json
    cmp /tmp/shtuka16.json evidence.json
    node rank_replay.mjs > /tmp/shtuka16-replay.json
    cmp /tmp/shtuka16-replay.json rank-replay-evidence.json

The exact generator can also regenerate any witness chunk with node exact.mjs --chunk i for i=0,...,6; compare to rank-certificates-i.json. The independent verifier checks all witness chunks against the parent relation, their valid canonical incidence shapes and coverage, the actual column independence, the independent analytic constraints, target consistency, intersection sums and final interval. It never calls the generator.

| Check | Result |
|---|---:|
| Incidence orbit certificates | 3022 |
| Independent lower-rank witness columns | 266956 |
| Independent upper-constraint rows | 45044 |
| Total possible even count profiles across orbit reps | 22055266 |
| Profiles examined by generator | 8902006 |
| Complete overlap orders | 1,2,3,4 |

CountingBounds.lean submits actual generic finite counting lemmas: pointwise and summed Bonferroni bounds, the intersection-sum double count, binary vector space cardinality and attainable affine-fiber cardinality. It also includes exact arithmetic checks of the reported family totals, dyadic numerators, and outward decimal enclosure. The rank certificate checks themselves are executable exact JS computations with independently verified witnesses and on-paper upper bounds; the geometry, actual section-to-count-map link, finite orbit rank assertions and full intersection theorem have not been formalized in Lean. A successful finite counting CI run qualifies its stated declarations only. The initial run 49202741273 passed exact replay and seven of nine axiom-report declarations; the two Bonferroni declarations failed because a rewrite of Nat.succ was redundant after simplification had already converted it to n+1. The repair removes that rewrite and uses the three explicit Pascal identities directly. The failed elaboration printed sorryAx for those two statements; it is not a qualification. No custom axioms or native_decide are used in this candidate.

Prior 15 final head run 49192633512 completed both exact replay and Lean jobs successfully. The original two pinned upstream builds succeeded in 15, and their 39 distinct explicit axiom reports per candidate and dependency pins are preserved in the parent ci_receipts.json. No change is made to upstream, and the missing graph-leg/cover hypotheses from 01 are still an independent semantic issue. A fresh local check finds Node v22.16.0 and Git 2.47.3, but no Lean, Lake or elan; direct upstream git ls-remote still fails with "Could not resolve host: github.com". CI supplies a pinned Lean environment. No AGENTS.md in the inspected parent tree. The full tensor-lab regression suite remains unrun. This is a stacked research branch. We capped the incidence census at four events, selected to obtain rigorous small relative uncertainty without a much larger fifth-order enumeration.

## 9. Continuation: SHTUKA-TENSOR-17

The first dominance failure is now characterized to fourth order, with pairwise conditional independence, impossible triple triangles, and positively correlated four-set xor families.

1. Qualify the new finite Lean counting layer and connect its abstract cardinality facts to actual binary column witnesses. Formalize the count-pair and cell-profile map, analytic parity constraints and orbit coverage. This is a practical bridge to the earlier geometric descent theorem; full function-field and bundle semantics remain separate.
2. Investigate all-order rank structure of the mixed count maps. In particular distinguish affine dependencies of label incidence words from further relations among the higher total-count components. Do not extrapolate the rank pattern at q<=4. Seek an exact weight-enumerator or code-based count of the union, or a certified higher-moment improvement with declared resource caps. The N20 interval is already sharp in relative terms.
3. Revisit the generalization of the multiplication-by-two cover and evaluation ratios to other stable ordinary kernels, and the upstream graph-leg/cover comparison. Update the consolidated paper to include the dominance counterexample and rigorously bounded first exceptional count, with a semantic and literature audit. Preserve all failures and tests, verify remote head and reproducibility. CPU only.
