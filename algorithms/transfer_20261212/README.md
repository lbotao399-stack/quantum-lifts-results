# Three prospective primitive discoveries and their perturbative fates

All three first draws passed within one resource envelope. Each class survives all formal pages under the hypotheses in [the orthogonal proof](SO.md) and [the symplectic proof](SP.md). In the symplectic case the decisive minors also give **exactly one copy** in the specified highest type. These are statements about the relative holomorphic jet complex of undeformed four-dimensional $\mathcal N=4$ SYM, conditional on the formal master equation, symmetry, closed graviton and pagewise Cartan assumptions. They do not identify physical anomalous dimensions, canonical quantum completions or instanton protection.

Here $Y$ counts letters, $j$ is the original level, and each charge lists three flavours before the two dotted degrees. $Sp(5)$ means $USp(10)$.

| Task and exact output | Charge | $Y$ | $j$ | Decisive pairing | Timed independent review |
|---|---|---:|---:|---|---|
| [SO(50)](trials/0/artifacts/generation/certificate.json) | $(36,10,7;0,0)$ | 52 | 106 | $(1,0)$ | [261 dominant weights](trials/0/artifacts/review/review.json) |
| [SO(82)](trials/1/artifacts/generation/certificate.json) | $(68,10,7;0,0)$ | 84 | 170 | $(0,1)$ | [645 dominant weights](trials/1/artifacts/review/review.json) |
| [Sp(5)](trials/2/artifacts/generation/certificate.json) | $(9,2,2;1,1)$ | 13 | 32 | $-792$ | [character, signs, determinants and all maps](trials/2/artifacts/review/review.json) |

The [frozen novelty review](NOVELTY.md) compares to the public project inventory. The symplectic charges were proposed previously. Existence and the page decision at this rank were open. The two orthogonal channels are separated at **each** fixed rank. Counting two ranks of one channel is forbidden. The counted types are the transverse trace and traceless cubic and the single symplectic parent. The output is a complete test of these primitives. It is not a census of every charge at these levels.

## Why the two orthogonal lines are independent

Both simultaneous tests use the cubic probes with exponents $(2,1,0)$ and $(0,3,0)$. At the first selected common highest weight in each search, the harmonic components with absolute transverse weights one and three give the same two by two matrix. The two rows have distinct axial eigenvalues $1$ and $9$ under the stabilizer of the flag and metric. The [finite source construction](SO.md#native-finite-sum-and-exact-pairing) specifies every coefficient via signed determinant contractions and adjacent swaps. The determinant and both paired inverse columns are
$$
\begin{aligned}
 \left(-\frac27\right)\frac18-\left(-\frac3{14}\right)0 &=-\frac1{28},\\
 \begin{pmatrix}-2/7&-3/14\\0&1/8\end{pmatrix}
 \begin{pmatrix}-7/2&-6\\0&8\end{pmatrix}
 &=\begin{pmatrix}1&12/7-24/14\\0&1\end{pmatrix}
 =\begin{pmatrix}1&0\\0&1\end{pmatrix}.
\end{aligned}
$$
The first trial takes the first column, the second takes the second. These functionals vanish on the whole joint lower span, including two reflection-odd factors. Thus the rank-two test survives that quotient. The flavour highest weights are essential to the order-one finite-identity test. The only even-row completions are $(36,10,6)$ and $(68,10,6)$ respectively. The polarized auxiliary Pfaffian removes the top Cartan kernel. At orders two, four and six the terminal reflection-even length is odd. At three, five and seven the entire target is Cartan detected. A positive incoming order needs negative dotted degree, and outgoing order eight requires third flavour $7-8=-1$. The two searches retained 9 and 68 eligible double-channel weights, respectively. The registered first-pivot rule selects only one weight per trial.

## A single symplectic highest multiplicity

The native highest diagram is $(9,2,2,2)$. Write $I$ for the kernel of specializing stable traces to this symplectic rank, and $C$ for the stable trace complex as in [Section 1](SP.md#1-exact-test-on-the-identity-complex). The subscripts below denote lengths. The input and output of each displayed map use this highest diagram, except where the incoming charges are specified separately.

| Test | Certified minor size | Determinant modulo 1000003 |
|---|---:|---:|
| Actual identity boundaries from length 13 | 49 | 747121 |
| Differential from the length-14 identities | 14 | 117564 |
| Differential and commuting coefficients together | 19 | 88173 |
| Incoming identity boundaries at $(10,3,3;0,0)$ | 116 | 850564 |
| Incoming differential and commuting coefficients | 199 | 149555 |

The independent character calculation gives $\dim I_{14}=69$ and $\dim I_{15}=14$ in the parent calculation. A minor of size 14 means the retained terminal observations detect the full differential. The integer combination of 135 Pfaffian terms in the certificate is closed and has vanishing stable commuting class. The stable primitive is prescribed by the [finite homotopy formula](SP.md#4-upper-bounds-and-witness-extraction). The integral 20-term functional kills every identity boundary and has value $-792$ on the combination. Every element of $I_{14}\cap Q_0 C_{13}$ is killed by both the differential and the commuting observations. Thus the *lower* bounds on the two ranks and the nonzero pairing give
$$
 1\ \le\ \dim\frac{I_{14}\cap Q_0 C_{13}}{Q_0 I_{13}}
 \ \le\ (69-19)-49=1 .
$$
The stable cohomology at the odd length 13 vanishes. The exclusions in [Section 5](SP.md#5-complete-primitive-exclusions) kill all lower products and descendants. This is an exact primitive multiplicity in that type. It makes no dimension assertion for other types sharing the same torus weight.

The only possible incoming order is one. In its own type the length-14 ideal has dimension 315. Its quotient has dimension at most $315-199-116=0$. The first outgoing target $(8,1,1;2,2)$ at length 13 vanishes. For $(7,0,0;3,3)$ at length 12 the full quadratic top has dimension 12. The translation images give four independent identities while the merged-trace conditions impose eight independent constraints. Thus $12-8-4=0$ unaccounted directions remain and the finite target is Cartan detected. The next incoming dotted degree is $1-2=-1$ and the next outgoing second flavour is $2-3=-1$. This covers the full induced maps, including first-correction freedom. No bare $Q_2$ calculation on a preferred correction is needed.

## Prospective record and resources

* [Method freeze](https://github.com/lbotao399-stack/quantum-lifts-results/commit/fc1535f2435920200f2cb27b77cf880d38296c1e) includes [all three windows](REGISTRATION.md), proofs, engines and [hashes](SOURCE.json).
* [Single disclosure commit](https://github.com/lbotao399-stack/quantum-lifts-results/commit/e372f0d2a1e14515299e1a5c455d061bbe29fc4b) precedes generation. All three workspaces and clocks were initialized before the first disclosure. No patch, replacement, redraw or failed attempt occurred within the batch. [All commands and controller output](INTERACTIONS.json) include the exact prompt and human intervention record.
* [Timed files](https://github.com/lbotao399-stack/quantum-lifts-results/commit/684a7cdeca16e91bcb1f53da4d7e1a9fa64b1f3b) preserve the three complete directories. The first appearances of these outputs are the generation stages in the [first](trials/0/TRIAL.json), [second](trials/1/TRIAL.json) and [third](trials/2/TRIAL.json) trial receipts, on 12 December 2026 UTC. All three workspaces used CPUs 0–3. The nine stages were serialized.

| Aggregate check | Measured or charged bound | Limit |
|---|---:|---:|
| First clock start through last finish, ns | 79888582649 | 3600000000000 |
| CPU seconds including three one-second disclosure copy allowances | $18+18+87+3=126$ | 14400 |
| Maximum timed controller and worker RSS upper bound, bytes | 424943616 | 17179869184 |
| Final workspace files including receipts, bytes | 264938 | 10737418240 |

Controller workspace counters before final receipt writes sum to 263885 bytes. Each extra disclosure copy was sequential, restricted to one core and capped at 1 GiB of virtual memory. The three clocks include GitHub disclosure time. The [archive check](receipt.json) verifies the original receipts. The [post-trial cross-check](decision.json) accounts for the three copies, final receipt bytes, non-overlap and the additional dimension deduction. The separately repeated scientific replay reproduced both the certificates and independent review files byte for byte.

## Reproduction

With Python assertions enabled, run from this directory. The first command uses the standard library and verifies the archived receipts without a solver run. The second and third commands require the original toolchain and python-flint 0.9.0 as described in [the registration](REGISTRATION.md). The strict replay authenticates the compiled library against the frozen build.

~~~sh
python3 -B audit_result.py
sh build.sh
python3 -B verify_archive.py --replay
~~~

For a different compiler build, invoke the generation and review commands of [stage.py](stage.py) in empty output directories on the three published TASK files, then compare the resulting scientific JSON files. Never count such a replay as a new trial.
