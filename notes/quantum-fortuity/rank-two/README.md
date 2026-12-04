# A second torsion class in quantum fortuity

At the first fortuitous level of $\mathrm{USp}(4)$, the seven-letter class with energy $E=9$, flavour charges $(R_1,R_2,R_3)=(3,2,2)$ and spins $(J_L,J_R)=(1,0)$ survives in completed cohomology after inverting the loop parameter $\hbar$. Its coset modulo the image of universal symplectic traces has annihilator $(\hbar)$. This determines the quantum status of the previously known classical threshold state at level $2(E+J_L)=20$. [Classical threshold](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/supplement/supplement.tex#L740) · [Physical highest-weight block](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b362a657a92a929d13fba7ef102dc29753edcbc9/algorithms/physical_block_20261124/README.md) · [Image handout](images.zip)

## One finite-rank relation

Let $D$ denote the dimension of the defining representation, including the value of an empty colour trace. Evaluation $\pi_4$ sets $D=4$ and evaluates the ordered traces on four-dimensional symplectic matrices. It intertwines the formal trace supercharge $\mathbf Q_D$ and the finite-colour supercharge $\mathbf Q_{\mathrm{USp}(4)}$. After specializing $D=4$ in the formal trace space, write $I_4$ for the kernel of finite-colour evaluation and $Q_0$ for the tree differential.

The source has flavour degrees $(4,3,3)$, derivative counts $(0,0)$ and eight letters. The one-loop test uses the following two spaces. The superscript on $I_4$ counts letters within the indicated grading. [Exact finite-relation ranks](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b362a657a92a929d13fba7ef102dc29753edcbc9/algorithms/physical_block_20261124/fortuity_receipt.json)

| Flavour degrees | Derivative counts | Letters | Dimension of $I_4$ | Rank of $Q_0$ on $I_4$ |
|---|---|---:|---:|---:|
| $(4,3,3)$ | $(0,0)$ | 8 | 112 | 58 |
| $(3,2,2)$ | $(1,1)$ | 7 | 211 | 134 |

There are $112-58=54$ closed source relations. Take the eight-letter polynomial $R_0$ specified by 74 columns of the archived relation matrix. Its expansion contains 2,139 trace monomials. Let $\lambda$ be the specified linear functional extracting 54 coefficients of eight-letter words at derivative counts $(1,1)$. With $Q_{1,4}$ the first quantum coefficient at $D=4$, exact arithmetic gives

$$
Q_0R_0=0,\qquad \pi_4R_0=0,\qquad
\lambda(Q_0 I_4^7)=0,\qquad \lambda(Q_{1,4}R_0)=160.
$$

The two appearances of 54 count a kernel dimension and a number of word coefficients, respectively. The verifier checks $\pi_4R_0=0$ in all 149 finite coordinates and checks the functional on the tree images of all 211 target relations. The integer 160 uses the coefficients in the certificate. [Exact source and functional](certificate.json) · [Replay](verify.py)

## Universal completion

The stable cocycle is the following polynomial in the repository's loop parameter. Its coefficient $R_t(D)$ has derivative counts $(t,t)$, flavour degrees $(4-t,3-t,3-t)$ and $8-t$ letters.

$$
R(\hbar)=R_0+\hbar R_1(D)+\hbar^2R_2(D)+\hbar^3R_3(D).
$$

The total Taylor degree exceeds the letter number by two. On the $r+1$ active letters of an order-$r$ fan there are at most $r+3$ flavour slots. The action requires $3r$. Thus every $Q_{r,D}$ with $r\ge 2$ vanishes on these four cochains. The last coefficient has flavour degrees $(1,0,0)$, so $Q_{1,D}R_3(D)=0$ as well. The remaining three equations are identities in formal words,

$$
Q_0R_t(D)=-Q_{1,D}R_{t-1}(D),\qquad 1\le t\le3.
$$

| $t$ | Formal frame dimension | Tree rank out | Terms in $R_t(4)$ | Terms on each side of the equation at $D=4$ |
|---|---:|---:|---:|---:|
| 1 | 816 | 365 | 5,608 | 7,218 |
| 2 | 427 | 199 | 2,333 | 2,574 |
| 3 | 35 | 17 | 86 | 74 |

The one-loop colour contraction can split a nonempty trace into two arcs, at most one of which is empty. The other contraction terms join or reverse traces. Hence $Q_{1,D}$ is affine in $D$. Each supplied $R_t(D)$ has polynomial degree at most $t$ in $D$. Coefficientwise evaluation at $D=2,4,6,8$ proves all three identities for indeterminate $D$. This gives a class in the universal cover before choosing the finite rank. [Fan selection rule](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/supplement/supplement.tex#L278) · [Symplectic colour contraction](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/so7_cartan_target_20261118/native/q1_sp.py#L148)

## Where the torsion lives

Because $\pi_4R_0=0$ as a cochain, division by $\hbar$ gives a regular, finite-colour cocycle $\mathcal O$. Brackets denote cohomology classes and $H(\pi_4)$ is the map induced by trace evaluation.

$$
\mathcal O=\frac{\pi_4 R(\hbar)}{\hbar},\qquad
\mathbf Q_{\mathrm{USp}(4)}\mathcal O=0,\qquad
\hbar[\mathcal O]=H(\pi_4)[R(\hbar)].
$$

The tree connecting map $\delta_0$ takes a finite cycle to the tree variation of any formal lift, modulo $Q_0 I_4$. It vanishes on the image of formal tree cycles. For the leading term of $\mathcal O$,

$$
\delta_0[\pi_4 R_1]=[Q_0R_1(4)]=-[Q_{1,4}R_0],
\qquad \lambda(Q_0R_1(4))=-160.
$$

Hence the leading class is outside the tree image. Taking the constant coefficient of a putative regular stable preimage rules out a regular quantum preimage of $[\mathcal O]$. The nonzero coset is killed by one power of $\hbar$.

A differential entering this seven-letter class at order $r$ requires derivative counts $(1-r,1-r)$. Only $r=1$ is possible. At zero derivatives its seven-letter source has tree dimension $162-59-103=0$. Two native rank runs give lower bounds 59 and 103 at primes 1000003 and 2147483647. Nilpotence and the exact character dimension 162 force both rational ranks. The explicit completion excludes every outgoing differential. Consequently the state remains nonzero over the Laurent field $\mathbb Q((\hbar))$.

In the full **highest-weight multiplicity block**, the physical tree calculation gives stable-image multiplicities $0,21,0,1$ at lengths $5,6,7,8$, and one additional class at length seven. The stable tree classes have regular marked-product completions. Subtracting the corresponding completed classes removes an arbitrary leading coefficient. The finite charge block is complete over $\mathbb Q[[\hbar]]$, so iteration generates completed cohomology from these 22 stable classes and $[\mathcal O]$. Therefore

$$
H(\mathbf Q_{\mathrm{USp}(4)})/\operatorname{im}H(\pi_4)
\cong \mathbb Q[[\hbar]]/(\hbar)
$$

in this block. The three flavour weights belong to one fundamental $\mathrm{SU}(3)$ representation. [All four classical images](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b362a657a92a929d13fba7ef102dc29753edcbc9/algorithms/physical_block_20261124/README.md#result-and-coupling-scope) · [Marked-product completion](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L3474)

## Identification in the physical radial form

Use the archive's primitive integral seven-letter harmonic representative. Its lift to formal words has tree variation pairing $27480186972209549952$ with $\lambda$. The coefficient of this harmonic state in $[\pi_4 R_1]$ is

$$
\frac{-160}{27480186972209549952}
=-\frac{5}{858755842881548436}.
$$

Independently, multiplying the finite coordinates of $\pi_4R_1$ by the archived physical Gram matrix gives mixed radial pairing $-6861728138783153448960000$. Dividing its square by the harmonic norm squared gives the squared norm of the harmonic projection,

$$
\bigl\|[\pi_4R_1]\bigr\|_{\rm tree}^{2}
=\frac{105890866339246195200000}{2650480996547989}.
$$

This identifies the divided class in the free radial form with the repository's original trace normalization. [Physical Wick form and harmonic norm](https://github.com/lbotao399-stack/quantum-lifts-results/blob/b362a657a92a929d13fba7ef102dc29753edcbc9/algorithms/physical_block_20261124/README.md#L273) · [Exact pairings](certificate.json)

## Physical significance of the omega relation

At level 24 in $\mathrm{USp}(6)$, the archived stable product $P(\hbar)$ has tree term $P_0=Q_0K$ for a finite-colour primitive $K$. Its first coefficient is $P_1$. In the archived lowering convention,

$$
[P_1-Q_1K]=-112[\omega_{\rm low}].
$$

The product is zero in tree cohomology. In the surviving quantum block it vanishes to precisely first order at the weak cusp. Its first coefficient after removing the boundary selects a definite finite-colour BPS line. An invertible regular change of bases preserves the order of this zero. The coefficient $-112$ refers to this particular product and lowered representative. The two rank-three cusps have the same formal survivor count of 150 in this physical block, although the images of stable traces over $\mathbb Q[[\hbar]]$ differ. [Rational product identity](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/README.md#the-first-quantum-product-relation-in-this-sector) · [Two-cusp block](https://github.com/lbotao399-stack/quantum-lifts-results/blob/39a31d7542ae66760a46e1b9bfee4d7c44a287f8/algorithms/dual_singlets_20261118/l24-so7-sp3/README.md)

The level-20 example occurs in a different simple Lie algebra. Its existence shows that a weak-cusp torsion coset can be detected within a single theory. The calculation at rank three concerns the level-24 lowered class. Transferring its torsion order to the original level-28 $\omega$ requires a filtered quantum Ward map for the substitutions. Identifying an individual S-dual operator or a normalized finite-coupling OPE coefficient requires separate physical input. [Classical lowering map](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/dual_singlets_20261118/sp3_omega/README.md#lowering-to-the-known-nine-letter-class)

## Replay

Use Python 3.10 or later and a C++17 compiler. Supply the [native calculation checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) and the [physical block directory](https://github.com/lbotao399-stack/quantum-lifts-results/tree/b362a657a92a929d13fba7ef102dc29753edcbc9/algorithms/physical_block_20261124). The replay also reads the published chunks when the assembled frames are absent.

    python3 notes/quantum-fortuity/rank-two/verify.py \
      --native-repo /path/to/native-checkout \
      --physical-block /path/to/physical-checkout/algorithms/physical_block_20261124

In the certificate, indices are zero-based. Source coefficients multiply the original null-relation columns. Each correction entry gives its frame index and the polynomial coefficients in ascending powers of $D$. A detector entry gives an ordered multitrace and its coefficient. A letter records its two derivative counts and its ordered flavour-index list.
