# The three length-ten images

[Prior prediction](REGISTRATION.md) · [Rank proof](RANKS.md) · [Replay](README.md#replay)

## Ordered first kernel

Use the [ordered-action and shear identities](../n4_d2_20261219/WARD.md), together with [closed quantum completions of the invariant generators and their marked products](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The first differential is the map induced by $Q_1$ on $Q_0$ cohomology. By the [highest-weight test](../g2_d2_20261219/README.md#complete-taylor-routing) its only possible target from $ECCAA_{10}$ is $DBBBAA_{10}$. The vertical triple removed from $(5,3,3,1,1)$ leaves $(4,2,2,1,1)$, and the dotted horizontal pair then gives $(4,2,2,2,1,1)$.

At both primes take the fourteenth column of the saved $ECCAA_{10}$ basis. At 251 this is the `complement` of its `1,10` route in the [Taylor file](data/g2-30.json.gz). Its only nonzero signature has seven singles and three pairs. The adjacent zero cohomologies fix both incident ranks by [the length induction](RANKS.md). Thus the column lifts to a rational cycle, including any additional signatures with coefficients reducing to zero. All projected kernel coefficients are integral at the two primes after removing the common factors. In particular the ordered polynomial integrals involve only small factorials of the Taylor degrees.

Retain the [colour factor and relative coefficients](../g2_d2_20261219/KERNEL.md#one-interaction-on-the-reduced-witness). With native adjoint Casimir $24\lambda$, the eigenvalue on short-root-first labels $(x,y)$ is $\lambda(2x^2+6xy+6y^2+10x+18y)$. Let $K$ be the two-adjoint Casimir difference in units of $\lambda$ and $T$ the exchange of the output colours. After extracting $\lambda/2$ the two operations are

| Active blocks | Choices | Output blocks | Colour action |
|---|---:|---|---|
| Single and pair | $7\cdot3=21$ | Two singles | $K$ |
| Two pairs | $\binom32=3$ | Single and pair | $-4K/3-8TK/3$ |

[fan.hpp](fan.hpp) uses the [dual seminormal paths](../g2_d2_20261219/FRAMES.md#the-single-letter-prefix). First expose the active blocks. For two pairs put the surplus slot before the vertical triple. Exchange the surplus with the first inserted slot before grouping the output as a single and a pair. Transport the two active strips through each spectator. At **every intermediate step** retain every possible removal of a vertical triple, including removals below the third row. Project onto the stated remaining diagram only at the end.

## Image modulo all boundaries

[arrow.cpp](arrow.cpp) checks the input and output splits. Either channel alone fails the output split. Their sum passes. On deterministic test vectors at lengths ten and eleven the two nonzero terms in the classical anticommutator cancel. Let $D_9$ denote the complete incoming split at $DBBBAA$ and $v$ the projected output with the common nonzero factor extracted. The cochain and image tests are
$$
\begin{aligned}
\dim H^{10}(ECCAA)&=14\,424-8\,747-5\,663=14,\\
\dim H^{10}(DBBBAA)&=2\,277-1\,772-504=1,\\
\operatorname{rank}D_9&=1\,772,\qquad
\operatorname{rank}[D_9\mid v]=1\,773 .
\end{aligned}
$$

A second factorization of the transpose produces 505 independent annihilators. Verify every pairing with all 4,694 boundary columns. The first nonzero evaluation on the sum is at zero-based index 47 in each calculation. Entries below are centered residues.

| Prime | Nonzero output entries | Single and pair | Two pairs | Sum |
|---|---:|---:|---:|---:|
| 251 | 1,107 | 31 | $-114$ | $-83$ |
| 239 | 1,103 | 70 | 77 | $-92$ |

[control.py](control.py) instead constructs the $6\,556$ by $9\,669$ pure-pair split using the older Python paths. [cycle.cpp](cycle.cpp) solves for a new vector with prescribed free coordinates. Python checks its split again, assembles the three bare contributions with [first_order.py](../g2_d2_20261219/first_order.py), checks the output split and rebuilds $D_9$. With 9,619 nonzero source and 1,946 nonzero output entries, FLINT gives the same two ranks at 251. No saved witness or C++ kernel action enters this check.

## Translations and cutoff

At length ten the immediate predecessors $CBBBAA,DBBAAA,DBBBA$ of $DBBBAA$ have zero cohomology. Its translates to $EBBBAA$ and $DCBBAA$ are nonzero by [Taylor lowering](../su_windows_20261220/PROOF.md#taylor-lowering). The single-box composite scalars are $12-4=8$ and $12-1=11$. Both columns also occur among the independent routes. Simultaneous translation commutes up to the graded sign with the ordered operation, since the differences are invariant and the two weights in each affine argument add to one. The unique possible first predecessors of those targets are $FCCAA$ and $EDCAA$ respectively. Thus both maps are nonzero. The generated columns are closed to all orders, so the rank bounds are
$$
14-13=68-67=71-70=1 .
$$

For a transposed source $t$ and page $r\ge1$ the [Taylor identities](../n4_d2_20261219/WARD.md) require $t_3\ge2+r$. Subtract $r$ from its first three rows, insert $r$ rows of length two before the tail, and change letter length $Y$ to $Y+1-r$. [pages.py](pages.py) checks every source outside the generated span. Only the three displayed targets are nonempty. In particular $EBBBB$ has third row two. At native weight $(n_+,n_-;\theta_1,\theta_2,\theta_3)$ a first map adds $(1,1;-1,-1,-1)$. Translating the full character of each source by this vector gives exactly the target character, multiplicities included. Level is conserved, so the cutoff loses no incoming map.
