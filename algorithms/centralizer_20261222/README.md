# Restriction at scalar collisions in $\mathcal N=4$ SYM

[Duality guide](../../guide/duality.md) · [Power test](POWERS.md) · [Map](CHAIN.md) · [Zero background](RANK.md) · [Completed rings](VACUA.md) · [Two-loop calculation](TWO.md) · [Replay](#checks)

In the ordered relative jet theory the marked ring admits restriction to every scalar centralizer at all orders. The induced maps compose. In the formal neighbourhood of a commuting semisimple scalar triple the same construction identifies the full cohomology ring with that of the unshifted centralizer. These statements use the [operator and marked-product hypotheses](CHAIN.md) with the inherited invariant forms.

## What the comparison distinguishes

For $SO(2r+1)$ and $Sp(r)=USp(2r)$ match the $r$ opposite pairs of scalar eigenvalue triples. Let $s$ be the number of zero pairs. Use $S=\operatorname{Tr}(\lambda_+\lambda_-)$ with the two odd first dotted jets. A regular class uses only nonnegative powers of the native loop parameter $\hbar$.

* **At most two zero pairs.** The [completed rings are isomorphic](VACUA.md#the-first-two-zero-blocks), including $\hbar$-torsion, by reduction to common factors and the two low-rank Lie isomorphisms. With zero pairs absent the defining traces agree on all blocks in matching trace units. At one or two zero pairs the Lie isomorphisms change the defining traces.
* **Three or more zero pairs.** The [first vanishing power](POWERS.md) is $r+s-1$ in the orthogonal theory and $r+1$ in the symplectic theory. Thus the named quadratic operators cannot be identified up to a unit. At the origin the charge space of $S$ is a free line, ruling out any charge-preserving regular ring isomorphism for $r\ge3$.
* **After inverting $\hbar$.** Both power subalgebras have first vanishing power $r+1$. For $SO(21)$ the [same operator $S^{12}$](POWERS.md#four-distinct-positive-orders-for-one-operator) has annihilator orders $0,1,3,4,5$ on different scalar strata. For $Sp(10)$ it vanishes everywhere.
* **Special unitary.** [At every scalar orbit](VACUA.md#the-unitary-theory) the traceless block decomposition gives the completed theory. The first vanishing power is $N$ for $SU(N)$ before and after inversion.

These results distinguish the two regular weak-coupling descriptions. They do not identify the global Laurent rings or decide S-duality at inverse physical couplings.

## Why the restriction is corrected

On the [invariant four-letter test](TEST.md) the difference of restricting before or after $Q_2$ has components $-40/3,40/3,20/3$ for $SO(9),Sp(4),SU(4)$ respectively. In the prescribed fluctuation expansion the second correction is necessary. This cochain test is separate from the [nonzero $G_2$ second differential](../g2_d2_20261219/README.md).

1. [Cancel the charged terms](CHAIN.md#solving-the-map-equation) by contracting a weighted odd variable with one unused flavour retained.
2. [Use two independent scalar directions](RANK.md#two-independent-scalar-directions) to prove that the induced map has no negative background powers and that restriction is transitive. [Quadratic deletion](RANK.md#removing-a-plane-or-a-line) then preserves relations at every order.
3. [Contract the charged fluctuations](VACUA.md#removal-of-charged-fluctuations) on a formal slice. [Regroup products by ideal](FACTORS.md) using the common-root homotopy on arbitrary cochains.
4. [Project to the top exterior coefficient](POWERS.md#exact-torsion-order) to exclude all earlier primitives of an excess power.

## Checks

From this directory with Python 3.10 or later and assertions enabled run

~~~sh
python3 -BS two.py
python3 -BS exterior.py
python3 -BS offblock.py
python3 -BS powers.py
~~~

[The execution record](receipt.txt) includes source hashes and the terminal order tests. [The full-basis calculation](two.py) uses trace-dual bases and direct nested brackets. [The second calculation](offblock.py) uses only opposite charged spaces, expands traces as matrix-unit cycles and applies the linear split to the $t^{-1}$ coefficient of the second correction. The two calculations share the ordered integral and divided-letter conventions. [The exterior check](exterior.py) tests the kernel anticommutators on all 512 basis entries for three inputs, the two primitives on the overlap and the omission of the charged ghost and scalar.

[The power check](powers.py) reads the full rank-three table, specializes the two fifth-order minors at $d=3$ and checks the [predicted orders](POWER_TEST.md) on all 139 multiplicity partitions. It uses the proved single-factor orders, including the exclusions of earlier columns. To rerun those inputs use

~~~sh
for c in 1 2 3 4; do python3 -BS ../power_rule_20261220/cores.py "$c" 3; done
python3 -BS ../so_d4_20261220/verify.py
python3 -BS ../power_rule_20261220/review.py
~~~

For a further polynomial check with python-flint run `python3 -B ../power_rule_20261220/family.py 1 2 3 4`. The finite tests check the stated coefficients and examples. The all-order arguments are in the linked proofs.
