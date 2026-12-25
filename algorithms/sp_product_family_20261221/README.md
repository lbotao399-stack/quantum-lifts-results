# One BPS sector for every $SO(2r+1)$ and $Sp(r)$ from rank four

[First test](REGISTRATION.md) · [Comparison](COMPARISON.md) · [Rank four](../sp4_product_20261221/README.md) · [Rank descent](DELETION.md) · [Multiplicities](RANKS.md) · [Symplectic product](CONTACTS.md) · [Orthogonal current](CURRENT.md) · [Physical assumptions](PHYSICAL.md) · [Checks](receipt.txt)

In undeformed four-dimensional $\mathcal N=4$ SYM, compare $SO(2r+1)$ and $Sp(r)=USp(2r)$ at rank $r\ge4$. Fix energy $E$, left and right spins $J_L,J_R$, internal highest charges $R_i$ and level $j$ by

$$
(E;R_1,R_2,R_3;J_L,J_R)=(2r+5;2r-1,2,2;1,0),
\qquad j=2(E+J_L)=4r+12 .
$$

**The formal survivor multiplicities agree at every rank in this family.** The orthogonal theory has two extra classical copies, both removed by the first differential. In the symplectic theory one classical primitive is the leading class of a protected product divided by precisely one power of the loop parameter. Under the [physical hypotheses](PHYSICAL.md) the ranks exhaust the losses on both sufficiently weak branches, including any further nonperturbative loss there.

| Rank | Level | Orthogonal classical | Symplectic classical | Survivors per flavour component on either side | Survivors with flavour multiplicity |
|---:|---:|---:|---:|---:|---:|
| 4 | 28 | 528 | 526 | 526 | 11,046 |
| 5 | 32 | 1,416 | 1,414 | 1,414 | 50,904 |
| 6 | 36 | 3,289 | 3,287 | 3,287 | 180,785 |
| 7 | 40 | 6,935 | 6,933 | 6,933 | 540,774 |
| 8 | 44 | 13,635 | 13,633 | 13,633 | 1,431,465 |

The stable character at $2J_L=2$ less 17 gives the common answer, including the [separate rank-four calculation](../sp4_product_20261221/RANKS.md). The flavour multiplicity for highest weight $(2r,3,3)$ is $(r-1)(2r-1)$. The last column counts this whole representation at the specified spin weight.

## A basis and an obstruction to regular matching

Take the [ordered relative ring](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md) with native parameter $\hbar$. Eliminate the classical contractible pairs by their invertible constant minors. The incoming arrow on the remaining free modules is zero since its entire limiting source has closed stable completions. The middle cohomology is the kernel of the outgoing arrow and reduces injectively to classical cohomology modulo $\hbar$. Indeed division of a divisible cycle by $\hbar$ gives a cycle.

Select the same protected product columns on both sides by independent diagonal coefficients at the two even lengths. If a scalar trace is longer than $2r$, use Newton reduction in the $r$ squared eigenvalues and polarize and translate the resulting relation. This uses the same defining traces on the two groups and the extra orthogonal zero eigenvalue adds nothing. For the final column take the [specified product $P$](CONTACTS.md#the-same-protected-product) on the orthogonal side and the class $[P]/\hbar$ on the symplectic side. At rank four use the [34 explicit recipes](../sp4_product_20261221/product.json). The reductions form a basis of the surviving space by [the two first images](CURRENT.md#full-first-rank) and diagonal injectivity. Successive subtraction in increasing powers now gives regular bases.

The quotient by all regular products of the prescribed protected generators is, per flavour component,

$$
SO(2r+1)\colon 0,\qquad
Sp(r)\colon \mathbb Q[[\hbar]]/(\hbar).
$$

Indeed the constant term of every such product is stable. In the symplectic basis its last coordinate must be divisible by $\hbar$, and the product $P$ attains this order. Sending the selected identically marked products to one another gives an isomorphism over the Laurent field with determinant $\hbar^{(r-1)(2r-1)}$ in these regular bases. The regular product images cannot be carried onto one another by an invertible power series map. All completions of the primitive are quantum monotone in the protected-product definition over the Laurent field. This obstruction concerns regular weak-cusp comparison. Physical S-duality exchanges a weak and a strong coupling.

## Reproduction

From this directory with Python assertions enabled, C++17, NumPy, SciPy and python-flint,

~~~sh
python3 -Bu run.py
python3 -B planes.py
python3 -B counts.py 12
~~~

The [main check](run.py) reads the [eleven-colour table](../so11_window_20261220/data/so11.csv.gz), the [four-plane functional](../sp4_discovery_20261204/certificates/sp4_classical_20261204/README.md) and the shared path and pair rules. It constructs the full rank-five basis, tests the direct contact terms and the transposed coefficient, recomputes the adjacent minors and checks the skew-character and marker reductions. The last two commands check the upper trace counts and evaluate the stable formula through rank twelve. Their cutoff is independent of the all-rank proofs.
