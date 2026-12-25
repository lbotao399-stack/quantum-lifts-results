# Reproduce the baryon-current tests

[Physical result](README.md) · [Hypotheses](CURRENTS.md#physical-inputs) · [Verifier](verify.py) · [Fixed inputs](inputs.sha256) · [Replay](receipt.txt)

Use Python 3.13 with python-flint 0.9.0 and assertions enabled. From the root of the repository run

~~~sh
python3 -B algorithms/quantum_fortuity_20261224/baryons/verify.py
~~~

The directory is self-contained. The verifier checks the SHA-256 digests of all Markdown and Python files here. The receipt records the digest of the manifest and the integer and rational outputs. The proofs for unbounded ranks and derivative orders are analytic. The finite checks do not establish the physical hypotheses.

## Separate calculations

1. [integral.py](integral.py) expands the half-hyper factors by ordinary horizontal strips. It multiplies by every root and zero weight of the surviving vector letter, folds the colour Weyl numerator and includes all determinant shifts at the final comparison. It compares the answer to the [jet presentation](JETS.md) at unit flavour weights and at two distinct lists of integer weights used together for the old blocks. A second pair of alternants projects each old block onto determinant powers before the colour integral. The full matter degree and derivative cutoffs for both dimensions are recorded in the receipt.
2. [modes.py](modes.py) computes kernels of the current on the two baryon series at equal powers one through five, through derivative eight. A separate expansion of the polynomial logarithm checks every mode on each witness through order 18. The proof for the entire polynomial algebra uses the [localization argument](README.md#a-physical-criterion-for-the-whole-sector).
3. [primary.py](primary.py) compares finite-separation derivatives of the four-point function to radial norms on the primary and checks independence of translations and the current ranks. It covers 12 colour dimensions and 24 positive derivative orders.
4. [projection.py](projection.py) compares the two [triangular minors](PROJECTION.md) to direct lowering of derivative placements and a separate Taylor recursion for the current Ward functions. Every single-mode placement is also tested in all 80 cases.
5. [gram.py](gram.py) computes the [orthogonal projection](GRAM.md) by sums over closed colour cycles and independently checks 23 current matrices by commuting affine modes. Through order ten at three through six colours it computes all 220 projected current words and checks their primary and translated components.
6. [poles.py](poles.py) tests the [oriented denominator](AFFINE.md#removing-the-abelian-current-from-the-pole-calculation) in correlators evaluated by colour and flavour determinants. It uses balanced flavour sets with a fixed seed and exact rational positions. A literal independent sum over Wick contractions checks all four-insertion cases at three colours. The 784 polarization constraints include cases with up to eight insertions.
7. [gauging.py](gauging.py) computes the [finite gauging](GAUGING.md) invariants by all monomial splits and explicit translation ranks. It also regroups unprojected colour contractions at separate positions in three clusters and tests the coefficient with every allowed allocation of signs. The finite-group generation and exchange tests include orders two through eight and rectangles up to width 36.

## First comparisons

At equal total degrees $N,N$ in the two old blocks and one derivative, before any flavour projection, the independent colour integrals give

| Old block size $N$ | At $N$ colours | At $N+1$ colours | Excess |
|---:|---:|---:|---:|
| 3 | 406 | 405 | 1 |
| 4 | 13057 | 13056 | 1 |
| 5 | 511876 | 511875 | 1 |

The excess lies in the determinant flavour in every case. With three colours the determinant multiplicities from order zero through eight are $1,2,4,6,8,10,13,15,18$. The corresponding polynomial meson counts are $1,1,2,3,4,5,7,8,10$. Their difference is $k$ at order $k$.

The [affine argument](AFFINE.md) uses the low-weight current identities. The [index and jet proof](JETS.md) needs only the [absence of sign cancellations](CURRENTS.md#lowering-by-either-baryon) and does not use the full decomposition. The current and baryon-sector Ward computations are independent of a general free-field identification of all Schur operators.
