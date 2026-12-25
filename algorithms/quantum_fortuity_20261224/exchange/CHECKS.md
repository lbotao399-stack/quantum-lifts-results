# Reproducing the pairing and vacuum tests

[Result](README.md) · [Scalar backgrounds](VACUUM.md) · [Short multiplets](MULTIPLETS.md) · [Verifier](verify.py) · [Manifest](inputs.sha256) · [Execution record](receipt.txt)

Use Python 3.13 and python-flint with assertions enabled. From the quantum fortuity directory run

~~~sh
python3 -B exchange/verify.py
~~~

The [same spin and colour spaces](../traces18.py) and [same matrices](../ordered18.py) enter both rank tests. The [previous census](../CENSUS.md) supplies the complete list of 21 partners, the rank twelve on changing the extension test and the [one surviving product relation](../MATCHING.md#the-denominator-and-the-extra-product). The new calculation tests the first preimages, descendant quotients and two coefficient functionals. All row operations are exact over the rationals. Word inputs include the trace identities when counting homogeneous solution dimensions.

## Translations

Let $p$ count each dotted sign at weight zero. Use grade $Y+p$ for letter number $Y$. At grade eight and $p=2$ each parent with two plus dots and one minus dot has six letters but only three scalar slots. Therefore it consists precisely of three scalars and three first ghost jets. Every such parent is universally tree closed, so the same list after evaluation covers finite translations. Its minus derivative projected to spin zero spans the singlet translations by rotation covariance. The degree-seven parent list at $p=1$ instead needs the full finite kernel. The [translation routine](../primary18.py) solves that kernel before differentiating.

The four translation ranks below are in the indicated target after removing tree boundaries or also the first images. The $120$ row occurs six times. The next two ranks keep the universal first-correction matrix but allow identities just on the indicated output. All partner ranks in this table are computed **after** adding the translations.

| Sign and phase | Four tree | Four first | Universal tree | Universal first | Last only | Middle only | Five colours | Six colours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $-000$ | 3 | 0 | 3 | 3 | 2 | 0 | 0 | 3 |
| $-111$ | 9 | 0 | 12 | 6 | 5 | 0 | 5 | 5 |
| $-120$ | 3 | 0 | 5 | 4 | 2 | 0 | 2 | 2 |
| $+111$ | 1 | 0 | 1 | 0 | 1 | 0 | 1 | 1 |

At $N=5,6$ use the actual $D_1(N)u$ in the earlier equation. Two- and three-trace terms in a single target have different colour dependence. The [colour calculation](../COLOUR18.md#a-proof-at-all-larger-dimensions) makes the first image constant in the weighted basis modulo splits. A translation respects trace number so its span is constant in those bases as well. For $N\ge7$ the required target rows have no identities. The translated ranks on these sources therefore remain 21 at all larger ranks.

## Products and kernels

The [rank test](quotient.py) computes the universal and finite tree kernels of the middle input. On each kernel map by $D_1$ and quotient by the last-row split image and identities. For the classical products use [all binary choices](../products18.py) of slot and derivative counts with correction depth zero, retaining the full kernel in either factor before multiplication. The independent translation checks use both the images of first-row translated sources and arbitrary translated targets. The test verifies inclusion of the universal images and the replacement of the latter target space by the former together with products.

In phase $111$, use all 1,516 negative and 1,387 positive middle input coordinates. After adding the 139 and 132 independent identities as allowed zero directions in the input, the finite tree kernels in word coordinates have dimensions 656 and 637. In each sign the graph of the vacuum reading has the same rank as the projected first map. This tests the whole affine solution space. For fixed literal sources the [separate solve](vacuum.py) checks every homogeneous correction through order one in universal words and through order two at finite rank.

## Reading the coefficient files

Each line of [alternating.txt](alternating.txt) or [symmetric.txt](symmetric.txt) gives a rational coefficient and a product of traces separated by spaces. In each trace a suffix of $p$ pluses and $m$ minuses denotes the jet divided by $p!m!$. A differentiated ghost is written with the letter L. Apply [the original phases](../CUBIC.md#the-operator) and the following three commuting projections to the entire column.

1. Average over all six permutations of the flavours and corresponding duals, with the sign of the permutation for the alternating column.
2. Project to $(1+\mathsf C)/2$ for the alternating column or $(1-\mathsf C)/2$ for the symmetric column. Use the [graded trace reversal](../CENSUS.md#trace-identities-and-spin).
3. Project to dotted spin zero. At weight zero use $1-J_-J_+/2$ on the first correction and include $1-J_-J_+/6$ on the second, with dotted rotation generators $J_\pm$.

This gives explicit $v$ from 35 and 104 terms respectively. In universal words the split $D_0v$ has 1,008 and 2,418 nonzero coefficients. Its projection is a finite identity. For each column the verifier also solves for the next correction $v_2$ and expands the result in actual words. It checks
$$
 D_1v+D_0v_2=z,\qquad D_1v_2=0
$$
before **any** trace identities. For the separate incoming test [incident.py](incident.py) checks all eight sign and phase representatives using the complete direct output subspace.
