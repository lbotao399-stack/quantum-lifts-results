# How the residual photon generates the Schur sector

[Quantum fortuity](../README.md) · [Proof](PROOF.md) · [Two-point coefficients](OPE.md) · [Finite checks](CHECKS.md) · [Four-dimensional spins and orientation gauging](../orient/README.md)

Consider the interacting four-dimensional $\mathcal N=2$ superconformal $SO(n)$ theory with $m=n-2$ full vector hypermultiplets, $n\ge5$. Use Schur weight $h=E-R$ for radial energy $E$ and $SU(2)_R$ weight $R$. The abelian $R$ charge is $r=j_2-j_1$ in terms of the two spins. Under the [Schur correspondence and current identities](PROOF.md#physical-inputs), the minimum weight at **any** fixed $r$ is

$$
\boxed{h_{\min}(n,r)=|r|\big(n+2|r|-1\big),\qquad 2r\in\mathbb Z.}
$$

For $r=0$ this includes the vacuum. For every $r\ne0$, adding $s$ colours and $s$ flavours increases the minimum by $s|r|$. Thus **all states of nonzero $r$, including bosons, are quantum fortuitous** for any comparison preserving $h,r$ in this family. At fixed weight no source of this charge exists in sufficiently many colours.

## Why the cost has two terms

Let $B_+$ and $B_-$ denote the two odd multiplets at $r=1/2,-1/2$, represented at the free end by the [volume contraction](../PHOTON.md) with one gaugino and $m$ quarks. The quarks fix an orientation for the plane of the unbroken photon. A loop of Higgs vacua can reverse the photon and the quark volume simultaneously. At the conformal point one insertion costs $1+m/2=n/2$.

Take $p$ copies of the same highest flavour component of $B_+$ in the Schur operator product. Write $\partial$ for the holomorphic translation. The vacuum $|0\rangle$ obeys the following expansion

$$
\begin{aligned}
 B_+(z_1)\cdots B_+(z_p)|0\rangle
 &=\prod_{1\le i<j\le p}(z_i-z_j)
 \bigg(\left(\prod_{\substack{j=p-1,\ldots,0\\\text{descending derivative orders}}}\frac{\partial^j B_+}{j!}\right)|0\rangle
       +\text{higher total degree}\bigg),\\
 h_p&=\frac{pn}{2}+\binom p2,\qquad r=\frac p2 .
\end{aligned}
$$

The formula uses the derivatives of orders $p-1$ down to zero, once each, also for $p=1$. Products at coincident points are normally ordered. Each pair requires one zero by Fermi statistics and regularity of this operator product. The [current Ward calculation](OPE.md) proves that there are exactly this many zeros. It fixes the leading two-point coefficient $K_p$ against the opposite chirality and dual flavour, in terms of the original coefficient $K_1$,

$$
 \frac{K_p}{K_1^p}
 =p!\left(\frac{2}{n!}\right)^p
   \prod_{j=0}^{p-1}\frac{(n+2j)!}{(2+2j)!}.
$$

In particular $B_+ B_+=0$ while $(\partial B_+) B_+$ is a nonzero **boson** of weight $n+1$ with two-point ratio $(n+1)(n+2)/6$. This state is a product in the finite theory. It still cannot extend to one extra colour at its weight and charge. This is a direct distinction between being a generator and being fortuitous.

## The full space

Let $L_k(p\omega_m)$ be the simple affine $\mathfrak{sp}_{2m}$ module with finite top of highest weight $p\omega_m$, the rectangle with $m$ rows of length $p$. The flavour level is $k=-n/2$. The two-dimensional space of chiralities carries the defining action of $SL(2,\mathbb C)$, with weights $r=1/2,-1/2$. The [current argument](PROOF.md) gives the entire Schur space as

$$
 \boxed{\displaystyle
 \chi[\mathcal T]=
 \bigoplus_{\substack{p\ge0\\\text{rectangles}}}
   L_{-n/2}(p\omega_m)\otimes\operatorname{Sym}^p\mathbb C^2 .}
$$

Here $\chi[\mathcal T]$ denotes the Schur algebra of this theory. The $p$-th top starts at $h_p$, has statistics $(-1)^p$ and contains one copy for each $r=-p/2,-p/2+1,\ldots,p/2$. The remaining states in each summand come from negative modes of the flavour currents. These are statements about the physical Schur sector under the specified inputs. The proof does not assume a prior splitting into simple affine modules, exactness of a perturbative gauge complex, or the absence of cancelling pairs in an index.

| Theory | First fermions, $p=1$ | First new bosons, $p=2$ | $K_2/K_1^2$ |
|---|---:|---:|---:|
| $SO(5)$ | $2\cdot14$ at $5/2$ | $3\cdot84$ at $6$ | $7$ |
| $SO(6)$ | $2\cdot42$ at $3$ | $3\cdot594$ at $7$ | $28/3$ |
| $SO(7)$ | $2\cdot132$ at $7/2$ | $3\cdot4719$ at $8$ | $12$ |

The table counts affine primaries. At $p=2$ the charges are $1,0,-1$. The $SO(5)$ and $SO(6)$ [independent index calculation](CHECKS.md) gives ten signed copies of the doubled rectangle. Seven come from the vacuum current module. The potential contribution of the lower fermion module at $SO(6)$ is null.

## Which comparison fixes the neutral answer?

The Schur algebra has a [chirality $SL(2,\mathbb C)$ action](PROOF.md#the-chirality-action) fixing its currents. Only its Cartan charge $r$ is needed for the charged theorem. No extra four-dimensional flavour symmetry is assumed.

* With the comparison by fixed expressions in the old flavour currents, the extending sector is $L_{-n/2}(0)$. Every $p>0$ summand belongs to the quotient, including the neutral member at $p=2$.
* The same conclusion holds for any comparison intertwining the chirality action and supplying the old current expressions. At sufficiently high rank the entire fixed-weight source is a chirality singlet.
* Preserving only $h,r$ cannot enforce this neutral statement. The seven vacuum copies and the neutral eighth copy of the doubled rectangle at $SO(5)$ have the same $h,r$ and flavour. A map allowed to mix arbitrary copies is a different comparison.

Here is an explicit construction for the first choice. On the old flavour indices take all products of negative current modes on the vacuum, in a fixed order, at the specified weight. Their brackets involve no central term. In the larger theory, at a sufficiently large level in absolute value, these words are independent in the ordered enveloping-algebra basis. Indeed their two-point form is polynomial in the level. A pairing of lengths $i,j$ has degree at most $\min(i,j)$. At equal length the top degree pairs equal mode numbers using the nondegenerate flavour form and all permutations. These symmetric-power forms are nondegenerate. The determinant therefore has nonzero leading coefficient, since a permutation mixing lengths cannot reach that degree. Restriction of the old words is well-defined on this stable space and evaluates every such word at the smaller rank, with all its null states. At sufficiently many colours all fixed-weight states are current descendants. To include all extra flavour labels, first project onto the old word subspace using its nondegenerate two-point form. This fixes the old words and gives the same image. These are graded linear comparisons. The double pole of the currents changes with rank, ruling out an identification preserving the full operator product.

## Holding the old flavour representation fixed

Fix $p=2|r|$, and let $\nu$ be a partition with at most $m$ rows. Write $|\nu|$ for its number of boxes. In $SO(n+s)$ keep the old $USp(2m)$ acting on the original flavours. For the old representation of row lengths $\lambda=2\nu+(p^m)$,

$$
 \min_{\substack{\text{Schur states with charge }r\\
                  \text{old flavour type }\lambda}} h
   =\frac{p(n+s+p-1)}2+|\nu| .
$$

Indeed any contributing top of row length $u$ has $u\ge p$. Its largest old Cartan weight, adding the first $m$ positive flavour charges, is $mu$. A current of mode number $-j$ adds at most two at cost $j\ge1$. This gives
$$
 2h\ge |\lambda|+u(s+u+1)\ge |\lambda|+p(s+p+1).
$$

For equality pad $\nu$ by $s$ zeros. Write $M=m+s$ and act on the larger $p$-th top with $|\nu|$ mode-minus-one currents, using all $Mp+2|\nu|$ boxes. The maximal-box part of the free induced module has precisely the diagrams $2\nu+(p^M)$, once each per top. Indeed on the positive half the rectangle is the determinant to power $p$ and the symmetric algebra of symmetric matrices contains each even-row diagram once. The highest vectors use the leading minors. The commutator of two such modes loses boxes.

No first relation at maximal box number is possible at positive grade $d$. Positive modes of number at least two land above the box bound. A positive mode of number one could give only an earlier maximal-box relation. The first relation would therefore be an affine primary in the induced module. With $a=Mp+2d$ boxes, the [Casimir formula](../SCHUR.md#which-finite-weights-can-start-a-current-module) gives
$$
 \frac{C_2(\eta)}{M}\ \ge\ \frac{a^2}{2M^2}+\frac{(M+1)a}{2M}
 =\frac{p(M+p+1)}2+d+\frac{(2p+1)d}{M}+\frac{2d^2}{M^2}.
$$
The inequality uses the square-mean bound and the decreasing order of the rows. This exceeds the actual weight of the putative primary. The highest vector thus survives and restricts to the specified old flavour type. For $p=1$ this recovers the [one-photon cost](../SCHUR.md#the-exact-lower-bound-with-the-old-flavour-group).

Run `python3 -B verify.py` here with Python 3.13 and python-flint. See the [execution record](receipt.txt) and [scope of the checks](CHECKS.md).
