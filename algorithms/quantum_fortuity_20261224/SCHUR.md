# An exact cost in Schur weight for adding colours

[Fixed-charge definition](README.md) · [Hall–Littlewood complex](SQCD.md) · [The residual photon](PHOTON.md) · [Checks](schur/receipt.txt)

## Physical result and inputs

Consider four-dimensional $\mathcal N=2$ superconformal $SO(n)$ SQCD with $m=n-2$ full vector hypermultiplets and $n\ge5$. The flavour group is $USp(2m)$. In the Schur sector the holomorphic weight is $h=E-R$, with energy $E$ and $SU(2)_R$ weight $R$. Odd means fermionic. At an interacting point the lowest odd weight is
$$
 \boxed{h_{\min}^{\rm odd}(SO(n))=\frac n2.}
$$
Consequently **every odd Schur state is quantum fortuitous** for any comparison through larger theories preserving $h$ and fermion parity. At fixed $h$ there is no odd source once the number of colours exceeds $2h$. No choice of maps or division by a coupling can restore a missing source.

There is a sharper statement for the [meson multiples of the residual gaugino](SQCD.md#all-weights-and-products). Let $\nu$ be a partition with at most $m$ rows, padded by zeros, and let $\lambda=2\nu+(1^m)$ be its doubled rows with one box added to each. Write $|\nu|$ for the number of boxes. In $SO(n+s)$ with $s\ge0$ keep the old $USp(2m)$ acting on the original quarks. Then
$$
 \boxed{\min_{\substack{\mathrm{odd\ Schur\ states}\\
                    \mathrm{old\ flavour\ type}\ \lambda}} h
       =|\nu|+\frac{n+s}{2}.}
$$
Even one extra colour forbids every such class at its original weight. The first allowed shift is $s/2$, exactly the weight of the factor $v^s$ in the [Higgs restriction](SQCD.md#extension-with-and-without-the-vacuum). This compares spectra of local states. It does not assume an interface between the two field theories.

The physical inputs are the unitary four-dimensional Schur correspondence, a unique stress tensor and the flavour-current null relations at saturation of the unitarity bounds, and the coupling-independent refined Schur index. We assume the ordinary positive-energy local sector with a unique vacuum. These inputs apply to the interacting SCFT, with the relevant flavour symmetry preserved. The strict free point has additional stress tensors. The argument needs neither exactness of a one-loop gauge cohomology recipe at strong coupling nor a uniform weak-coupling interval in the colour dimension.

## Two consequences of the anomaly coefficients

Temporarily write $M=m+s$ for the number of full flavours. There are $M+2$ colours. Let $F$ be the $2M$-dimensional defining flavour representation. With long roots of squared length two the flavour level $k$ and Virasoro central charge $c$ of the Schur algebra obey
$$
\begin{aligned}
 k&=-\frac{k_{4d}}2=-\frac{M+2}{2},\qquad h^\vee=M+1,\\
 c&=-12c_{4d}
   =-2\binom{M+2}2-M(M+2)
   =-(M+2)(2M+1)=\frac{k\,M(2M+1)}{k+h^\vee}.
\end{aligned}
$$
Each colour supplies one symplectic boson system in $F$, contributing $-1/2$ to the level. The two terms of $-12c_{4d}$ count vectors and hypers. Here $h^\vee$ is the dual Coxeter number.

By [Beem et al., (3.15), (3.23), Table 3 and section 4.3](https://arxiv.org/abs/1312.5344) and [Beem, (3)–(9)](https://arxiv.org/abs/1812.06099), both the singlet and the primitive two-form flavour bounds are saturated.

* The stress tensor is the Sugawara tensor of the flavour currents. A vector killed by the positive current modes, of finite highest weight $\eta$, has weight $C_2(\eta)/(2(k+h^\vee))$. Here $C_2(\eta)=(\eta,\eta+2\rho)$ and $\rho$ is the Weyl vector.
* The symmetric normal product of two currents has zero projection to $\Lambda^2_0 F$, the kernel of symplectic contraction in $\Lambda^2 F$. In the current Gram calculation the vanishing factor is $k+h^\vee-C_2(1,1)/4=M/2-2M/4=0$. Four-dimensional unitarity in this channel gives a null field. A vector of zero norm in an arbitrary nonunitary two-dimensional theory would not suffice.

## Which finite weights can start a current module?

Take the quotient by the current submodule generated at all smaller conformal weights. Its vectors at the weight under consideration are killed by the positive current modes. Both operator identities above hold there, since current modes and their normal products act on the quotient. Take a finite flavour irreducible $V_\eta$ at this weight.

On $F\otimes V_\eta$ let $\Omega$ be the split Casimir $(C_{\rm total}-C_F-C_\eta)/2$. It satisfies a polynomial of degree at most two. To see this, write it as a contraction of a generator on $F$ with the trace-dual generator on $V_\eta$. In its square, the product of the two defining matrices splits into the commutator and anticommutator.

* The commutator pairs with the commutator on the second factor, giving a multiple of $\Omega$ by invariance and simplicity.
* The anticommutator is self-adjoint for the symplectic form, hence belongs to $\Lambda^2F=\mathbf1\oplus\Lambda^2_0F$ after identification with a two-tensor. Its scalar part gives a multiple of the identity. The remaining part is zero by the zero mode of the null field. There is just one such channel in the symmetric square of the adjoint. Pairing one index from each of two symmetric two-tensors with the flavour form gives its unique primitive antisymmetric contraction. Positive modes on the right annihilate the vector. The zero-mode product is exactly the symmetrized product of finite generators in this channel.

In row lengths the Casimir is
$$
 C_2(\eta)=\tfrac12
 \sum_{\substack{1\le i\le M\\\mathrm{rows}}}\eta_i(\eta_i+2M+2-2i).
$$
Tensoring by $F$ adds or removes one box in every permitted row, once each. This follows by multiplying the Weyl alternant by the orbit of the defining weight. A step hitting a chamber wall gives zero. On these summands the eigenvalues of $2\Omega$ are respectively
$$
 \eta_i+1-i,\qquad -(\eta_i+2M+1-i).
$$
They are all distinct. If the nonempty diagram has fewer than $M$ rows, one can add in the first row or a new row and remove in the last row. If it has $M$ unequal rows, there are again at least three choices. Only the empty diagram and full rectangles remain. For row length $p$,
$$
 \eta=(p^M),\qquad
 h_p=\frac{C_2(p^M)}M=\frac{p(M+p+1)}2 .
$$
This is a necessary condition. No claim that all rectangles occur is needed.

Induction on weight now spans the Schur space by negative current modes on lifts of these finite tops. Indeed one can commute positive modes to the right, where they land at lower weights, and include zero modes in the finite representations. This argument does not assume a semisimple category of affine modules. The empty top has weight zero and gives only the even vacuum. Every current is even. In particular, **below $(M+2)/2$ the whole Schur space is generated by the flavour currents acting on the vacuum**.

## The exact lower bound with the old flavour group

Use the flavour Cartan element whose eigenvalues on the first $m$ positive basis directions are one, on their partners minus one and on the extra $2s$ directions zero. Its largest eigenvalue on the top rectangle is $mp$, by dominance. On any current it is at most two, since the adjoint is $\operatorname{Sym}^2F$. A mode of number $-j$, $j\ge1$, costs weight $j$. For an old flavour highest vector with $|\lambda|$ boxes and odd parity the vacuum is excluded, so
$$
 |\lambda|\le mp+2(h-h_p),\qquad
 2h\ge|\lambda|+p(s+p+1)\ge|\lambda|+s+2 .
$$
This includes arbitrary current descendants, contracted flavour indices and all choices of the extra flavour components. For the stated diagrams $|\lambda|=2|\nu|+m$. The same reasoning without the Cartan test gives $h\ge (M+2)/2$ for any fermion.

## A signed coefficient that attains the bound

At $M=m$ the refined Schur index has the exact coefficient
$$
 \left[q^{|\nu|+n/2}\chi_{2\nu+(1^m)}\right]\mathcal I_{\rm Schur}=-2 .
$$
Brackets select the character multiplicity at a power of the Schur fugacity $q$. This is a **signed multiplicity**. It requires at least two fermionic copies at every point with the same index, allowing additional opposite-parity pairs.

Use [Gadde et al., (4.13)–(4.14)](https://arxiv.org/abs/1110.3740). The one-letter functions of a half hyper and a vector are $\sqrt q/(1-q)$ and $-2q/(1-q)$ in their respective representations. Write $a=|\lambda|$. At $2h=a+2$ at least $a$ quarks are needed. There are exactly three possibilities.

1. **One gaugino and $a$ quarks.** Two possible gauginos give the two minus signs. In either case all flavour boxes must survive. Colour pairings with no volume tensor give at most two odd rows, from the two exceptional quarks contracted into the gaugino. A volume tensor using fewer than both gaugino slots needs at least $m+1$ antisymmetrized quarks and cannot retain all boxes in $USp(2m)$. With both slots used the operator is the [volume contraction with $m$ quarks](SQCD.md#charges-and-the-operator), times mesons. Products of symmetric mesons give the even-row diagrams once each. The exterior $m$-tensor adds a vertical strip of length $m$, giving exactly $2\nu+(1^m)$ with multiplicity one. The maximal isotropic frame in the Hall–Littlewood calculation proves nonvanishing for each gaugino.
2. **One derivative and $a$ quarks.** Ordinary colour pairings leave just one exceptional pair, giving at most two odd rows. A volume tensor would require at least $m+1$ identical undifferentiated slots antisymmetrized in flavour. This also loses boxes.
3. **$a+2$ undifferentiated quarks.** The meson diagrams have even rows. A single symplectic trace removes two boxes and can change at most two row parities. Equivalently the symplectic tensor theorem realizes the smaller representation by one pairing and projection on the remaining $a$ slots. A volume tensor uses $\Lambda^{m+2}F$, isomorphic to $\Lambda^{m-2}F$ in $2m$ dimensions, losing at least four boxes. Two volume tensors always reduce to pairings.

Since $m\ge3$, only the first case contributes. At $M=m+s$ use $\nu$ padded by $s$ further zeros in this same coefficient formula. The highest vector restricts to a highest vector for the old subgroup with the required weight. This proves sharpness for every $s$. The first dimensions follow from $\dim\Lambda^m_0 F=\binom{2m}{m}-\binom{2m}{m-2}$.

| $SO(n)$ | $h$ | Dimension of $\Lambda^m_0 F$ | Required fermionic components in the Schur sector, at least |
|---|---:|---:|---:|
| $SO(5)$ | $5/2$ | 14 | 28 |
| $SO(6)$ | 3 | 42 | 84 |
| $SO(7)$ | $7/2$ | 132 | 264 |
| $SO(8)$ | 4 | 429 | 858 |
| $SO(9)$ | $9/2$ | 1,430 | 2,860 |

The [Hall–Littlewood index](SQCD.md#what-the-physical-index-guarantees) keeps only one of the two gaugino chiralities. At the free end the three cases above exhaust the actual Schur letters in these representations, so at sufficiently weak nonzero coupling the multiplicities are exactly two under the finite spectral continuity assumption of that calculation.

## No loss among the meson multiples

At $s=0$ equality for a fermion at $2h=a+2$ forces $p=1$ and every negative current mode to have number $-1$. Before relations, the maximal-box component at additional weight $d$ is obtained from
$$
 \operatorname{Sym}^{d}(\operatorname{Sym}^2 F)\otimes\Lambda^m_0 F
$$
by keeping $a=m+2d$ boxes. Commuting two modes gives a single current and loses boxes. The same strip calculation gives one copy per partition of $d$ with at most $m$ rows per independent odd top.

No relation can first occur in these maximal-box components. Work in the direct sum of the induced affine modules of the independent odd tops. Choose a first such relation at positive grade $d$. A positive mode can lower the box number by at most two, by tensoring with the adjoint. A mode of number greater than one would exceed the maximal box number in its target. A mode of number one would give a relation at maximal box number one grade lower. Hence the relation itself is an affine primary in the induced module. There Sugawara weight applies before taking any quotient. At $a>m$ boxes,
$$
 \frac{C_2(\eta)}{m}\ge\frac a2+\frac am>\frac a2+1 .
$$
Indeed $\sum_{\substack{i=1,\ldots,m\\\mathrm{rows}}}\eta_i^2\ge a$ and the decreasing row lengths have weighted mean of $m+1-i$ at least $(m+1)/2$. This excludes the relation. Thus the odd multiplicity at every displayed $\nu$ equals the odd multiplicity of the first multiplet at that same coupling.

## Scope and replay

The exclusion uses the physical current relations and the index supplies existence. No strong-coupling identification of a specified weak-coupling vector follows. In particular the argument is independent of a rank map preserving all operator product coefficients. The double pole of two flavour currents already changes with the number of colours.

From this directory run [`python3 -B schur/verify.py`](schur/verify.py) with Python 3.13 and python-flint. The [Casimir calculation](schur/current.py) checks the tensor products through 14 boxes for flavour ranks three through nine and acts directly with the defining matrices on exterior highest vectors. The [signed Weyl integrals](schur/weyl.py) separately extract the pure, differentiated and vector terms for 35 diagrams in $SO(5)$ through $SO(9)$, including the restrictions from each of the next two colour dimensions. The triples are $(0,0,-2)$ at the original colour dimension and $(0,0,0)$ at both larger dimensions. [Fixed files](schur/inputs.sha256) · [Execution record](schur/receipt.txt).
