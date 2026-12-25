# A product in SO(n) becomes a generator in O(n)

[Quantum fortuity](../README.md) · [Schur decomposition](../tower/PROOF.md) · [Four-dimensional spins](SPIN.md) · [Exact checks](CHECKS.md)

Take four-dimensional $\mathcal N=2$ superconformal orthogonal SQCD with $m=n-2$ vector hypermultiplets, $n\ge5$. Keep the [interacting Schur inputs](../tower/PROOF.md#physical-inputs). Gauge the order-two colour reflection of $SO(n)$ by the ordinary anomaly-free $O(n)$ prescription. We assume the reflection preserves the Schur supercharges and their protected indices. Only local operators are considered. On their linking three-sphere a flat finite bundle is trivial, so one takes invariants. The matter is in full vector hypermultiplets and the two Weyl gauginos are in the real adjoint. No extra local sector of a defect is included.

Write $h=E-R$ for Schur weight, with energy $E$ and $SU(2)_R$ weight $R$. The abelian charge is $r=j_2-j_1$ for the two spins. Let $B_+$ be the highest flavour component of the first $SO(n)$ fermion at $h=n/2$, $r=1/2$. Write $\partial$ for the holomorphic translation in the chiral algebra. With normal ordering understood,
$$
 B_+ B_+=0,\qquad (\partial B_+) B_+\ne0,\qquad
 (E,R,j_1,j_2,r)=\left(2n,n-1,\frac12,\frac32,1\right).
$$
The second state is quantum fortuitous in **both** families. At the next colour the least possible weight for $r=1$ is $n+2$, one above its weight. In $SO(n)$ it is an explicit product with a derivative. In $O(n)$ all local Schur operators of smaller positive weight are neutral, so it is a generator even after products and holomorphic translations are removed. The same distinction holds at charge $-1$. It does not require an operator map preserving the full operator product.

For $O(5)$ these are two copies of the $84$ of $USp(6)$, or **168 charged generator components**. There are another 84 neutral components under the [marked current comparison](../tower/README.md#which-comparison-fixes-the-neutral-answer). Their spins are determined [separately](SPIN.md#the-neutral-top). A generator here means a class outside normal products of positive weights and derivatives in the Schur algebra. A four-dimensional superconformal primary uses a different test.

## Why the sign is fixed

Let $F$ be the defining flavour space of $USp(2m)$. At weight $n/2$ in the primitive exterior representation $\Lambda^m_0 F$ the [signed Schur coefficient](../SCHUR.md#a-signed-coefficient-that-attains-the-bound) is $-2$. The entire coefficient uses one volume tensor, $m$ quarks and one gaugino of either chirality. Inserting a reflection reverses the volume and changes the signed coefficient to $+2$. Ordinary colour pairings cannot contribute to this representation at this weight. The [two-copy theorem](../tower/PROOF.md#a-simultaneous-kernel-is-impossible) excludes cancellations at this first weight. Both fields $B_\pm$ therefore have negative orientation parity at the interacting point. The currents are even.

For row length $p$ let $L_{-n/2}(p\omega_m)$ denote the simple module of the affine flavour algebra with finite highest weight the rectangle $(p^m)$. Its top starts at $h_p=p(n+p-1)/2$. The two chirality choices give the multiplicity space $\operatorname{Sym}^p\mathbb C^2$, with $r$ ranging in unit steps from $-p/2$ to $p/2$. Every top is a polarized product of $p$ fields $B$, followed for its descendants by flavour current modes. Thus **orientation parity equals statistics on the entire Schur sector**. In particular
$$
 \chi[\mathcal T_{O(n)}]=
 \bigoplus_{\substack{p\ge0\\p\ \mathrm{even}}}
 L_{-n/2}(p\omega_m)\otimes\operatorname{Sym}^p\mathbb C^2 .
$$
Here $\chi$ denotes the space of Schur operators. The gauged algebra has only bosons. There is no cancellation in its Macdonald index, or in the negative of the difference between the connected and gauged indices. This also fixes the multiplicity in each sector of the connected theory at fixed $h,R+r$ and flavour, separated by statistics.

For either family the minimum at any allowed nonzero charge and its increment under adding $s$ colours and $s$ flavours are
$$
 h_{\min}(n,r)=|r|(n+2|r|-1),\qquad
 h_{\min}(n+s,r)-h_{\min}(n,r)=s|r|.
$$
The allowed charges are half-integral for $SO(n)$ and integral for $O(n)$. At every fixed weight all sufficiently large theories have only the vacuum current module. The image of the stable marked current expressions is exactly that module. A comparison preserving just $h,r$ gives the same conclusion for charged states, with no implication about arbitrary mixing of neutral copies.

## Which operators generate the gauged theory?

For one polarization $x$ of the chirality doublet use the highest component $B(x)$ and the [leading coefficient](../tower/OPE.md#the-fermion-contraction)
$$
 v_p(x)=
 \left(\prod_{\substack{j=p-1,\ldots,0\\\mathrm{descending\ orders}}}
                  \frac{\partial^j B(x)}{j!}\right)|0\rangle .
$$
Here $|0\rangle$ is the vacuum. Equal-polarization fields have regular products and zero constant product. Their Taylor coefficients generate an exterior algebra up to possible relations. The [nonzero pairings](../tower/OPE.md) ensure these displayed states survive. In $v_2(x,z)v_p(x,0)$ each of the two added derivatives must have order at least $p$, and they must have distinct orders. At the first allowed power the two choices give
$$
 [z^{2p}]\,v_2(x,z)v_p(x,0)
 =((p+1)-p)\,v_{p+2}(x,0)
 =v_{p+2}(x,0).
$$
Brackets select a coefficient. This is a normal product using the divided derivative of order $2p$ on the first field. Polarizing $x$, taking the full finite flavour representation and acting with negative flavour modes generates all even summands. For example the first charged pairing inherited from the parent has $K_2/K_1^2=(n+1)(n+2)/6$ with the [original two-point coefficients](../tower/OPE.md). The single $B$ used in this ratio is measurable in the parent.

Below $h_2=n+1$ the gauged algebra consists entirely of currents and their descendants. All products and translations from there stay in the vacuum current module. The three new top copies have zero intersection with that module. Every later top is generated by the displayed identity. Negative currents of mode $-j$ are normal left multiplication by the divided derivative of order $j-1$ of a current. Consequently the complete minimal list of strong generators, counting irreducible flavour multiplets, is

| Gauge group | Flavour currents at $h=1$ | Extra multiplets | Charges of the extra multiplets |
|---|---|---|---|
| $SO(n)$ | one adjoint | two copies of $(1^m)$ at $n/2$ | $-1/2,1/2$ |
| $O(n)$ | one adjoint | three copies of $(2^m)$ at $n+1$ | $-1,0,1$ |

On the [Higgs patch](../PHOTON.md) the quarks select a remaining two-plane. The reflection negates its abelian gaugino. The undifferentiated square vanishes there by statistics. Using the next derivative allows the same fermion to occur twice. Both orientations give the same sign for the pair. The exact conformal-point argument uses the nonzero Schur two-point coefficient, without extrapolating a Higgs-patch expectation value to the origin.
