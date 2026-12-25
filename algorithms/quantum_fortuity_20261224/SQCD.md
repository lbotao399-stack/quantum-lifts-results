# A residual photon in conformal orthogonal SQCD

[Extension in rank](RANK.md) · [Physical Schur weight at every colour](SCHUR.md) · [A loop on the Higgs branch](PHOTON.md) · [Other theories](GAUGING.md) · [Signed integral](so_hl.py) · [Meson relations](mesons.py) · [Checks](receipt.txt)

In four-dimensional $\mathcal N=2$ superconformal $SO(n)$ gauge theory with $m=n-2$ full vector hypermultiplets and $n\ge5$, the **entire odd Hall–Littlewood cohomology** of the first interacting differential is generated over the mesons by one flavour multiplet. Under graded restriction from larger theories the image consists of the even sector alone. Allowing a Higgs background of strength $v$ brings back the odd sector with exactly one factor of $v$ per extra colour. This example does not descend from a finite projection of $\mathcal N=4$.

## Charges and the operator

Use [Argyres, Plesser and Shapere, (2.2), (2.4), (2.6) and (2.7)](https://arxiv.org/abs/hep-th/9608129). The scalar quarks form a matrix $Q$ with $n$ rows in the defining colour space $V$ and $2m$ columns for the symplectic flavour space $F$. The colour pairing is the defining symmetric form and the flavour pairing is $J$. Write $t$ on a matrix for transpose. The gauge moment map $\mu$ and meson $M$ are
$$
 \mu=QJQ^t,\qquad M=Q^tQ,\qquad MJM=Q^t\mu Q.
$$
Here $Q$ denotes quarks, not the Yang–Mills differential. In [Gadde, Rastelli, Razamat and Yan, (4.6)–(4.8)](https://arxiv.org/abs/1110.3740) the Hall–Littlewood weight $w$ is the exponent of $\tau$. In terms of energy $E$, spins $j_1,j_2$, $SU(2)_R$ weight $R$ and abelian charge $r$, the letters satisfy
$$
 j_1=0,\quad j_2=r,\quad E=2R+r,\quad w=2(E-R).
$$
The only letters are $Q$ of weight one and the adjoint gaugino $\bar\lambda^1_{\dot+}$ of weight two. The supercharge sends the gaugino to the auxiliary field, hence to a common nonzero coupling times $\mu$, and kills the quarks. See [Beem et al., (3.63) and the Hall–Littlewood truncation in §3.4.1](https://arxiv.org/abs/1312.5344), using the dotted variation of (3.63). The common factor leaves kernels and images unchanged at nonzero coupling. No field normalization is changed here.

Consequently the polynomial complex before taking gauge invariants is the Koszul complex
$$
 K=P\otimes\Lambda^\bullet(\Lambda^2 V),\qquad P=\mathbb C[Q].
$$
Its differential substitutes $\mu$ for one gaugino with the exterior sign. Write $H_i$ for its homology at gaugino number $i$ and take $SO(n)$ invariants, an exact operation on each weight. In the middle exterior power $\Lambda^m F$, the subscript $0$ denotes the kernel of symplectic contraction. With $\epsilon$ the colour volume tensor, the generator is
$$
 B=\left[\epsilon\,\bar\lambda^1_{\dot+}\,Q^m\right]_{\Lambda^m_0 F},
 \qquad (E,R,j_1,j_2,r)=(m+3/2,(m+1)/2,0,1/2,1/2).
$$
The notation contracts the two antisymmetric colour slots of the gaugino and the $m$ quark slots with the volume tensor. For a primitive middle flavour form the exterior product with the symplectic form is zero, by the symplectic exterior algebra decomposition. Substituting $\mu$ in this contraction gives precisely that exterior product pulled back by $Q$. This proves closure. Set $Q$ to the first $m$ basis vectors in one isotropic half of $F$, with the last two colour rows zero. The matching component of $B$ is a nonzero multiple of the gaugino on the last two colours. All boundaries have coefficients in $(\mu)$ and vanish there. The unbroken gauge group is $SO(2)$. The quarks select the oriented two-plane on which this abelian gaugino lives.

The corresponding primary uses the vector scalar in place of the gaugino. The even-colour multiplets and this residual $U(1)$ interpretation were identified by [Kang, Lawrie, Lee, Sacchi and Song, §§III A–B](https://doi.org/10.1103/PhysRevD.106.106021) ([preprint](https://arxiv.org/abs/2207.05764)). In particular their $42$ and $429'$ are the $n=6,8$ cases. Below we determine the module, its rank restriction and the power of the background, including odd $n$.

## Why the smooth vacuum detects every odd class

Let $I=(\mu)\subset P$. The rows of $Q$ span an isotropic subspace. The incidence variety of a Lagrangian $m$-plane containing all the rows, together with $n$ arbitrary rows in it, is irreducible. It maps onto the zero set, with a unique plane at rank $m$. Its dimension is $nm+m(m+1)/2$. The codimension $c$ in the space of $2nm$ entries is therefore
$$
 c=nm-m(m+1)/2=\binom n2-1 .
$$

We need the equations as an ideal, including possible nilpotents. In polynomial degree $d$, let $\lambda$ range over partitions of $d$ with at most $m$ rows. Denote the Schur functor by $S_\lambda$ and the irreducible $USp(2m)$ representation of row lengths $\lambda$ by $V_\lambda$. As a colour and flavour representation one has
$$
 (P/I)_d=\bigoplus_{\substack{|\lambda|=d,\ \ell(\lambda)\le m\\\text{partitions}}}
              S_\lambda V\otimes V_\lambda .
$$
Here $|\lambda|$ and $\ell(\lambda)$ count boxes and nonempty rows. To see the upper bound, first work in the full flavour tensor power. Every copy of a symplectic representation with fewer than $d$ boxes is in the span of insertions of a paired tensor. Indeed it occurs already in the tensor power on its number of boxes. Extend an intertwiner from that copy by equivariant projection. The symplectic first fundamental theorem expresses it by pairings, at least one between two outputs. After symmetrizing colour-flavour pairs such an insertion is a multiple of an entry of $\mu$. For size $d$, highest weight vectors use only the positive half of the flavour basis. Ordinary Schur–Weyl decomposition on that half gives the displayed multiplicities. Evaluation with the other half set to zero is the identity on these polynomials and kills $I$. Hence every displayed summand survives even on the reduced zero set. This proves reducedness, and irreducibility then gives primality.

The number of equations is $c+1$. The depth bound for Koszul homology gives $H_i=0$ for $i>1$. More explicitly, the groups $\operatorname{Ext}^p_P(H_q,P)$ computing the dual complex vanish for $p<c$ by support, since $P$ is regular. In total degree $c$ only $(p,q)=(c,0)$ remains, with no possible incoming or outgoing differential. Koszul self-duality gives, ignoring the internal grading shift,
$$
 H_0=P/I,\qquad H_1=\operatorname{Ext}^c_P(P/I,P).
$$
For $f$ nonzero in the domain $P/I$, the cokernel of multiplication by $f$ has codimension at least $c+1$. Its $\operatorname{Ext}^c$ vanishes. The exact sequence makes multiplication by $f$ injective on $H_1$. Thus no class of $H_1$ can be supported only on a proper closed subset.

Reduce the coefficients of a one-gaugino cycle modulo $I$. This kills boundaries and gives
$$
 H_1\ \hookrightarrow\ (P/I)\otimes\Lambda^2 V .
$$
For injectivity it suffices by torsion freeness to work on the dense smooth open set of rank $m$ with nondegenerate colour span. There $c$ independent equations form local regular coordinates and the extra equation is their linear combination. After this elementary change of equations the Koszul complex has a single unused odd variable. Its coefficient is detected by reduction. The relation line is $\Lambda^2\ker Q^t$, since an antisymmetric matrix pairing to zero with every variation of $QJQ^t$ annihilates $Q$. A reflection of the residual two-plane fixes the quarks and negates this line. Hence the $O(n)$-invariant part of $H_1$ vanishes. Each $SO(n)$ singlet in $H_1$ is odd under orientation reversal.

## All weights and products

The orthogonal first fundamental theorem now applies to the polynomial coefficients. Two volume tensors reduce to pairings. In $H_0$ a single volume tensor on $n$ quarks vanishes since $\operatorname{rank}Q\le m$. All invariants are mesonic. For the orientation-odd part of the one-gaugino coefficients a single volume tensor is required. It must take **both** free colour indices since otherwise it antisymmetrizes at least $m+1$ quarks. The remaining quarks pair to mesons. Every flavour trace on the $m$ quarks in the volume tensor vanishes modulo $I$. The generator $B$ lifts these coefficients to cycles. Injectivity of coefficient reduction proves that they generate $H_1^{SO(n)}$ over $H_0^{SO(n)}$. Products of two odd classes vanish by $H_2=0$.

For each partition $\nu$ with at most $m$ rows, pad by zeros, double each row to get $2\nu$, and add $1$ to each of the $m$ rows for $2\nu+(1^m)$. The complete list, once each, is

| Gauge invariant | Flavour representation | Weight $w$ | Index sign |
|---|---|---:|---:|
| $H_0^{SO(n)}$ | $V_{2\nu}$ | $2\lvert\nu\rvert$ | $+$ |
| $H_1^{SO(n)}$ | $V_{2\nu+(1^m)}$ | $2\lvert\nu\rvert+n$ | $-$ |

Here is a proof of both multiplicities. Products of symmetric mesons decompose at full box number into the even-row diagrams, once each, by the decomposition of the symmetric algebra on $\operatorname{Sym}^2 F$. An exterior $m$-tensor adds a vertical $m$-strip by Pieri's rule. Among diagrams of at most $m$ rows it must add one box to every row. The coefficient embedding excludes all smaller box numbers. For existence take the product of the leading Gram minors of sizes $i$ in the positive half with exponents $\nu_i-\nu_{i+1}$, using $\nu_{m+1}=0$. These are highest vectors of the required even weights. Multiply by the leading component of $B$ for the odd weights. At the isotropic test matrix all Gram minors are one and the odd coefficient is nonzero.

At fixed $w$ the even representations have $w$ boxes and the odd ones have $w-2$. No later odd differential commuting with flavour and preserving $w$ can pair them. There is a further rigidity statement **if** the higher corrections give a flat equivariant graded supercommutative product reducing to this one. Lift the two generator multiplets equivariantly. They generate at every weight by reduction modulo the deformation parameter. The polynomial sources in mesons and in mesons times one $B$ contain the allowed target representations with multiplicity one, by the same two decomposition rules. Thus the kernels are exactly the other isotypic summands. Two odd factors can supply at most $w-4$ boxes and hence still multiply to zero. This fixes the algebra up to the choice of lifts. The polynomial calculation and the index do not by themselves construct a finite-coupling operator map.

## What the physical index guarantees

Assume the superconformal Hall–Littlewood index with all flavour fugacities is independent of the marginal gauge coupling. At any point where the same symmetry and index apply, the coefficient of the character of $V_{2\nu+(1^m)}$ at $w=2|\nu|+n$ is $-1$. This follows from the table, since the signed dimension of a finite complex equals that of its homology representation by representation. For physical multiplicities at those quantum numbers,
$$
 \text{fermionic multiplicity}=1+\text{bosonic multiplicity}.
$$
In particular at least one copy of the fermions is required, including the first $14$ for $SO(5)$ and $42$ for $SO(6)$. This conclusion uses no spectral continuity. An unrefined positive coefficient, for instance $7,413$ for $SO(6)$, can conceal the entire odd multiplet.

There is a sharp weak-coupling consequence under a further spectral condition. Fix the ranks and finitely many weights. Assume every state at the bound near the cusp lies in a finite spectral subspace converging to the free one, with nonsingular radial metric and the leading interacting charge and adjoint of [the Hall–Littlewood truncation](https://arxiv.org/abs/1312.5344), §3.4.1. Then the table gives the **exact physical multiplicities** at sufficiently weak nonzero coupling in that window. Indeed any orthonormal set on the bound has a subsequence limiting to an orthonormal set in the simultaneous kernel of the first interacting differential and its adjoint. The latter is the polynomial homology above. This bounds both physical multiplicities from above. For every weight and flavour representation, at most one parity occurs there. The refined index attains that upper bound, leaving no room for another pair.

At weight $n$ the theory with $n+1$ colours has no fermion in the resulting window. Thus the first odd class in the smaller theory has no ancestor there under **any** parity- and weight-preserving comparison, even before choosing how to embed the flavour group. For an odd class at weight $w$ use the two finite ranks $n$ and any $n+s>w$. This statement needs no common weak interval for infinitely many ranks. Neither the index nor this spectral bound specifies a physical map between different theories. The [Schur current argument](SCHUR.md) excludes the larger-colour fermions below a sharp threshold at an interacting point without assuming this spectral limit.

## Extension, with and without the vacuum

Take $s\ge1$ more colours and $s$ more full flavours. Restrict the large quark matrix to the old block, and the gaugino to its old antisymmetric block. This commutes with the differential because the new moment map restricts to $\mu$ with zero additional entries. Old mesons are all in the image. Every large volume tensor vanishes. Thus
$$
 \operatorname{im}\big(H^{SO(n+s)}\longrightarrow H^{SO(n)}\big)
       = H_0^{SO(n)} .
$$
Here $H$ in each theory includes both homology groups above. The map on invariant cochains is not surjective. We use the extension criterion for this family, without claiming a strict covering of quantum Hilbert spaces. In fact the eventual image is unchanged for **any** graded parity-preserving family of maps lifting the old mesons multiplicatively. The first odd weight at $n+s$ is $n+s$. For any fixed target weight $w$, once $s>w-n$ the larger theory has no odd source there.

For comparison let $v$ be a scalar background of weight one, retaining it as a polynomial variable in both rings. In the new flavour pairs order the positive half before the negative half. Use
$$
 Q'=\begin{pmatrix}Q&0&0\\0&v\,1_s&0\end{pmatrix},\qquad
 \bar\lambda'=\begin{pmatrix}\bar\lambda&0\\0&0\end{pmatrix}.
$$
Here the suppressed gaugino indices are $1,\dot+$. The new rows are isotropic and orthogonal to the old rows for the flavour form. The same chain identity holds. At nonzero $v$ this is the classical Higgs configuration reducing $SO(n+s)$ to $SO(n)$, with extra free fields suppressed. Over $\mathbb C[v]$ its image is exactly
$$
 \boxed{\ H_0^{SO(n)}[v]\ \oplus\ v^s H_1^{SO(n)}[v]\ } .
$$
Every large volume tensor must use all $s$ extra colours, contributing $v^s$. Conversely wedge any primitive middle form of the old flavours with the $s$ new positive covectors. It is still primitive since cross-contractions and new mutual contractions vanish. Its large generator restricts to a nonzero constant times $v^s$ times the chosen old generator. Pairing the remaining quarks gives all mesonic multiples. The power $s$ is sharp.

For a fixed nonzero odd class no bounded negative power of $v$ suffices as $s$ grows. Multiplying by a power of the loop parameter cannot supply missing colour slots. This distinguishes the cost of moving along a Higgs branch from the [two-loop cost at unchanged charges](ONE_STEP.md#the-double-zero). Projecting onto $O(n)$ singlets would instead remove the entire odd sector.

## Independent index and the two singlets

The first odd representation has dimension
$$
 \dim\Lambda^m_0 F=\binom{2m}m-\binom{2m}{m-2}.
$$
[so_hl.py](so_hl.py) separately integrates the exterior character of the adjoint times the symmetric character of the matter over $SO(n)$, using the Weyl denominator. For gauge torus element $g$ and flavour element $u$ the integrand is
$$
 \frac{\det_{\Lambda^2 V}(1-\tau^2 g)}{\det_{V\otimes F}(1-\tau\,g\otimes u)} .
$$
The calculation compares every coefficient through weight twelve to the partition formula at the identity and two further integer character evaluations. The table gives the coefficients at $w=n$.

| $n$ | Even | Odd | Signed |
|---:|---:|---:|---:|
| 5 | 0 | 14 | $-14$ |
| 6 | 7,455 | 42 | 7,413 |
| 7 | 0 | 132 | $-132$ |
| 8 | 1,467,531 | 429 | 1,467,102 |

At $n=8$ the signed coefficient agrees with [Phys. Rev. D **106**, 106021, (3.8)](https://doi.org/10.1103/PhysRevD.106.106021). For the Higgs polynomial ring the even coefficient differs from (3.9)–(3.10), which give $1,467,533$ including two additional singlets. Every positive-degree flavour singlet made from quarks lies in $(\mu)$ by the symplectic first fundamental theorem, even before taking gauge invariants. Explicitly the two quartic meson invariants
$$
 \left[\operatorname{Tr}((JM)^2)\right]^2,\qquad \operatorname{Tr}((JM)^4)
$$
both vanish because $MJM=0$ in the quotient. This is an ideal identity, independent of any assumption about generic vacua.

As a direct upper bound [mesons.py](mesons.py) multiplies the $66$ antisymmetric entries of $MJM$ by all $3,081$ quadratic monomials in the $78$ mesons. On the $18$ Weyl orbits of weights meeting these $203,346$ columns, elimination in opposite orders at the primes $1,000,003$ and $1,000,033$ gives total rank $196,209$ at each. This is a lower bound on rational rank. The five highest vectors give the opposite inequality,
$$
 \begin{aligned}
 75\,582+543\,400+551\,616+247\,247+49\,686
 &\le \dim (H_0^{SO(8)})_{w=8}\\
 &\le \binom{81}4-196\,209=1\,467\,531 .
 \end{aligned}
$$
Both bounds agree. Thus the difference between the polynomial Higgs coefficient and the signed index here is exactly $429$.
