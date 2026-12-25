# What is protected at four colours?

[Statement](README.md) · [Spectrum](PENCIL.md) · [Index method](../INDEX.md) · [Independent calculation](primary.py) · [Recombination conventions](../exchange/MULTIPLETS.md)

Work on a unitary weak superconformal branch realizing the indicated symmetric Leigh–Strassler cubic. Use the [finite charge window, weak radial metric and leading charge assumptions](../INDEX.md#physical-inputs) at four and at a sufficiently large finite colour number. Use a protected index refined by $\mathsf C,D,P$, and at enhanced symmetry by the restored flavour torus when specified. These symmetries must preserve the supercharge. $D,P$ have unit determinant, so their action on the adjoint-fermion instanton measure has no flavour determinant phase. No gauging is required.

## The missing short multiplet

With $r(Q_\alpha)=-1$ the positive gap is $\delta=E-2J_L+3r/2$. The charges of the fermion and its possible scalar partner are
$$
 (11/2,1/2,0,-3)\longrightarrow(6,0,0,-4)
$$
in the order $(E,J_L,J_R,r)$. Both have zero gap. After removing translations the fermionic cohomology state can come from $Q_+$ on a scalar of $(E,r)=(5,-2)$. In the [four-dimensional shortening rules, tables 10–12 and (2.28)](https://arxiv.org/abs/1612.00809) the corresponding recombination is
$$
 L\bar L[0;0]_{\Delta}^{(-2)}
 \ \xrightarrow{\ \Delta\downarrow5\ }\
 A_2\bar L[0;0]_{5}^{(-2)}
 \oplus B_1\bar L[0;0]_{6}^{(-4)} .
$$
The square brackets give twice the spins of the superconformal primary, the subscript its energy and the superscript its charge. At zero left spin the second-order shortening $A_2$ has a quadratic null. The $B_1$ primary is annihilated by both left charges. The energy equalities are $5=2-3(-2)/2$ and $6=-3(-4)/2$.

At a restored point the [scalar test](WALL.md#a-scalar-test-for-the-missing-partner) detects a higher-colour partner. Breaking the flavour symmetry allows recombination there. The same polynomial is a four-colour identity. The finite-dimensional index below checks whether another partner can replace it. This argument concerns shortening and allows mixing among all copies of a multiplet.

## Integer bounds without a loop-current comparison

For a fixed character let $I(j,J_R)$ count bosons minus fermions at level $j$ and right spin $J_R$. The [colour-permutation computation](primary.py) averages the ordinary and transpose-inserted characters with the negative sign. Each nonidentity $D^iP^j$ in the order-nine action has eigenvalues $1,\omega,\omega^{-1}$ on the three matter flavours. If the total signed multiplicity is $d$ and the common trace at a nonidentity element is $t$, the trivial character has $(d+8t)/9$ and each other character has $(d-t)/9$. Use the free action of the two bound-preserving translations as in [the subtraction argument](../INDEX.md#removing-spacetime-translations).

| Colour and character | $I(12,0)$ | $I(9,1/2)$ | $I(6,0)$ | Primary index $I(12,0)-I(9,1/2)+I(6,0)$ |
|---|---:|---:|---:|---:|
| Four, each nontrivial | $-8$ | $-2$ | 0 | $-6$ |
| Larger, each nontrivial | $-7$ | $-2$ | 0 | $-5$ |
| Four, trivial | $-5$ | $-2$ | 1 | $-2$ |
| Larger, trivial | $-3$ | $-2$ | 1 | 0 |

In each nontrivial character the finite tree cohomology has just eight fermions and no boson at this level and spin. Thus the weak upper bound and the index force eight physical states at $(11/2,1/2,0,-3)$ and six conformal primaries. All 64 fermions and 48 primary directions are required. The argument uses neither the triangle nor the direct second current. At higher colour the same reasoning forces seven fermions and five primaries in every nonrestored character. These statements fix dimensions and the full limiting spaces. They do not choose a basis at nonzero coupling.

At $h=0$ in each restored character the torus-neutral signed multiplicities are $-4,0,0$ at the three respective levels at both ranks. The trace of the cyclic permutation on nonzero torus weights vanishes since its orbits have length three. Thus the ordinary neutral index and the cyclic trace suffice for this second projection. The [neutral tree ceiling](WALL.md#the-restored-directions-at-both-ranks) is four fermions. All four are forced even at higher rank. The two additional higher-colour scalar directions across the restored characters have nonzero weights.

## Physical rank comparison

Suppose a common linear comparison at these charges preserves the characters and is defined on a subspace of the higher-colour BPS space. Suppose also that it respects translations. The comparison can then account for at most five of the six finite primary directions in each nonrestored character. This forces one outside primary in each, even if the comparison has a kernel.

For the **primitive** bound assume an additive local product with the ordinary leading term in the weak limit, equivariant under the symmetries and obeying the translation Leibniz rule. Require that any compared vector which is a product modulo translations maps to a product modulo translations. The [factor bounds](PENCIL.md#products) then give at most four product directions at four colours in each nonrestored character. At larger colour the same four are independent. Indeed the factor indices at levels 4, 5 and 8 after translations are $6,-3,-3$ with the indicated signs and spins, saturating their tree ceilings. The four product columns remain independent in the weak limit by their leading ranks. If the comparison is defined only on a subspace, divide that subspace by its intersection with the higher-colour product space. Its remaining dimension is at most $5-4=1$.

The lower bound per nonrestored character is therefore
$$
 (6-4)-(5-4)=1 .
$$
This forces **at least eight** primitive directions for the smooth pencil and **at least six** at the restored points, with no assumption about pairing in the flavour-invariant sector.

## When the physical count is exact

For equality in the nontrivial characters, impose a comparison regular at the weak end that covers the saturated higher-colour limiting spaces used above and reduces on them to the [tree trace transport](PROOF.md#regularity-in-colour) followed by evaluation. At nonrestored characters the five independent primary columns map injectively at leading order. Their image contains the four product directions modulo translations if the corresponding lower factors are compared multiplicatively onto the finite factors. Equivalently one can require the induced comparison on the one-dimensional higher-colour primitive quotient to have its computed nonzero leading column. Either suffices for the primitive count.

At a restored character the only finite primitive direction is in the torus-neutral sector. Its three neutral products use protected bilinears, a level-eight factor, a gaugino factor, the restored conserved current and $H$. Here $H$ is protected by its negative-sign index at level six. The charged directions are exhausted by products and translations. The four neutral higher-colour states saturate their tree ceiling. The regular comparison on them covers all four neutral finite states, with no need to postulate the survival of every charged higher-colour state.

Finally, to exclude further primitive **fermions in the trivial character**, an additional sufficient hypothesis is the [first induced charge bound](../INDEX.md#physical-inputs) there. The one-loop calculation gives at most three four-colour primary fermions in this character, all attained by independent lower products with their weak limits. Under these additional hypotheses the complete physical primitive quotient has the ordered dimension eight or six. The calculation does not construct a nonperturbative rank-changing map between four-dimensional theories.
