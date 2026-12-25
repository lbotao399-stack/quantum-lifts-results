# Which short multiplets can pair?

[First preimages](README.md) · [Vacuum test](VACUUM.md) · [Physical index inputs](../INDEX.md) · [Direct second term](#the-direct-action-in-the-preceding-grade)

Consider a unitary radial realization on the weak conformal branch of the sum-of-cubes theory. Use $r$ for the $\mathcal N=1$ charge with $r(Q_\alpha)=-1$, left spin component $J_L$, right spin $J_R$ and energy $E$. The positive gap for $Q_-$ is
$$
 \delta=E-2J_L+\tfrac32 r .
$$
With both right and left labels highest at the bound, the source and its partner have

| Role | $E$ | $J_L$ | $J_R$ | $r$ | $\delta$ |
|---|---:|---:|---:|---:|---:|
| Either bosonic input | $8$ | $1$ | $0$ | $-4$ | $0$ |
| Fermionic partner | $17/2$ | $1/2$ | $0$ | $-5$ | $0$ |

Both have level $2(E+J_L)=18$. The correction taking the partner at four colours has exactly the charges of the original bosonic source.

## Primary labels after removing translations

Use the notation of [Córdova, Dumitrescu and Intriligator, tables 10–12 and (2.28)](https://arxiv.org/abs/1612.00809). The labels in $[j;\bar j]$ are twice the two spins of the superconformal primary, the subscript is its energy and the superscript its charge. $A_1,A_2$ denote the two left semishortenings and $\bar L$ denotes absence of right shortening.

The left primary bound for $j\ge1$ is $E\ge2+j-3r/2$. At $j=0$ the same bound applies apart from $B_1$, annihilated by the left charges. Acting by $Q_+,Q_-,\bar Q_{\dot\alpha}$ changes $\delta$ by $-2,0,2$ respectively. The bound-preserving translations are $P_{+\dot\alpha}$. Modulo translations, the zero-gap state of positive left spin must come from $Q_+$ on a primary of gap two. Indeed a second left charge gives the null $Q^2$ on the shortened multiplet. For $A_1$ this follows by acting once more on the spin-lowering null. For $A_2$ the quadratic null is the shortening itself. The $B_1$ exception has zero left spin and the mixed anticommutator gives a translation.

Removing the $Q_+$ contribution $(1/2,1/2,0,-1)$ from the displayed charges gives, in order,
$$
 A_1\bar L[1;0]_{15/2}^{(-3)},\qquad
 A_2\bar L[0;0]_{8}^{(-4)} .
$$
Their primary energies equal $2+1+9/2$ and $2+6$. The opposite bounds are strict. The recombination rule at the left threshold is exactly
$$
 L\bar L[1;0]_{\Delta}^{(-3)}
 \ \xrightarrow{\ \Delta\downarrow 15/2\ }\
 A_1\bar L[1;0]_{15/2}^{(-3)}
 \oplus A_2\bar L[0;0]_{8}^{(-4)} .
$$
The [translation calculation](CHECKS.md#translations) shows that all 21 indicated partners are nonzero modulo total derivatives in their respective pre-pairing spaces. A translation in the bosonic input would have a translated image on that page. The undotted sources also have no translation into their leading row. The two vacuum readings kill all translations in the compulsory correction test.

Thus there is a simple possible physical interpretation. Before the four-colour identities the second arrow can join these two types of short multiplets. At four colours the fermionic partner is already used by a different copy of the same bosonic type. The surviving combination includes a first correction from that copy. Representation theory fixes the allowed types. The formal computation fixes the two orders and the change of partner. A physical identification of particular states requires matching the ordered charge, its comparison and the weak limit of the radial theory. The result gives neither a measured energy shift nor protection against instantons.

## The direct action in the preceding grade

The direct two-loop term $Q_2$ and the second induced differential $d_2$ answer different questions. The bosonic sources here use $D_1$ twice. Their direct term is zero. In the preceding grade the six-letter inputs allow six scalar slots on three active letters. The [path and nilpotence test](../CENSUS.md#the-ordered-matrix) gives an incoming direct image of rank 99.

For the four-colour undotted inputs of this preceding grade, let $B$ be the space of tree boundaries and let $Z$ consist of all leading tree cycles admitting a first correction. The [complete check](incident.py) gives
$$
 \dim(Z/B)=26,\qquad
 \operatorname{rank} Q_2|_B
 =\operatorname{rank} Q_2|_Z=90 .
$$
Indeed $Q_0Q_2=-Q_1^2$ on these inputs and $Q_0$ is injective on the direct output subspace. The ranks can be read from the square of the triangle, imposing all identities on the split outputs. Every one of these 26 classes therefore admits a representative with zero direct term. This negative test is specific to this projection. In the [three-colour brane example of maximal Yang–Mills](../THREE.md) the direct action is unavoidable for every representative.
