# The full Schur space of superconformal SU(N) QCD

[Rank test](README.md) · [Physical inputs and first bounds](CURRENTS.md) · [Finite checks](CHECKS.md) · [Orthogonal theory](../tower/PROOF.md)

Assume the [physical Schur inputs, current levels and null relations](CURRENTS.md#physical-inputs) at $N\ge3$. Write $L_{-N}(p\omega_N)$ for the simple affine $\mathfrak{sl}_{2N}$ module with finite top the rectangle of $N$ rows of length $p$. Write $\mathcal F_{Nu}$ for the irreducible oscillator module of the baryon current, with zero mode $Nu$ and central coefficient $-2N^2$. Under these inputs the local Schur space decomposes as
$$
 \boxed{\displaystyle
 \bigoplus_{\substack{p\ge0,\ |u|\le p,\ u=p\bmod 2\\
                       \text{rectangle and baryon charge}}}
 L_{-N}(p\omega_N)\otimes\mathcal F_{Nu},\qquad
 h(p,u)=\frac{Np}{2}+\frac{p^2-u^2}{4}.}
$$
There is one copy of each top. In particular the currents and the two baryons generate the algebra by normal products and derivatives, the generation statement in [Beem et al., conjecture 2](https://arxiv.org/abs/1312.5344). The argument below uses their low-weight identities. It does not postulate a presentation of the full algebra. It concerns the chiral weight and charges, without assigning a common four-dimensional $R$ to a general current module.

## At most one copy

The [first coefficient argument](CURRENTS.md#lowering-by-either-baryon) gives two lowering maps $D_+,D_-$ with zero common kernel. For $\sigma=\pm1$, the first possible pole into the smaller rectangle has order
$$
 n_\sigma=N+(p+\sigma u)/2 .
$$
We claim $D_+D_-=-D_-D_+$ when both signs occur. These compositions include the change of the intermediate charge. For a highest vector $v$ at $(p,u)$ project the product $b_+(z)b_-(w)v$ of **lowest** flavour components to weight $h(p-2,u)$. Multiply by $z^{n_+}w^{n_-}$.

The pole bound for the field next to $v$, in both orders, removes both coordinate poles. All singular and constant terms at $z=w$ are neutral and have weight at most $N$. They lie in the vacuum current module because the first possible nontrivial neutral top is at $N+1$. The modes of a vacuum current expression cannot take a primary to lower weight, by commuting all positive current modes to the right. Thus the projection has no diagonal pole and vanishes on the diagonal. The resulting polynomial has degree
$$
 n_++n_-+h(p-2,u)-h(p,u)-N=1.
$$
At $w=0$ it equals $zD_+D_-v$ and at $z=0$ it equals $wD_-D_+v$. The two fields are even. The claim follows. When a step is forbidden both corresponding paths are zero.

All length-$p$ lowerings ending at the vacuum have the same numbers of the two signs and agree up to permutation sign. Their joint kernel is zero. They therefore embed the multiplicity space at $(p,u)$ into a single copy of the vacuum.

## Removing the abelian current from the pole calculation

Use $b_+,b_-$ for the baryon and antibaryon fields with the same finite representation $\Lambda^N\mathbb C^{2N}$, identifying the dual by the flavour volume form. This section proves a multilinear identity on correlators. It does not assert a four-dimensional symmetry mixing opposite baryon numbers.

At distinct positions $z_i$ choose arbitrary flavour components, and a sign $\sigma_i=+1,-1$ for each. For $2p$ insertions divide the vacuum correlator by the **oriented** product
$$
 \prod_{\substack{i:\sigma_i=+1\\ j:\sigma_j=-1}}(z_i-z_j).
$$
Call the resulting tensor of sign components $F$. It vanishes unless there are $p$ signs of each kind. It is invariant under simultaneous determinant-one changes of the two sign components.

Here are the pole details. The same-sign pair has regular product by the charge bound. For an opposite pair, the possible principal parts after division use only the original product through its constant coefficient. Those coefficients are in the vacuum current sector. Separate its abelian oscillators using the Ward identity. For a pair at $w+x,w$ of signs $\sigma,-\sigma$, the abelian creation factor at $w$ is the translate of
$$
 \exp\left(-\frac{\sigma}{2N}
       \sum_{\substack{m\ge1\\\text{positive oscillator modes}}}
       \frac{x^m}{m}J_{-m}\right).
$$
Indeed commuting $J_m$ through it gives $\sigma N x^m$ for $m>0$. The remaining two-body coefficients through weight $N$ are made of simple currents of $\mathfrak{sl}_{2N}$ and are independent of the sign order. To see uniqueness, the pairing on neutral weights through $N$ is nondegenerate and spanned by current words. Abelian modes give a nondegenerate oscillator factor, leaving the simple-factor pairing nondegenerate on its oscillator ground space. Moving positive modes of the simple factor to the two baryons determines every matrix element from the vacuum coefficient. That coefficient is unchanged by reversing signs with flavour arguments held fixed. The flavour volume pairing and reversal of a pole of order $N$ each contribute $(-1)^N$.

On a spectator of sign $\tau$ at $y$, the abelian creation factor gives
$$
 \left(\frac{w+x-y}{w-y}\right)^{-\sigma\tau/2}.
$$
This follows by expanding the current Ward pole in the normally ordered exponential, or by the abelian pairing of charges divided by $-2N^2$. The oriented denominator supplies one inverse difference with this spectator. Together they give
$$
 \frac{-\tau}{\sqrt{(w+x-y)(w-y)}} ,
$$
expanded with square root $w-y$ at $x=0$. The result is independent of $\sigma$. The product of spectator signs is fixed by charge balance. The internal inverse difference is $\sigma/x$. Hence every principal part of $F$ contracts the two signs by their alternating form and acts on the lower tensor by sign-independent scalar coefficients and simple-current Ward operations. Induct on $p$. All principal parts are invariant. The difference after a determinant-one change has no finite pole in any one position and vanishes at infinity, proving invariance. All root expressions were local expansions. The tensor $F$ itself is single-valued and rational.

## Constructing the primaries

For one cluster of $p$ fields put all flavour components at their highest weights. For a fixed sign assignment write $a$ for the number of pluses, $b$ for the number of minuses. Thus $p=a+b$, $u=a-b$. Strip off the abelian creation factor on the vacuum by acting on the product state with
$$
 \exp\left(\frac{1}{2N}
  \sum_{\substack{m\ge1\\\text{positive oscillator modes}}}
  \frac{J_{-m}}m\sum_{\substack{i=1,\ldots,p\\\text{cluster insertions}}}
                  \sigma_i z_i^m\right).
$$
Divide by the oriented product inside this cluster and **sum** over assignments with these counts. Take the simultaneous constant term. It has the required flavour highest weight, charge $Nu$ and weight $Np/2+ab$.

The construction is regular before taking the constant term, also with arbitrary fixed flavour components. One can first expand in a region of ordered radii. At fixed output weight the creation exponential contributes only finitely many terms, by the lower bound on the input weight. To verify this, pair the cluster with products of any external states, first extracting their abelian oscillator parts. The oscillator factorization can equivalently be performed on the cluster alone. At a colliding opposite pair the inverse creation exponential cancels the creation factor of that pair. Commuting across the remaining cluster fields leaves exactly the spectator factors in the preceding calculation. In more detail, at $w$ the translated negative modes contribute $(w+x)^m-w^m$ in the exponent. Positive modes acting on a remaining insertion give the displayed ratio with its exponent $-\sigma\tau/2$. These factors cancel the dependence on the pair order in every cross denominator. The two opposite assignments have opposite internal denominator, so all diagonal poles cancel. Same-sign assignments have no pole there. Products on the vacuum have no other poles. Each projection to a fixed weight is a homogeneous rational expression with no poles, hence polynomial. This argument uses only the pair expansion in the vacuum current sector through degree zero. It applies in the full state space, without assuming that states generated by baryons already span.

Positive abelian modes kill the stripped state by construction. A positive simple-factor mode of number $m$ gives a sum of $z_i^m$ times the same regular expressions with transformed flavour components. It therefore kills the constant term. For $p=2,u=0$ the result is precisely $X+J_{-1}P/N$ in the [two old blocks](PRIMARY.md#why-projection-and-change-of-rank-do-not-commute). Its two terms would not be obtained by just taking the normal product of opposite baryons.

## Nonvanishing and splitting

Give the $p$ insertions of the first cluster a common sign polarization $x=(x_+,x_-)$ and a second cluster of $p$ lowest flavour insertions a common polarization $y$. The tensor $F$ is homogeneous of degree $p$ in each polarization. By its invariance the value is a scalar function of positions times
$$
 (x_+y_- - x_-y_+)^p .
$$
The scalar is fixed by taking all signs positive in the first cluster and negative in the second. At distinct cluster centres its leading coincident value is nonzero. Indeed the two extreme powers are the Higgs operator given by the $p$th power of a baryon and its dual, with nonzero two-point function. The quark frame with nonzero determinant and vanishing antiquarks verifies that the polynomial is nonzero in the protected Higgs ring. The crossed denominator is finite and nonzero.

To read this as a pairing of the constructed vectors, remove the abelian creation factors in both clusters before taking the limits. The same Ward expansion gives, per cross pair with separation variable $d$ between cluster centres and actual difference $d+\epsilon$, the oscillator ratio
$$
 \left(\frac{d+\epsilon}{d}\right)^{-\sigma\tau/2}.
$$
Here $d$ can be any nonzero complex separation with the order fixed from the first cluster to the second. Multiplying by the cross denominator changes the exponent of the ratio to $-1/2$ for **every** sign pair. The remaining factor is $1$ for equal signs, $1/d$ for $+,-$ and $-1/d$ for $-,+$. Its product depends only on the counts. Thus the position-dependent ratio is common to all assignments and equals one in the limit. The coefficient $(-1)^b\binom pb$ of the polarization polynomial for the first counts $a,b$ and opposite second counts is nonzero. It gives a nonzero pairing of the two primary vectors. In particular the primary pairing is nondegenerate at every allowed top.

At each weight the primaries are now a nondegenerate orthogonal complement to the negative current modes. The weight space is their direct sum. Induction gives generation. Any proper nonzero submodule in the module generated by a primary copy would have a lowest new weight containing a primary which is also a current descendant. This is excluded by nondegeneracy. Distinct simple summands have independent top spaces. This proves the decomposition. The constructed coefficients are finite sums of products of derivatives of baryons and negative current modes. A mode of number $-m<0$ is normal left multiplication by the divided derivative of order $m-1$ of a current. This also proves strong generation.

The [separate colour contractions](poles.py) check the tensor identity in free symplectic boson correlators. The proof on the physical Schur space above uses the current identities and Higgs inputs, without requiring equality of an arbitrary free and interacting correlator.
