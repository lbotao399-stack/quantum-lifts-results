# Computing the marked Ward map by highest-weight vectors

All finite-dimensional representations use the native 52-dimensional Lie algebra with its original trace metric $B$. We use Dynkin labels in the order of the input's four raising colours $27,51,10,24$. The notation $V_\lambda$ denotes the irreducible highest-weight module. We use $E,F$ for opposite root vectors and $B^{EF}$ for entries of the inverse metric. The adjoint has Casimir 18. The ordinary Casimir of weight $\lambda$ is $c(\lambda)=(\lambda,\lambda+2\rho)$ with $\rho=(1,1,1,1)$ in these labels. These are intermediate tensor coordinates. We do not rescale any cochain or operation.

## Which spaces the contractions test

For colour vectors $x_i$ write $\langle x_1,x_2,x_3\rangle$ for the alternating sum of the three scalar flavours in the three specified slots, with metric pairing in every slot. The flavour-singlet scalar space is spanned by products of two such triples. The only linear straightening required is the one-box transfer from one column to the other. In the dual this gives the kernel of
$$
 \Lambda^3\mathfrak g\otimes\Lambda^3\mathfrak g
 \longrightarrow \Lambda^2\mathfrak g\otimes\Lambda^4\mathfrak g,\qquad
 (v,w)\longmapsto \sum_{i,j} B^{ij}(\iota_i v)\otimes(e_j\wedge w).
$$
Here $\iota_i$ is interior multiplication by $B(e_i,-)$. Indeed, identify the two ordered groups with two exterior species of degree three. In dotted weight zero, the transfer kills precisely the auxiliary spin singlets. Exterior Schur–Weyl duality or the two-column Pieri difference gives the scalar shape $(2,2,2)$. The same argument gives the weight-character difference $(\Lambda^3)^2-\Lambda^2\Lambda^4$. Applying the Weyl denominator to this character gives 53 scalar types and 202 copies. This calculation is on the complete six-scalar colours.

A differentiated-scalar source marks one occurrence in either triple. By permuting the two triples and the entries in the marked triple, we can use the second triple and its first entry. Product tensors with that mark span all such flavour contractions. One way to see this is to begin with distinct labels in the six slots. Every $SL_3$ invariant on six fundamental labels is a linear combination of products of two determinants. Then identify the five unmarked inputs, leaving one marked. The first ghost jets anticommute. Weight $(5,5)$ is dotted weight zero. The condition for dotted spin zero is the same one-box transfer as above, now from five to four and from five to six. It suffices to test one of $U,V$ in the differentiated-scalar split, since spin invariance rotates one to the other.

Let $A_r\subseteq\Lambda^r\mathfrak g$ be the kernel of the bracket contraction
$$
 x_1\wedge\cdots\wedge x_r
 \longmapsto
 \sum_{i<j}(-1)^{i+j-3}[x_i,x_j]\otimes
 x_1\wedge\cdots\widehat x_i\cdots\widehat x_j\cdots\wedge x_r .
$$
The hats remove the displayed entries. The three pure-ghost conditions impose $A_5$ on each factor and the vanishing of the mixed contraction, which removes one index from each factor and brackets those indices. The two contractions on the first factor used in forming the mixed and spin equations land in $A_4$, because interior multiplication preserves the kernel of the bracket contraction. The one-box transfer is tested with the full $\Lambda^6$ on the second factor. We impose both mixed and spin conditions on the ordered tensor product, with no assumption about identical channels.

In the notation of the [earlier harmonic calculation](../f4_complete_source_20261124/D04_STATUS.md#mixed-ghost-equations-on-four-scalar-colour-types) the modules are
$$
 A_4=V_{(0,0,2,1)},\qquad
 A_5=V_{(0,1,0,3)}\oplus V_{(0,0,3,0)} .
$$
The native lowest exterior words in this order are
$(11,12,18,42)$, $(9,11,12,18,42)$ and $(11,12,17,18,42)$. They are obtained by negating the abelian-ideal roots. We use the cited Kostant harmonic decomposition. Both five-ghost factors have Casimir $5\cdot18=90$.

Write $\delta:\mathfrak g\to\Lambda^2\mathfrak g$ for the metric transpose of the bracket. The matter split in one triple, with its complementary scalar, gives $\delta a\wedge b$. Every matter-sector flavour singlet is spanned by such an input and a spectator triple, because its one two-flavour letter transforms as a dual fundamental of $SL_3$, which must pair with a scalar, leaving a determinant. The resulting first-triple subspace is the full complement of $A_3$ by the definition of the bracket contraction. The exterior cube has multiplicity-one labels
$$
 0000,\ 0002,\ 0100,\ 2000,\ 0020
$$
of respective dimensions $1,324,1274,1053,19448$. Its bracket kernel $A_3$ is the last module. The root calculation also follows by enumerating the three-element abelian ideals. Thus the first four lowest-vector projections of the first triple test the restriction $k$. Performing the same four projections after marking the second triple tests $W$. This restriction need not exhaust all spectator-bracket identities. Only the stated lower bound on its rank enters the proof.

## Exact highest-weight coordinates

A vector of total highest weight $\lambda$ in $V_\alpha\otimes V$ defines a map $f:V_\alpha^*\to V$ by contraction on the first leg. For positive roots $E$, the singular-vector equation is
$$
 f(Ev)=E f(v).
$$
Here the first action is the dual action. Thus $f$ is determined by $s=f(v^-)$ on a lowest vector of weight $-\alpha$. Its necessary and sufficient conditions are weight $\lambda-\alpha$ and
$$
 E_i^{\alpha_i+1}s=0 \quad (1\le i\le4).
$$
Sufficiency uses the elementary lowest-weight presentation. Take the lowest-weight Verma module of weight $-\alpha$ and impose its four simple-root singular relations. The quotient is integrable along each simple root because the adjoint action of each simple generator is locally nilpotent on the enveloping algebra and the generator acts locally nilpotently on the cyclic vector. Its weights are Weyl invariant and bounded below by $-\alpha$ in the root order. Intersecting these bounds over the Weyl group leaves finitely many weights, each of finite multiplicity. Complete reducibility gives the single irreducible generated by the lowest line. By triangular decomposition its positive-root presentation has precisely the four indicated relations and the enveloping-algebra identities. This proves the claimed correspondence.

For the two five-ghost branches the second factor $V$ is the entire exterior fifth power with its bracket kernel imposed explicitly. This reduces all the unknowns of a fixed scalar type to two lists of five-ghost coordinates. A seed determines the contraction
$$
 f_a=f(e_a\wedge u^-_4)
$$
for the four-ghost lowest word $u^-_4$. Start with the two seeds at $a=9,17$ including the sign of ordering. At weight $\beta=\mathrm{wt}(e_a)+\mathrm{wt}(u^-_4)$ the remaining entries satisfy
$$
 (90-c(-\beta)) f_a
   =\sum_{E>0,\ F=-E}2B^{EF}
      E\!\!\sum_b [F,e_a]^b f_b .
$$
The notation $F=-E$ in this sum refers to opposite **roots**, and the input fixes the signs of the root vectors separately. This is the diagonally ordered Casimir on the first leg, with the negative-root operators applied first. Those operators kill $u^-_4$, so only their action on $e_a$ occurs. The positive-root operators transfer to the second leg. The shift $c(-\beta)$ comes from commuting them into this order. The recurrence terminates in decreasing root height. At a nonpositive denominator the only possible nonzero component is an actual lowest line. Indeed a weight of $V_\alpha$ satisfies $c(-\beta)\le c(\alpha)$, with equality only at the lowest weight. One obtains this by first making $-\beta$ dominant and then using strict increase of the Casimir on dominant weights. The same argument applies with opposite ordering at the highest line.

The full mixed and spin tests on this tensor are
$$
 \sum_{a,b} B^{ab}\sum_j(-1)^{j-1}
 [e_b,x_j]\otimes x_1\wedge\cdots\widehat x_j\cdots\wedge x_5,\qquad
 \sum_{a,b} B^{ab}\,e_b\wedge f_a ,
$$
where the first formula sums the signed words of $f_a=x_1\wedge\cdots\wedge x_5$ linearly. Both expressions must vanish. Testing $u^-_4$ is sufficient because the outputs are singular tensors with irreducible first factor $A_4$. Multiplying both equations by two clears the half-integral inverse metric.

The scalar calculation uses the same recurrence with each of the five exterior-cube branches separately. The lower test words now run over the two lowest vectors of $\Lambda^2\mathfrak g$. The new lowest lines need not be single words, so at equality of Casimirs we use their metric pairings with the opposite highest vector divided by the extremal norm. The singular-vector calculation enforces the scalar one-box transfer exactly. For each scalar type the kernel must have precisely the character multiplicity. The replay tests all 53 types, including the 18 with no admissible ghost partner.

The calculations above give a scalar highest space and a ghost highest space for each $\lambda$. Every $F_4$ irrep is self-dual. Pairing equal types leaves the product of their two multiplicities. We retain every copy, including any type that occurs only in a scalar bracket. The 53 types yield 239 such pairs, with 35 nonempty types after all ghost conditions.

## One-adjoint recoupling of the marked equation

Put $T_a$ on the marked exterior triple and $D_a$ on the first ghost factor. The former sends $x_1\wedge x_2\wedge x_3$ to
$$
 \sum_{i=1}^3(-1)^{i-1}[e_a,x_i]\otimes x_1\wedge\cdots\widehat x_i\cdots\wedge x_3 .
$$
The latter is interior multiplication by $B(e_a,-)$. The differentiated-scalar equation is the vanishing of $\sum B^{ab}T_a\otimes D_b$. The overall sign from transposing a skew adjoint action is common to all terms and is irrelevant to its kernel. This tests every marked colour before any spectator quotient. The unmarked triple and the five remaining ghosts are spectators.

For clarity we give the coefficients used to decompose this invariant contraction. Let $\theta$ be minus the supplied longest Weyl action on the Lie algebra. It is an involutive anti-automorphism, and $B(x,\theta y)$ is a positive contravariant form in the supplied real basis. On exterior powers take the induced form and extend $\theta$ slotwise. In the intermediate irreducible, all entries of the contravariant form are taken relative to its highest-line pairing. This common factor cancels against the inverse pairing in the identity tensor. The physical trace metric stays $B$. Pair a scalar and a ghost highest vector of equal type by summing the images of a contravariantly orthonormal basis of that representation, applying $\theta$ on the ghost image. This is invariant by the contravariance identity. Since $D_b\theta=\theta D_{\theta b}$, removing the last $\theta$ changes $B^{ab}$ to the inverse contravariant metric. The calculation therefore contracts an identity tensor on $\mathfrak g\otimes V_\lambda$.

The possible total highest weights $\mu$ in this last tensor product are $\lambda+\mathrm{wt}(e_i)$, retaining the dominant weights. Use the preceding singular-vector test with first leg $V_\lambda$ to obtain a basis of seeds $s_r$ in the adjoint. They obey the four raising-power equations at exponents $\lambda_i+1$. Write the corresponding singular vector as $\sum_i e_i\otimes q_{ir}$ with top part $s_r\otimes v_\lambda$. If the adjoint weight is nonzero there is at most one seed. The zero weight can have several and its full Gram matrix is required.

On the scalar side form $X_r=\sum_i T_i q_{ir}$ in the chosen scalar copy. The singular equation reads $E q_{ir}=-\sum_j[E,e_j]^i q_{jr}$. The Casimir with raising operators applied first gives the recursion at $\nu=\mu-\mathrm{wt}(e_i)$
$$
 \big(c(\lambda)-c(\nu)\big) q_{ir}=
   -\sum_{E,F}2B^{EF}\sum_j [E,e_j]^i F q_{jr}.
$$
Only positive $E$ and opposite $F$ enter. At the highest weight the coefficients are the seed entries. Nonpositive denominators otherwise give zero. When contracting with a lowest vector on the unmarked first triple, all lowerings $F$ act only on the second triple. This produces the entire marked scalar tensor in five sets of extremal coordinates.

On the ghost side a triangular calculation avoids constructing the full tensor of five ghosts against five ghosts. For a chosen ghost highest vector $y$, decompose $D_i y$ into its isotypic components $z_i^\mu$ in the four- and five-ghost tensor product. The input to this calculation is exactly the array $f_i$ above, using $u^-_4$ on the first leg. Start at the largest weights $\lambda+\mathrm{wt}(e_i)$ and subtract higher isotypic contributions already found. At weight $\mu$ the remaining vector is the highest component $z_i^\mu$. Its lower components are fixed by
$$
 (c(\mu)-c(\lambda+\mathrm{wt}(e_i))) z_i^\mu
   =\sum_{E,F}2B^{EF}\sum_j [E,e_i]^j F z_j^\mu .
$$
This uses $E D_i y=D_{[E,e_i]}y$. After contraction against $u^-_4$, the lowering acts on the five-ghost leg alone. Every input component must be exhausted. The implementation checks that the last residual is exactly zero.

Write $G_{rt}$ for the contravariant Gram matrix of the $s_r$. The ghost factor paired with $X_r$ is
$$
 Y_r=\sum_t(G^{-1})_{rt}\sum_i s_t^i z_i^\mu ,
 \qquad \lambda+\mathrm{wt}(e_i)=\mu
$$
in the inner sum. To see this, temporarily write $J$ for the Gram matrix of the **full** coupled singular vectors and $Z_r$ for their images under $D$. The projection of $e_i\otimes v_\lambda$ onto their highest lines uses only the top parts of the singular vectors, so
$$
 z_i^\mu=\sum_{r,t}(e_i,s_r)_{\rm contravariant}(J^{-1})_{rt}Z_t .
$$
Contracting with $s_u^i$ gives $GJ^{-1}Z$ and hence the formula displayed above. Contracting the identity tensor in the coupled basis gives $\sum_r X_r\otimes Y_r$ exactly. This also explains why replacing the inverse Gram by a diagonal identification at zero weight can change the result.

Finally use independent row bases of the two collections $X$ and $Y$ at each output $\mu$. The entries in the equation matrix for any pair of these rows are the sums over $r$ of the corresponding coordinate products, in the original 239 variable order. The exact code verifies that the retained rows span every discarded row over the rationals. Vanishing on the Cartesian product of the two bases is therefore equivalent to vanishing in the whole output representation. Keeping only the first four extremal unmarked triple types gives the spectator test, for which a lower bound on rank suffices.
