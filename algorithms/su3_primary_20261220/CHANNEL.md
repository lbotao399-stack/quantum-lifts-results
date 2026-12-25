# Physical letters and the lowest weights in the R-007 channel

Use $Q=Q^4_-$, $Q^\dagger=S_4^-$ and the positive operator
$$
\Delta=2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3.
$$
Here $E$ is the dilation energy, $J_L$ the selected left magnetic weight and $R_i$ the three internal Cartan charges. The harmonic states are at the highest left weight by the other left-spin bound. $J_R$ below is the dotted spin or the indicated Cartan weight. Use the [physical Taylor dictionary](../physical_block_20261124/README.md#physical-letters-coupling-and-radial-conjugation) and [Chang–Feng–Lin–Tao, (2.1)–(2.3), (3.1)–(3.4), appendices B–E](https://arxiv.org/abs/2306.04673v2).

## Complete cochains

The letter of dotted degrees $p,q$ and ordered flavour set $I\subseteq\{1,2,3\}$ is the corresponding coefficient of $(4\pi/g_{\rm YM})\Psi(2z,\theta)$. Its degree is $k=p+q+|I|>0$. The single-letter radial weight, apart from the defining colour form, is $(k-1)!/(p!q!)$. Its parity is $1+|I|$ modulo two. Use the [curvature and gaugino checks](../physical_block_20261124/README.md#independent-field-strength-normalization) with precisely the same gauge action and $\operatorname{Tr}(T_i T_j)=\delta_{ij}$ in an orthonormal basis of Hermitian generators.

These are all the free letters on the face. In the field equations the antisymmetric derivative pairs reduce to curvatures, the contracted spinor derivatives to the Dirac equation, and the traced derivatives to equations of motion. The symmetric dotted gaugino jets have the extra dotted index of the gaugino. Other singleton components have positive free $\Delta$. In particular the undifferentiated ghost is absent. Use ordinary covariant representatives of the symmetric jets. The eliminated highest derivatives in the equations of motion have unit leading coefficients, so these eliminations persist in homogeneous perturbative normal products. The same-colour identities are imposed on the whole tensor power by the [finite trace calculation](../su_windows_20261220/PROOF.md). Contractions of defining epsilon tensors reduce to Kronecker contractions since every adjoint supplies one upper and one lower defining index.

Write $Y$ for letter length, $n_+,n_-$ for total dotted degrees, $\theta_i$ for total flavour degrees and $d$ for their combined sum. Adding the charges of the letters gives
$$
2J_L=d-Y,\qquad 2J_R=n_+-n_-,\qquad
R_i+J_L=\theta_i+(n_++n_-)/2,\qquad
j=2(E+J_L)=2d+n_++n_-
$$
on the free face. The second equality gives the dotted magnetic weight. $Q$ lowers $J_L$ by $1/2$, increases $E$ and every $R_i$ by $1/2$ and preserves charge conjugation $C$. The channel is $C=-1$, dotted singlet, flavour highest weight $(3,0)$, with $R_i+J_L=(7,4,4)$. For the incoming, central and outgoing spaces $2J_L=6,5,4$ respectively. Hence
$$
(n_+,n_-;\theta_1,\theta_2,\theta_3)=(s,s;7-s,4-s,4-s),
\qquad Y=15-s-2J_L,\quad 0\le s\le4 .
$$
This is a physical charge equation. No conservation of $Y$ in the quantum theory is imposed.

Let $Q_0$ be the bracket split from $Q\Psi=\Psi^2$, with the native signs. The first interacting charge on this entire face is $g_{\rm YM}Q_0/(4\pi)$. In particular for dotted descendants it includes the variation of the covariant derivative. At this order the charge is the order-$g_{\rm YM}$ Noether action on the free gauge singlets. In the canonical expansion the interaction in the charge is cubic. Between saturated free states only the replacement of one letter by two is possible. Each creation has nonempty Taylor degree, the charges give $Y'=Y+1+s-s'$, and a two-to-one replacement would require two new slots of each dotted kind on one output. A more direct exclusion, independent of derivative counting, is given below. Free charge terms acting on improvements of either endpoint have zero matrix element since both free endpoints are harmonic.

In the covariant local transformation, the classical action is a derivation. A two-input one-output contraction is the remaining candidate at this order. For every such pair, charge conservation forces the output dotted degrees $p_1+p_2+2,q_1+q_2+2$ and flavour bits $I_1+I_2-(2,2,2)$, where the sets here are incidence vectors. Consequently both inputs must be field strengths with derivatives and the output a dotted gaugino jet. The inputs have combined left spin $(4+p_1+q_1+p_2+q_2)/2$ and the $Q_-$ output has one half less. A dotted gaugino jet with the required degrees has dotted spin $(4+p_1+q_1+p_2+q_2)/2$, strictly larger than the maximal dotted spin $(p_1+q_1+p_2+q_2)/2$ in the two inputs. $Q$ is a dotted scalar. More generally, the same spin inequality directly excludes any two-to-one term. Three creations or annihilations are excluded by positive free energy and $E(Q)=1/2$. A tadpole trace of the structure constants vanishes. Thus the leading singlet matrices are fixed before any choice of higher-order operator mixing.

## Physical centralizer at leading order

Use the generators in [CFLT, (C.3)–(C.5)](https://arxiv.org/abs/2306.04673v2). We use their kernels, images and radial contractions. A common phase on an odd generator cancels against its adjoint. The following real coefficient operations use the [historical candidate](../../nonperturbative-lift/contributions/dot-r007-t2-primary/replay.py) and the [Taylor lowering identity](../su_windows_20261220/PROOF.md#taylor-lowering). The sign of right insertion or removal of flavour $i$ is $(-1)^{|\{l\in I:l>i\}|}$. Impossible slots give zero. Apply odd operations with the graded Leibniz rule.

| Raising operation on a letter | Coefficient besides the right sign | Reverse operation on the resulting letter | Reverse coefficient |
|---|---:|---|---:|
| Append flavour $i$ | $1$ | Remove $i$ | new degree minus one |
| Add dotted $+$ | $p+1$ | Remove dotted $+$ | new degree minus one |
| Replace $i$ by dotted $+$ | $p+1$ | Replace dotted $+$ by $i$ | $1$ |

The dotted $-$ row in each case uses $q$. Dotted translations are even and have no right sign. Taking the ratio of single-letter weights for the three rows gives $k$, $k/(p+1)$ and $1/(p+1)$ respectively. This proves all three adjoint coefficients, including the zero when removal would leave the empty letter.

Here is a check on the **relative** coefficients in the supercharge rows. At zero coupling the supercharges act linearly. The internal and Lorentz charges allow just right insertion for $Q^i_+$ and substitution of a dotted slot for $i$ for $\overline Q_{\dot\alpha i}$. Commutation with translations fixes every symmetric derivative from its primary, including the extra dotted index and the divided factorials. The remaining possible constants depend only on $|I|$ by flavour covariance. On invariants the leading generators anticommute with $Q_0$, by the physical algebra at the first interacting order. For unit insertion the shuffle split gives right commutation with $\gamma^i$ on each letter and hence zero on traces. Here $\gamma^i$ is the canonical scalar coefficient. Unit substitution simply changes one slot of every split. It has zero anticommutator already on letters.

For insertion with coefficients at $|I|=0,1,2$, test the two-letter trace of a dotted gaugino and $\gamma^j$ with $j\ne i$. The difference of the first two coefficients multiplies the nonzero trace of $[\gamma^i,\lambda_{\dot\alpha}]\gamma^j$ in native components. Next use the letter with flavours $j,l$ and spectator $\gamma^j$, with $i,j,l$ distinct. Subtract the common first two coefficients. Only their difference from the last one remains, multiplying the split of the three-flavour letter against $\gamma^j$. Its term containing $[\gamma^i,\psi_i]\gamma^j$ is nonzero. For substitution at $|I|=1,2,3$, use the two-flavour letter $i,j$ with spectator $\gamma^l$. The first difference multiplies $[\lambda_{\dot\alpha},\gamma^j]\gamma^l$ inside the trace. Then use the three-flavour letter with spectator $\gamma^j$. The last difference multiplies the split of the dotted two-flavour jet with flavours $j,l$, including $[\lambda_{\dot\alpha},\psi_i]\gamma^j$. These traces detect the differences, since three independent traceless colour components have a nonzero bracket pairing. Thus each row has one common constant only. The elementary scalar-to-fermion actions and their adjoints in (B.5), (D.3) with the canonical coefficients give modulus one. For instance the dotted substitution on $\Phi^{4i}$ gives $\overline\Psi^4_{\dot\alpha}$ with the same coefficient $-2i(4\pi/g_{\rm YM})$ in the two native letters. No phase of a supercharge has been inferred from conjugation of a colour index.

[checks/sector.py](checks/sector.py) compares the ordered splits before cyclic trace reduction. In the historical script `S` on a removable flavour has exponent $|I|+\#\{l\in I:l<i\}$. This is one more modulo two than the right-removal exponent. Thus `S` is **minus** the radial adjoint of that script’s flavour addition, with the same kernel. The actual right adjoint is used for the return. The complete test on 410 letters through $j=30$ gives 2620 adjoint entries, 9020 split tests (zero or exactly the gauge commutator), 3690 degree and flavour anticommutators, 7380 dotted translations and 14760 compact-generator brackets.

## Primary count

Work first on the full $H(Q_0)$ with its positive radial form. The two directions of substitution and the compact generators act on the transposed Taylor diagrams. Their actions preserve harmonic representatives, since both members of each adjoint pair commute in the graded sense with $Q_0$. Write $t$ for a transposed partition. The first three basis labels in this realization are even flavours, the remaining two odd dotted labels. In flavour-first order its highest weight is
$$
(n_+,n_-;\theta_1,\theta_2,\theta_3)
=\big(\ell(t_{>3}),\,\#\{i>3:t_i=2\};t_1,t_2,t_3\big).
$$
Indeed the first three rows fill with the three flavours in order. In each further row the odd labels must strictly increase. The tail has at most two columns. This gives the unique compact highest line killed by all substitutions of dots by flavours. Equivalently this follows by Schur–Weyl decomposition on the signed tensor power. Taking images of the full Young matrix units commutes with the classical differential. Different lengths remain orthogonal at tree level.

Append one slot by a translation, odd for flavours and even for dots. Its adjoint is the removal row above. On a degree-$d$ class, in ordinary polarized variables the anticommutator is $d\,\xi(v)-E(v,\xi)$, where $v$ is the added vector, $\xi$ the removing covector and $E(v,\xi)$ replaces an old slot by $v$ times its evaluation against $\xi$. Positivity and the [exterior Pieri proof](../su_windows_20261220/PROOF.md#taylor-lowering) give one copy on each vertical strip from a nonrow lowest module. A single row of size $d$ has the symmetrized first translation null since the content of that box is $d$. Its descendants are exactly the hooks $(d,1^r)$. Indeed the other Pieri component belongs to the submodule generated by this null, and the hook component has positive lowering test. The vacuum has no descendants. Removing these modules in increasing total degree is exact by radial orthogonality to the translation image. The argument is applied before the $3|2$ specialization, so a forbidden intermediate diagram cannot return in a larger hook.

In [census.py](census.py) the least level in a diagram is $2|t|+|t_{>3}|$. There are 424 such diagrams through 30. The starting cohomology and stable ranks come from the [full rational window](../frontier_20261220/SU3.md). [census.json](census.json) gives 853 nonzero lowest multiplicity rows for both signs. The only excesses over the stable span are one copy each of $(2,2,2,2,2)$ at $Y=7,j=24$ and $(7,4,4)$ at $Y=10,j=30$, both odd under $C$.

For the registered compact representation, a lowest diagram must have
$$
t=(7-s,4-s,4-s,2^s).
$$
Only $s=0,1,2$ are partitions. Before imposing the lowest conditions we branch from $(7-s,4-s,4-s)$ with two vertical strips and subtract the $(s+1,s-1)$ dotted multiplicity from $(s,s)$. These are multiplicity dimensions per flavour highest weight.

| $2J_L$ | $s$ | $Y$ | cochains | incoming rank | outgoing rank | $H(Q_0)$ | stable | lowest | stable lowest |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|6|0|9|1372|294|1073|5|5|0|0|
|6|1|8|12931|2855|10076|0|0|0|0|
|6|2|7|21239|3798|17184|257|257|1|1|
|6|3|6|6795|1266|5529|0|0|0|0|
|6|4|5|388|38|344|6|6|0|0|
|5|0|10|2896|1073|1822|1|0|1|0|
|5|1|9|28311|10076|18003|232|232|13|13|
|5|2|8|49328|17184|32144|0|0|0|0|
|5|3|7|18919|5529|13063|327|327|0|0|
|5|4|6|1169|344|825|0|0|0|0|
|4|0|11|3371|1822|1548|1|1|0|0|
|4|1|10|34430|18003|16427|0|0|0|0|
|4|2|9|63983|32144|31230|609|609|8|8|
|4|3|8|26400|13063|13337|0|0|0|0|
|4|4|7|1896|825|1037|34|33|0|0|

[review.py](review.py) instead starts from 172270 native rows. It multiplies by both compact Weyl denominators, divides out the two polynomial and three exterior translations, then divides by the six odd substitution factors. For a requested lowest weight with third flavour degree at least two, only diagrams containing the $3$ by $2$ rectangle can enter this last inversion. To see this, before compact subtraction a diagram without the rectangle might have such a weight. After compact subtraction its flavour partition is contained in $t$ and hence has third part at most one. Multiplication by a symmetric polynomial in inverse flavour variables cannot increase this last part. The rectangle character factors into its two compact characters times the six factors $1+z_{\dot\alpha}/x_i$, with $x_i$ the flavour fugacities and $z_{\dot\alpha}$ the dotted fugacities. The script expands their inverses to the required dotted weights. The missing one-row translations affect only hooks with third part at most one. For the remaining two compact rows with $s=3,4$ the partition test above applies. The separate expansion of the two excess modules and their descendants agrees in every native coordinate through 30, with 201 nonzero excess blocks of total dimension 441.

## Full superconformal primaries

Let $v$ be any physical lowest harmonic vector of the channel constructed in [WARD.md](WARD.md). It is a conformal primary. The $K$ generators commuting with $\Delta$ kill it by the lowest equations. The other two lower $\Delta$ and hence kill it by positivity. The full superconformal primary is $S_4^+v$. Indeed $Q^4_+v=0$ by the bound and
$$
Q^4_+ S_4^+v=\tfrac12(E+2J_L-R_1-R_2-R_3)v=2J_L v,\qquad
\langle S_4^+v\mid S_4^+w\rangle=2J_L\langle v\mid w\rangle .
$$
Every other $S$ either lowers $\Delta$, kills $v$ by harmonicity or is a centralizer lowering. Commuting it through $S_4^+$ gives zero or $K$ on $v$. The square of $S_4^+$ vanishes. Left and internal raising give zero by the corresponding lowering and highest-weight equations on $v$. This checks primarity without assigning the full superconformal-primary condition to a spinful harmonic vector.

| Position | $(E;R_1,R_2,R_3;J_L,J_R)$ on $v$ | Same charges on $S_4^+v$ | Multiplicity |
|---|---|---|---:|
| Incoming | $(12;4,1,1;3,0)$ | $(23/2;7/2,1/2,1/2;5/2,0)$ | 1 |
| Source | $(25/2;9/2,3/2,3/2;5/2,0)$ | $(12;4,1,1;2,0)$ | 14 |
| Outgoing | $(13;5,2,2;2,0)$ | $(25/2;9/2,3/2,3/2;3/2,0)$ | 8 |

The remaining flavour components are obtained by applying the $1\to2$ and $1\to3$ generators $i$ and $l$ times respectively, $i,l\ge0$, $i+l\le3$. Their ten weights are distinct. The repeated, undivided operations give the same multiplicity Gram multiplied by $3!\,i!\,l!/(3-i-l)!$, from the symmetric cube of the fundamental representation. Different weights pair to zero.
