# All lower images in the SO(19) terminal singlet at scalar degree two

For the original $p=10$ chain the target of the third equation has weight $(8,8;2,2,2)$ and 22 first jets. Work in the scalar and dotted singlets. The stated earlier images into this target start at scalar grades three and four. Compact-group averaging is exact and commutes with the differential. Thus a nonzero singlet pairing is conclusive after testing these complete singlet channels.

The [whole-weight bound and path presentation](../higher_lifts_20261211/ORDERED_RELATION_PROOF.md) give **no** finite terminal identities at grades 0 to 3. At grade 4 there are 56 ordered recipes with rank three. A rank-three calculation on ordered words alone cannot exclude a second differential from a linear combination that was lost in ordering. Here the same dependencies hold already **modulo classical derivatives of finite relations**.

## Paths

At terminal grade four, lift everything to stable traces. Let $I$ be the space of terminal finite identities. Let $J$ be the space of finite identities with one second jet at the preceding letter number. We show
$$
 \ker(\pi:I\longrightarrow\text{ordered traces})=Q_0 J
$$
in this channel. The inclusion from right to left follows from ordering. Inside a single open path any adjacent graded exchange can be made modulo $Q_0J$: merge that pair to its native second jet inside the determinant. This is a finite identity with the same determinant endpoints, and its derivative is the difference. The same argument handles a closed component. An equal odd pair is the variation of the corresponding divided second jet. Thus the path-sorting reduction in the cited presentation holds in $I/Q_0J$, before sorting different paths through one another. Its scalar-tensor completeness argument takes only linear combinations of the path tensors, so also holds here.

The remaining eight patterns are listed in the original order. Keep one row from each in the tuple
$$
 (R_1,R_9,R_{18},R_{29},R_{38},R_{45},R_{54},R_{55}).
$$
The first six patterns have nine raw rows each. Conjugation on the auxiliary traceless matrices is the three-dimensional orthogonal action for the form $\operatorname{tr}_2(XY)/2$. A full exterior triple of markers is invariant. Two remaining markers identify with a dual slot via the exterior volume, with the sign of the omitted position. The two free slots therefore have just one invariant pairing. In the $H,E,F$ order the inverse form has entries $1$ at $HH$ and $2$ at $EF,FE$. Each omission contributes $(-1)^i$ for zero-based omitted position $i$. For the first pattern the reference row has factor $-2$. The sixth pattern has one slot of each type and uses the identity matrix. This gives the nine multipliers in each pattern directly. [Exact comparison for all 56 rows](congruences.py)

## Five congruences

Use the notation of [the first image](FIRST.md), with $K=LM$ within a sorted path. Write $U_i$ for the linear combination of the three scalars with coefficients in column $i$ of $X$, where the auxiliary columns are ordered $H,E,F$. Denote the two odd-marker triples by $\eta,\xi$. For the following variations only, add auxiliary path variables to the original matrix inside the logarithm at $v=1$:
$$
 2s U_H^2\,1_2+2\alpha L U_H\,1_2+2\beta M U_H\,1_2
       +6c H K U_H .
$$
Here $\alpha,\beta$ are odd and placed after the six single markers in that order. The factors count the native signed permutations inside a marked path. For a component $c$ with general two indices, the first selects the scalar combination and the second selects the auxiliary matrix. The marked mixed path is $\partial_t$ on the generating series, followed by extraction of $t^2$. Two separately marked paths give $\partial_t^2$.

Denote the full matrix by $A$ and use the transpose relative to the product of the auxiliary alternating form and the colour symmetric form, denoted by a dagger here. For an even matrix $Y$ the infinitesimal congruence
$$
 \delta A=Y^\dagger A+A Y,\qquad \delta P=\operatorname{Tr}_{2N}(Y) P
$$
follows by differentiating the half trace-log. This identity holds in stable traces. In the extracted equations every changed path is in a coefficient of Pfaffian degree 20 or 21, so every internal interchange used to simplify it is in $Q_0J$. No replacement of products on different paths is used.

Take $Y=H\,\zeta L$ or $H\,\zeta M$ for one auxiliary odd parameter $\zeta$ placed on the left. Both traces vanish. The terms needed from the two variations, with left derivatives and $\zeta$ removed, are
$$
\begin{aligned}
 0&=(2\partial_{\eta_H}+\partial_\alpha-\xi_H\partial_t
                  -\tfrac23\beta\partial_c)P,\\
 0&=(2\partial_{\xi_H}+\partial_\beta+\eta_H\partial_t
                  +\tfrac23\alpha\partial_c)P .
\end{aligned}
$$
Only the displayed auxiliary components are varied. The two equations use $\{H,E\}=\{H,F\}=0$, $H^2=1$ and the zero of a repeated gaugino. For example the $\beta$ term in the first variation is $-4\zeta\beta H K U_H$. Terms with $s,c$ still present are immaterial since these variables are set to zero. Apply the common scalar determinant derivative of order four throughout.

* Differentiate the first equation once in $t$ and retain all single markers except $\eta_H$. The coefficient with both $H$ markers absent is $R_8=-R_1/2$. The resulting equation is $2R_{54}-R_{29}+R_1/2=0$.
* In the second equation omit $\xi_H$ instead. This gives $-2R_{54}-R_{38}-R_1/2=0$.
* Retain all single markers and $\beta$ in the first equation. This gives $R_{18}+R_{38}-2R_{45}/3=0$.

For $Y=1_2 K$ the trace is $2S$. The identity path gives $\partial_t$ and the three scalar directions give one third of each of the three diagonal $c$ insertions. Their extracted coefficients are equal. The closed row uses the original reversed orientation $-S$. Thus
$$
 R_{54}+R_{45}+2 R_{55}=0.
$$

Finally take $Y=H U_H$ with trace zero. The identity term scales the $H$ column twice, giving $2\cdot4$ on the determinant. The other insertions are $\partial_s$, $\eta_H\partial_\alpha$, $\xi_H\partial_\beta$ and $(2/3)t\partial_c$. Apply one $\partial_t$ and take the coefficient of $t^2$ with all six single markers. The signs from the two odd derivatives are opposite. This gives
$$
 8R_{54}+R_9-R_{29}+R_{38}+2R_{45}=0.
$$

The five equations have rank five, leaving at most three independent rows already in $I/Q_0J$. Ordering has determinant $-1692057600000$ on the old three-column minor of rows $1,9,18$. It follows that $\dim(I/Q_0J)=3$ and its ordering is injective. This argument retains all dependencies among the 56 recipes. It does not identify their rank with the rank of the original 195-to-81 map.

## Consequence

A finite leading cycle at grade four has a stable lift with derivative in $I$ and zero ordered derivative. Subtracting the finite identity in $J$ just found makes it a stable cycle. Its first residual, if zero modulo boundaries at finite colour, is already a stable boundary since there are no terminal relations at grade three. The grade-three one-step problem also lifts directly. Thus the full earlier-image test for a grade-two functional reduces to the stable one. The [trace functional](THIRD.md) annihilates stable boundaries and their continuations through the necessary orders. A change of first or second correction in the original chain cannot affect its pairing.
