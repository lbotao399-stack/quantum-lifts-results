# The first coefficient on the ideal at level 38

[Dimension argument](README.md#the-odd-correction) · [Integer data](vectors.txt.gz) · [Transfer](transfer.py) · [Boundary test](boundaries.py)

We prove that $[Q_1]:H^{16}(I)_{JCCB}\to H^{16}(I)_{IBBBB}$ is nonzero over the rationals. Use the dual calculation, starting at $IBBBB=(9,2,2,2,2)$ and ending at $JCCB=(10,3,3,2)$. The endpoint sign twist, cut $\delta$, join $\mu$, scalar shift $U$ and total differential $D=\mu+\delta$ modulo $U$ are those of the [ten-edge resolution](../../../mixed/orthogonal/README.md#an-identity-of-dual-cochains). Use the [polynomial section](../../../mixed/orthogonal/SECTION.md) setting the first three singleton vectors to the coordinate frame and the others to zero.

The file has seven records. Each starts with a tag and a count, followed by coefficients and factors in the section format. The first is a polynomial $X$ on eleven paths with one odd end, at length seventeen before undoing the resolution shift. The next five are the possible one-hook transgression inputs at $JCCB$. The last is a linear functional on the section at twelve paths, read modulo 251. Missing entries have value zero.

## Computing the transpose

The 20,984 terms of $X$ obey the weight, raising, polynomiality and four reverse-shift equations over $\mathbb Q$. All paths are symmetric in their singles, so $\mu X=0$. The verifier checks $\delta X=0$ modulo $U$. By exactness of opening, take $P$ with ten paths and $\delta P=X$ modulo $U$. Then $\mu P$ is an ordinary identity cocycle of length sixteen.

For the lifted transpose $q$ of $Q_1$, select both occurrences of the fifth label and insert the alternating triple on the first three labels. This is the highest component through $(9,2,2,2)$ with nonzero coupling at both steps. The [endpoint overlap proof](../../../mixed/orthogonal/ACTION.md#joining-at-a-selected-letter) applies with seventeen singles. The four choices of ends, the coefficient 9 on a retained edge and the endpoint transposition sum of content 8 are unchanged. There are 45 path and circle profiles. The calculation checks
$$
 45\binom{17}{2}=6120,\qquad 45\binom{17}{3}=30600
$$
choices for the two marked sites and for their overlaps with one spectator. As the last two rows are equal, the grouped terms with a fourth-label spectator vanish by raising that label to the fifth in the coefficient test.

This gives $\mu qP+q\mu P=KX$ and $\delta qP=-qX$ modulo $U$, where $K$ is the [two-end contraction](../../../mixed/orthogonal/ACTION.md#joining-at-a-selected-letter). Use the [triple homotopy](../../../mixed/orthogonal/ACTION.md#inverting-the-join-on-the-triple) to solve $\mu H_0=KX$. Its active triple is on a path. With $Y=qX+\delta H_0$ this gives
$$
 q\mu P=-Y+D(H_0-qP),\qquad \mu Y=\delta Y=0\pmod U .
$$
For the part with the double on an open path, apply the [bar contraction](../../../mixed/orthogonal/ACTION.md#inverting-the-join-on-the-double) $H$. Thus the corresponding cohomology class is represented on twelve symmetric paths by $JY=\operatorname{Sym}\delta HY$. Indeed $-Y=\delta HY-DHY$ when $\mu HY=Y$. Only cuts separating the two expanded slots survive. The local checks include the contraction through eight singles and the 21 positions of a triple with up to five other singles. All operations on paths commute with the endpoint shifts in the quotient.

## The circle terms

The previous length-fourteen calculation used only open factors in $X$. Here scalar circles of length two occur. The final functional ignores all terms containing a scalar circle or the scalar component of a mixed path of even length. This projection commutes with passage to the section. Such factors stay in the discarded subspace under $\delta$ and $U$. Indeed the cut of a scalar circle of length $k$ is $-4k$ times that mixed component, which is killed by both operations. This follows by $\delta^2=0$, $U\delta=-\delta U$ and $U$ killing a circle.

Before fixing the singleton frame [transfer.py](transfer.py) checks all 357 possible active types. When both selected labels are on one factor, the operation interacting with any single spectator is computed on the pair minus the operation on the selected factor alone. No term uses two such spectators. Every triple contribution occurs on open factors. Every output with an active closed component comes from acting on one or two circles alone. The active output is a **single** circle of length two or four containing the entire alternating triple and one double. Inactive circles remain spectators.

The closed contribution is join closed in the sum. The open terms cannot create a positive-excess circle under the join, and all spectator factors are already symmetric. For each active length we may therefore take a primitive on that circle alone. In detail, with one double the only [cyclic join cohomology](../../../../so11_window_20261220/RESOLUTION.md#joining-letters) on a circle of length $k$ is the hook $(k,1)$. The projection of the active part to this two-row representation is zero because the three alternating slots lie on that circle. This argument holds with arbitrary other letters and with the endpoint quotient tensored in. Split the join equivariantly on the active circle, retaining its alternating triple. A cut there gives a single symmetric path with the three alternating slots, hence zero. A cut elsewhere leaves a closed circle. This justifies dropping the closed part in the projected calculation. It does not require each labelled unsummed expression to be a cycle.

After differentiating the missing singleton variables by the [highest identities](../../../mixed/orthogonal/SECTION.md#derivatives-and-cuts) there are 285 active types and 115,142 selections with their spectators. The projected representative has 211,004 terms. All retained denominators are units at 251. Its value on the row of 59,381 entries is **one** modulo 251.

## Testing every boundary

At twelve paths and closed excess zero a total boundary comes from the following terms.

* The cut from eleven paths with one odd end.
* The shift $U$ on twelve paths with one odd end, to account for the choice of representative.
* The transgressions of the closed one-hook coefficients at ten paths.

Indeed the total source has $p+q=1$. The one-hook coefficient must itself be cut closed modulo the shift since the output has no hook. Its five possibilities are the ones in the [dimension table](README.md#bounds-from-opened-edges). The five supplied polynomials have $18,116,56,396,250$ terms respectively. The tests verify their weights, highest equations, polynomiality, zero total symmetrization, cut closure and independence modulo 251. They fill the bound at the prime. Each hook transgression pairs to zero. For hook lengths two and four the polarization in [the marking calculation](MARKS.md) is also checked against the labelled-word implementation.

For the first two bullets we can restrict to the highest multiplicity space. The maps are equivariant and the Taylor tensor degree is 18, less than 251. The projection to the highest copy splits over the localized rationals by the symmetric group idempotents. In particular the section of a modular highest vector obeys the [necessary equations](../../../mixed/orthogonal/SECTION.md#why-restriction-to-three-singleton-vectors-is-exact), which follow directly from the finite root strings.

After dropping the factors specified above, the source has a single mixed path. Enumerate its possible length, all other nonsingleton lengths, the Taylor multisets and the endpoint components. Require the weight and the sign stabilizer. Impose only the two simple-root equations with indices 1 and 2 starting at zero. In particular, the other highest equation and the reverse-shift equations are **not** used to decrease the test domain. The cut kills missing singletons. For the shift, their derivatives are included.

| Source paths | Profiles | Monomials | Dimension after two equations | Row residual |
|---|---:|---:|---:|---:|
| 11 | 71 | 378,091 | 31,210 | 0 |
| 12 | 49 | 121,297 | 11,784 | 0 |

[boundaries.py](boundaries.py) evaluates the tested row after the cut or shift on every raw monomial. On shift inputs it includes the singleton derivatives from weight, raising and rotation by the linear formula `dx`. This formula is valid on the actual highest subspace. Its extension to the larger raw space is used only for row reduction. In each profile the resulting row reduces to zero against the two equation matrices. This proves annihilation on the whole required domain, regardless of whether individual modular solutions lift.

## Returning to characteristic zero

The [dimension proof](README.md#four-first-state-images) gives $\dim H^{17}(I)_{JCCB}=5$ over the rationals, with the same upper bound at 251. The two adjacent ranks in the free localized resolution therefore equal their residue-field ranks separately. In particular the image entering length sixteen in the dual from length seventeen is saturated at 251. A rational boundary in its localized ambient module would reduce to a boundary at the prime. The nonzero row evaluation excludes this. Equivalently one may clear denominators using the unit pivots of the incoming map before reducing. For clarity, an integral highest section determines a polynomial over the localized ring whenever the rational extension is polynomial. Otherwise multiply by the smallest positive power of 251 making the extension integral. Its nonzero reduction would have zero section, impossible on the dense orbit over the algebraic closure of the residue field. The local contractions and symmetric projections have unit denominators, and the active circle splitting can be taken in the localized resolution. Thus the resulting representative is in that localized module. This proves nonvanishing over $\mathbb Q$.
