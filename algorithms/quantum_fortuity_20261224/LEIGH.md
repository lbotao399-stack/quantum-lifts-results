# A class which becomes a flavour-current product

[Rank dependence](TRACE.md) · [Level 18](BIRTH.md) · [Sum of cubes](FERMAT.md) · [Product relations at every rank](COLOURS.md) · [Polynomial identities](CUBIC.md) · [Initial states](DIRECTIONS.md) · [Two-loop product relation](RELATION.md) · [Deformation orders](ARCS.md) · [Exact counts](leigh.py) · [Operator](cayley.py) · [Checks](receipt.txt)

In four-dimensional $\mathcal N=1$ Leigh–Strassler theory take $X,Y,Z$ to be the adjoint scalars $\gamma^1,\gamma^2,\gamma^3$, with the defining trace. Use the superpotential of [Li, Liu and Chang, (2.27)](https://arxiv.org/abs/2611.24160)
$$
 \bar W=\operatorname{Tr}(XYZ-qXZY)+\frac h3\operatorname{Tr}(X^3+Y^3+Z^3).
$$
At four colours the [explicit operator $U_+$](CUBIC.md) is closed to all orders. Its radial energy and spin weights are $(E,J_L,J_R)=(5,1/2,1/2)$, at level $j=2(E+J_L)=11$. It has the following property over the Laurent field of the ordered complex.
$$
 \begin{aligned}
 [U_+]\text{ lies outside the regular-in-colour families}
 &\quad\Longleftrightarrow\quad
 h\big((1-q)^3+h^3\big)\ne0\\
 &\quad\Longleftrightarrow\quad
 [U_+]\text{ lies outside all proper products and translations}.
 \end{aligned}
$$
A proper product uses at least two positive-level closed factors. The first test concerns the [universal trace complex](TRACE.md). The second includes divisions by the loop parameter. Neither test requires a choice of single-trace generators. The equivalence is for this operator.

For commuting scalar variables the cubic is $(1-q)XYZ+h(X^3+Y^3+Z^3)/3$. The displayed condition means that its gradient has no common nonzero zero. At $h=0$ a flavour rotation of $Y$ opposite to $Z$ is restored. Its current appears explicitly in $U_+$. On the other three lines two off-diagonal currents play the same role. At $q=1,h=0$ this representative is zero. At every other point of the singular locus it is a **nonzero** product modulo translations. The [calculation](CUBIC.md#restored-currents) shows exactly how the same polynomial changes its status.

## Why four colours are exceptional

Keep $q$ fixed. On the line $h=0$ take the two traceless diagonal flavour currents $\operatorname{Tr}(YB-ZC)$ and $\operatorname{Tr}(2XA-YB-ZC)$, with trace-dual matter fermions as in [the coefficient table](CUBIC.md). Multiply each by $\operatorname{Tr}(XL)$, where $L=\partial_{+\dot+}c$ is the differentiated ghost and the physical gaugino is represented by $-L/2$, using the actual marked product. Both factors in each product are quantum closed, since the current anomalies cancel by the zero sum of the three flavour coefficients.

Vary the **superpotential** parameter $h$, keeping the loop variable $\hbar$ independent. The first obstruction to continuing the product is the class of the derivative of the differential on the original cycle. Its undotted-minus component, with the odd factor $L$ written first, is
$$
 \operatorname{Tr}(XL)\big(\operatorname{Tr}Y^3-\operatorname{Tr}Z^3\big),
 \qquad
 \operatorname{Tr}(XL)\big(2\operatorname{Tr}X^3-\operatorname{Tr}Y^3-\operatorname{Tr}Z^3\big).
$$
The sign uses the odd Leibniz rule and $Q_0 A=-F_X^\circ$, where the circle removes the trace. Neither a higher loop term nor a correction to the product can change this row. The ranks on this two-dimensional space in quantum cohomology are

| Fixed $q$ | 3 colours | 4 colours | at least 5 colours |
|---|---:|---:|---:|
| $q\ne1$ | 2 | **1** | 2 |
| $q=1$ | 2 | 2 | 2 |

For the lower bounds use commuting scalar matrices with traceless projected $F$ terms zero. Set all other letters to zero except $L$, stripping off its common odd variable. All incoming terms vanish. Taking $X=L=\operatorname{diag}(1,1,-2)$ padded by zeros and $Y=Z=0$ gives $(0,-72)$ in every dimension. For the first column in the pair of obstruction polynomials use the following further evaluations.

* At three colours take $X=\operatorname{diag}(1,\omega,\omega^2)$ and $Y=L=X^{-1}$ with $\omega$ a primitive cube root of unity, $Z=0$. The only potentially nonzero $F$ term is a scalar matrix. The first value is $9$.
* At five or more colours take $X=L=\operatorname{diag}(1,-1)$ and $Y=\operatorname{diag}(1,1,-2)$ on disjoint blocks, $Z=0$. The first value is $-12$.
* At four colours and $q=1$ take $X=L=\operatorname{diag}(1,-1,0,0)$ and $Y=\operatorname{diag}(1,1,-2,0)$, $Z=0$. The first value is $-12$.

For four colours at $q\ne1$ the first product continues to **every** order in $h$. At $h=0$ the [explicit identity](CUBIC.md#restored-currents) expresses $U_+$ as $2i(1-q)^3$ times this product plus scalar products with derivatives, a translation and a boundary. All these other terms continue. Subtract their continuations and divide by the nonzero constant. The diagonal two-block test in that identity also shows independence of the protected product from scalar translations. [cayley.py](cayley.py) checks the two ranks by integer elimination at $q=1$ and at the rational point below.

The flavour current by itself is obstructed for every $N\ge3$, as is seen on $Y=\operatorname{diag}(1,1,-2)$ alone. At four colours its product can continue without the factor, and for $h((1-q)^3+h^3)\ne0$ this continuation is primitive. The same formal deformation in other dimensions loses that product. This gives a finite-rank mechanism for fortuity in the absence of the Yang–Mills half-BPS generating multiplets.

## Counting the full spin sector

Use the grading of [§2.3.4](https://arxiv.org/abs/2611.24160). The three scalar weights $\theta_i$ count the corresponding slots, complementary fermions carry the two other slots, $b$ carries all three and the ghost carries none. Their total is $\Theta$, the discrete charge is $c=\theta_2+2\theta_3\bmod3$, $n_+,n_-$ count dotted derivatives and the subscript counts the number of letters $Y$ in a sector label. The symbol $Y$ in a trace still denotes the second scalar. At order $r$ the differential acts by
$$
 (\Theta,c;n_+,n_-)_{Y}
 \longrightarrow
 (\Theta-3r,c;n_++r,n_-+r)_{Y+1-r}.
$$
The marked product at order $r$ shifts the sum of its input labels by $(-3r,0;r,r)_{-r}$. This follows by counting the cubic vertices and internal contractions. In particular its positive terms cannot reach a row with zero minus dots.

Use the exact parameters $\rho=12345/678,\ h_e=4321/97$ and $q=(1-\rho)/(1+\rho),\ h=h_e/(1+\rho)$ for all numerical dimensions below. Cyclic flavour permutation changes $c$ by $\Theta$ modulo three. All rows used here have $\Theta=1\bmod 3$, so every entry below is **per discrete charge**, with three cyclic copies.

At $(4,0;1,0)_4$ [leigh.py](leigh.py) gives the following rational ranks. The last two columns are dimensions of spans in classical cohomology.

| Colours | Cochains | Incoming | Outgoing | Cohomology | Proper products | With translations |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 71 | 27 | 36 | 8 | 8 | 8 |
| 4 | 87 | 27 | 46 | 14 | 12 | 13 |
| at least 5 | 87 | 27 | 47 | 13 | 12 | 13 |

The translation parents are scalar words of length four. The product factors are scalar bilinears and their derivatives. They are closed universally, and the usual simultaneous translation commutes with the full differential. The remaining column at four colours is $U_+$. There is no incoming positive shift. No Laurent combination can enlarge the product and translation span on this row. Indeed a factor contributing there has zero minus count. At total length four both factors have length two. Even a leading cancellation leaves that row in the same classical span after division, since no positive term reaches it.

The only remaining spin-half row at these charges is $(1,0;2,1)_3$. Its dimension is $1-0=1$ after subtracting the $(3,0)$ magnetic weight in dotted counts. It is generated by the plus translation of $\operatorname{Tr}(X\,\partial_{+\dot-}c\,\partial_{+\dot+}c)$, where $c$ inside an operator is the zero-form ghost. This cycle is universal. Its row uses only one scalar slot, so its classical computation is independent of $q,h$. At the stated rational point the possible incoming first source $(4,0;1,0)_3$ has dimension zero. This proves completeness for the spin-half sector. The counts with descendants retained are $9,15,14$ for three, four and at least five colours respectively.

## The level-14 comparison

The charge $(E,J_L,J_R)=(6,1,0)$ with total internal charge four has three rows for right spin zero,
$$
 (7,0;0,0)_5,\qquad (4,0;1,1)_4,\qquad (1,0;2,2)_3 .
$$
For an integral right spin, subtract the magnetic weight one from weight zero. The table gives the two magnetic counts in parentheses and the total number of singlets in the last column.

| Colours | First row | Middle row | Middle proper products | Last row | Classical singlets |
|---|---:|---:|---:|---:|---:|
| 3 | $257-67-185=5$ | $(22,16)$ | $(22,16)$ | $(1,1)$ | 11 |
| 4 | $349-74-275=0$ | $(29,22)$ | $(26,20)$ | $(1,1)$ | 7 |
| at least 5 | $364-74-290=0$ | $(27,21)$ | $(26,20)$ | $(1,1)$ | 6 |

The first column after the colour uses cochains minus incoming and outgoing ranks. The classical incoming sources $(7,0;0,0)_4$ and $(4,0;1,1)_3$ have zero cohomology. No other row can send a positive differential into the singlets. The second target $(1,0;2,2)_4$ has four magnetic classes at zero and two at one, all spanned by ordinary length-two products.

### Six products that survive

Five independent singlets are obtained using one dot on each of two scalar bilinears. The sixth uses the unique length-two cycle $T_+$ of $(3,0;1,0)_2$ and $\operatorname{Tr}(X\partial_{+\dot-}c)$, antisymmetrizing dotted indices. Here $T_+$ denotes the cohomological stress current. One can verify its survival directly.

Its first target $(0,0;2,1)_2$ is a line with no classical incoming words. Multiplying that line by $\operatorname{Tr}(X\partial_{+\dot-}c)$ is injective at three colours. It gives one of the four independent product columns at $(1,0;2,2)_4$. At three colours the [earlier rational test](../../certificates/exact_runs_2026-11-12/LS_P14_exact.log) gives
$$
 \dim\big(\operatorname{im}Q_0+Q_1\ker Q_0\big)=12=\dim\operatorname{im}Q_0
$$
in this target, with the kernel taken on the whole first-correction sector. Thus the first differential on the unsymmetrized product is zero. It is a derivation on classical cohomology by the marked identity. The one-slot factor has no outgoing term. This proves $d_1 T_+=0$ there. For any number of colours the only two-output term on $T_+$ must emit two ghost jets. Each vertex is therefore a gauge vertex. The two colour brackets close on a single adjoint Casimir, common to all terms of the length-two cycle. Its relative coefficients are independent of the dimension since every trace-projection term gives a singleton. Thus the same cancellation holds before finite trace identities at every rank. No higher target exists.

All six singlets are consequently regular-in-colour products. Their ordinary ranks already equal the entire singlet multiplicity in the middle row of the universal complex. The first and last universal rows are empty in cohomology. The classical scaling in [TRACE.md](TRACE.md#a-failure-of-naive-deletion) proves these statements also at the specialized colour parameter. Subtracting the six lifts order by order proves that the universal singlet image has exactly dimension six after allowing Laurent coefficients.

### Three colours

The two-loop lift of $P_{14}$ is the result of [Li, Liu and Chang, (2.28)](https://arxiv.org/abs/2611.24160), with its [rational witness](../../certificates/ls_su3_P14_d2_cert.json.gz). In that first row
$$
 5\xrightarrow{\operatorname{rank}d_1=3}2
  \xrightarrow{\operatorname{rank}d_2=1}1,
 \qquad Q_2O_0=0,\quad Q_0O_1=-Q_1O_0,\quad [Q_1O_1]\ne0 .
$$
The new count with all rows at the source charges is therefore
$$
 11\longrightarrow8\longrightarrow7=6+1.
$$
The extra survivor is primitive. No translation reaches its undotted term. For a proper product the only length split is $2+3$. If the length-two factor has $\Theta=2,3,4$, the necessary cohomology vanishes respectively at $(\Theta,Y)=(5,3),(3,2),(4,2)$ with zero dots, for every discrete charge. These are all possibilities since each undotted letter uses a slot. No positive shift can supply the missing term even with Laurent coefficients. The same vanishing excludes a product gain in the middle row from a longer word. Thus the surviving undotted class is outside both tests, independently of its choice of completion.

### Four colours and above

At four colours the seventh singlet is
$$
 \partial_{+\dot-} U_+ - \partial_{+\dot+} U_- ,
$$
where $U_-$ interchanges the two dots. Its universal variation is the same antisymmetric derivative of the [nonzero trace identity](CUBIC.md). The differentiated ghost terms cancel. The trace with $\partial_{+\dot+}c$, $\partial_{+\dot-}X$ and three $Y$'s has nonzero coefficient. There is no length-four trace identity, and the first row at length five has zero classical cohomology. The rational product rank at magnetic weight zero increases from 26 to 27 on adjoining this derivative. It survives outside the universal image and outside proper products. **It is a descendant.** For at least five colours only the six products remain.

Thus the two theories have seven quantum singlets and one outside coset each, with different origins. Only the three-colour singlet supplies a new generator at this charge. The counts concern the ordered formal complex, with no assumption about a physical rank-changing map or the whole conformal manifold.

## Replay

Use [leigh.py](leigh.py) and [cayley.py](cayley.py). Traces are graded cyclic and odd trace factors anticommute. The code polarizes the letters, groups permutations agreeing outside each set of $N+1$ slots and antisymmetrizes on that set. These generate all defining trace identities by the kernel theorem for the symmetric-group action on tensor powers. Projecting to traceless matrices drops singleton cycles. Taking graded coinvariants of repeated letters is exact in characteristic zero. Both incoming and outgoing ranks are computed with these identities imposed, by clearing denominators separately in each column and using integer matrices. The programme checks the old certificate's two equal nonzero pairings and dimensions against the exact log. An independent [ordered triangle calculation](RELATION.md#how-to-check-the-matrices) rebuilds the obstruction from trace words, including the first-image test on the full middle row. [couplings.py](couplings.py) also identifies its product target and checks the polynomial certificates across the coupling plane.
