# Physical partners through level 33

[First maps](FIRST.md) · [Magnetic spaces](data/physical-magnetic.csv.gz) · [Compact spaces](data/physical-compact.csv.gz) · [All partner shifts](data/partners.csv) · [Replay](receipt.txt)

Use $Q=Q^4_-$ and the [rank-four weak-cusp hypotheses](../so9_sp4_window_20261221/PHYSICAL.md) on the finite harmonic graphs, including the renormalized current, gauge Ward identities, separated short insertions and leading centralizer actions. Apply them at the two weak ends separately.

## The first loss

The term linear in the Yang–Mills coupling $g_{\rm YM}$ is $Q_0/(4\pi)$. On the classical harmonic graph the order-two current has maximal shift one in each dotted count. By [the current comparison](../orthogonal_current_20261220/PHYSICAL.md#operator-comparison), its two orthogonal initial coefficients on the same projections as [the first maps](FIRST.md) are
$$
-\frac{i}{64\pi^2}(-84)=\frac{21i}{16\pi^2},
\qquad -\frac{i}{64\pi^2}(-30)=\frac{15i}{32\pi^2},
\qquad i^2=-1 .
$$
The first matrix intertwines the free centralizer actions and multiplication by each separated short insertion on the complete harmonic graph. The latter follows by projecting the insertion between the two spectral subspaces. Corrections to the insertion multiply zero lower graph coefficients, as in [the first-current proof](../so7_sp3_window_20261221/PHYSICAL.md#the-first-current-on-all-sources). Thus the projected products and translations in the formal lower bounds give physical lower bounds as well.

A negative shift at this order would require one input and three outputs. The total right spin drops by at least one, which excludes the term. At zero shift the orthogonal destination has odd length and vanishes through 33. The symplectic zero-shift targets all inject on the diagonal whenever nonempty. The only positive-shift symplectic exceptions to emptiness are the two in [the rank proof](FIRST.md#upper-bounds), excluded respectively by diagonal injectivity and translation. The separated insertions kill the stable sources. Positivity therefore removes $2\cdot76\,260$ dimensions on the orthogonal side and none on the symplectic side.

## All later shifts

Take the lowest level with a residual action. The first coefficient kills stable columns and intertwines the limiting centralizer actions. In the [diagonal obstruction](../so9_sp4_window_20261221/PHYSICAL.md#diagonal-obstruction), localization at the four nonzero plane eigenvalues and their distinct squares kills the classical quotient by stable products. At fixed transverse cost the rank at added scalar degree $24m$ is bounded by a finite sum of quadratics in $m$. Separated multiplication of any nonzero diagonal image by the degree-$24m$ trace monomials gives $\binom{m+3}{3}$ independent columns through that same shifted rank. Taking a sufficiently large fixed $m$ excludes such an image. This uses the first separated test on the initial shifted harmonic graph and the second test on the proposed image. It requires no count of survivors beyond the window.

For the remaining targets use the [full centralizer test](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts). For the transposed diagram $t$ and length $Y$ an integral shift $s$ sends $Y$ to $Y+1-s$. It subtracts $s$ from each of the first three rows and inserts $s$ twos in the tail. A negative shift removes that many twos. [The program](channels.py) independently indexes every diagram at the four conserved highest charges $2R_i+2J_L$ and $2J_R$, and matches the adjacent $2J_L-1$ space against the resulting list. All earlier first hits are removed.

| Test | Count |
|---|---:|
| Sources by group, diagram and length outside the leading stable span | 30 |
| Allowed shifts including zero and negative shifts | 77 |
| Nonempty final targets | 37 |
| Full rank on four planes | 36 |

The one remaining arrow is $GCCB_{11}\to FBBBB_{11}$ at $Sp(4)$. The source is a second translation of $GBBB_{11}$, whose nonempty targets all inject on the diagonal. At the lowest residual level the leading charge on a translate equals, up to its graded sign, the translated leading charge at lower level. It is zero. This excludes all remaining maps under the stated assumptions.

## Two compact tests

Here $J_L,J_R$ are the left and right spins and $R_i$ the three flavour charges in the [physical table](data/physical.csv.gz). At $(2R_1+2J_L,2R_2+2J_L,2R_3+2J_L,2J_R)=(16,8,8,2)$ the length-twelve type $GCCAA$ contributes an extra copy on each side. At $(11,11,11,1)$ the leading product ranks reverse. The full compact multiplicities are

| $j$ | $2J_L$ | Orthogonal classical | Incoming | Outgoing | Orthogonal final | Symplectic classical and final |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 4 | 4,820 | 0 | 2 | 4,818 | 4,818 |
| 32 | 3 | 3,426 | 2 | 22 | 3,402 | 3,402 |
| 32 | 2 | 2,023 | 22 | 17 | 1,984 | 1,984 |
| 33 | 3 | 1,078 | 8 | 27 | 1,043 | 1,043 |
| 33 | 2 | 448 | 27 | 14 | 407 | 407 |
| 33 | 1 | 86 | 14 | 0 | 72 | 72 |

For the first nonzero instanton or anti-instanton coefficient use the [ordered sector and dressing hypotheses](../instanton_current_20261220/DRESSINGS.md#the-coefficient-test). Its leading matrix obeys the same tests, so it also vanishes. For actual weak rays one additionally needs the [spectral and separated limits](../so7_sp3_window_20261221/PHYSICAL.md#nonperturbative-scope) on the finitely many shifted graphs. Under these hypotheses a sequence of nonzero residual matrices divided by their norms has a nonzero limiting matrix satisfying the same tests, which is impossible. The argument gives no transport between finite inverse couplings.
