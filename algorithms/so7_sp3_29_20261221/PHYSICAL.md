# Physical tests at the two weak ends

[Adjacent compact spaces](data/physical-compact.csv.gz) · [Magnetic spaces](data/physical-magnetic.csv.gz) · [Partners](data/partners.csv) · [Checks](physical.txt)

Assume the [physical current comparison](../orthogonal_current_20261220/PHYSICAL.md#operator-comparison), [finite spectral graphs](../su3_primary_20261220/WARD.md#the-finite-mixing-equations), [centralizer Ward identities](../su3_primary_20261220/CHANNEL.md) and [two separated insertion tests](../so7_sp3_window_20261221/PHYSICAL.md). Work with the full harmonic space for the split $Q_0$ on either side. In the given conventions the current $Q=Q^4_-$ has radial adjoint $S^-_4$, with
$$
2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3.
$$
Here $E$ is the energy, $J_L$ the left spin component and $R_i$ the internal charges. The linear term is $g_{\rm YM}Q_0/(4\pi)$ for Yang–Mills coupling $g_{\rm YM}$. Write $j=2(E+J_L)$.

## The first matrix

At the second power of $g_{\rm YM}$ the orthogonal current on the [specified bottom classes](../so7_sp3_window_20261221/PHYSICAL.md#the-first-current-on-all-sources) is
$$
[g_{\rm YM}^2]Q[h(R)]
=-\frac{i}{64\pi^2}(7-9+1)\,3\cdot4\cdot5\,[R_{54}]
=\frac{15i}{16\pi^2}[R_{54}],\qquad i^2=-1 .
$$
All lower graph coefficients vanish. Thus the second-power matrix intertwines the free centralizer generators, including simultaneous Taylor translation. Projection of a separated insertion of a closed short quadratic has leading action ordinary multiplication followed by harmonic projection. Its corrections multiply zero lower coefficients. This gives the [2,139 and 3,144 independent pairs](FIRST.md) from the bottom current and its products. The image on these products is stable. The first separated test kills every stable source.

For the remaining columns use diagonal vanishing. At a fixed transverse degree, the [three-plane localization](../so7_sp3_window_20261221/PHYSICAL.md) bounds the rank on the original graph after adding scalar degree $12m$ by a linear function of the nonnegative integer $m$. Indeed the quotient by the stable image is a finite module over the quadratic, quartic and sextic invariants, killed by a homogeneous discriminant power. A nonzero diagonal coefficient would give $(m+1)(m+2)/2$ independent columns by nested insertion of those three invariants with exponents $6i,3l,2k$ for nonnegative $i+l+k=m$. The separated Ward identity factors the resulting matrix through the shifted rank. This excludes such a coefficient. The argument applies also to a leading residual matrix after removing the known pairs.

At $SO(7)$ the remaining source modulo products and stable columns at length ten is $ECCAA$. It has no two-box tail row to remove, and its third row is three. The same-type target at length eleven is empty. At $DBBBAA_{10}$ the kernel of the diagonal evaluation has dimension $6-3=3$, already exhausted by the products. The remaining $GBBB,FCBB,ECBBA$ at length eleven have only empty outgoing spaces. Thus the entire first matrix has rank 5,283. Split off the corresponding $2\cdot5\,283=10\,566$ states by the spectral gap of the leading anticommutator. Work on its harmonic quotient. At the symplectic end use the whole original graph in the following argument.

## All other shifts

Take the least level with a residual action, then its leading coefficient. The [compact highest-weight argument](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts) kills substitutions from lower levels and puts every output in the common reverse kernel. At transposed type $t$ the compact top has the three flavour counts $t_1,t_2,t_3$. The two dotted counts are the number of tail rows and the number of twos among those rows. For a shift $r$ the two dotted counts increase by $r$, the three flavour counts decrease by $r$ and the letter number $Y$ becomes $Y+1-r$. With $n_-$ the original second dotted count the range is
$$
-n_-\le r\le t_3-2 .
$$
[physical.py](physical.py) matches these shifts independently by the three conserved $2R_i+2J_L$, twice the right spin $2J_R$ and the adjacent $2J_L$.

| Group | Sources outside leading stable | Candidate shifts | Nonempty destinations | Nonempty diagonal kernel |
|---|---:|---:|---:|---:|
| $SO(7)$ | 8 | 20 | 6 | 0 |
| $Sp(3)$ | 17 | 39 | 14 | 1 |

The exception is $ECCB_9\to DBBBB_9$ at $Sp(3)$. The source modulo stable traces is obtained from $EBBB_9$ by adding one flavour slot in each of rows two and three. Both are [centralizer translations](../su3_primary_20261220/CHANNEL.md). Their composition on this vertical strip has a left inverse up to a nonzero scalar by the [nonrow identity](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles). The bottom action is zero at the lower level. Intertwining the translations forces the exceptional map to vanish. This argument also applies to the first symplectic coefficient.

Under these hypotheses all residual ranks vanish in physical perturbation theory. Under the [sector expansion and separated weak limits](../so7_sp3_window_20261221/PHYSICAL.md#nonperturbative-scope), choose the first nonvanishing total instanton and anti-instanton degree, instanton exponent, lowest coupling power and highest log power. The same two rank tests on this coefficient exclude it. For actual weak couplings require the additional spectral continuity hypotheses there, so a nonzero normalized residual matrix along a sequence to the cusp would give a norm-one limit satisfying the same vanishing tests.

The two residual graphs have 15,341 nonempty magnetic spaces and 1,958 compact multiplicity spaces. On each of the 9,003 magnetic or 1,197 compact adjacent pairs the kernel is the entire source and the cokernel the entire destination. This is conditional weak-end information. Continuation between inverse couplings and the normalization of the 321-dimensional quotient remain open.
