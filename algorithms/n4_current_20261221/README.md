# The physical two-loop supercharge on arbitrary holomorphic jets

Use the [unitary weak-cusp hypotheses, fixed local normal products, current residue and gauge Ward identities](../g2_current_20261220/CURRENT.md). Take the same hypotheses for the group under consideration, including the canonical quadratic residue. The Lie algebra can be any of the [eleven in the census](../../research-roadmap/SCOPE.md#core-full-jet-census). Use the original divided jets, the supercharge $Q=Q^4_-$ and the Yang–Mills coupling $g_{\rm YM}$. Write $s$ for the increase of **each** dotted degree. Brackets on the left below extract the indicated coefficient and shift. On the right $Q_n$ is the [ordered holomorphic kernel](../n4_d2_20261219/WARD.md#the-ordered-integral) with the native measure and invariant form.

$$
\begin{aligned}
[g_{\rm YM},s=0]Q&=\frac{Q_0}{4\pi},\\
[g_{\rm YM}^2,s=1]Q&=-\frac{i}{32\pi^2}Q_1,\\
[g_{\rm YM}^3,s=2]Q&=-\frac{1}{256\pi^3}Q_2.
\end{aligned}
$$

These are equalities of local actions on singlets. There is no derivative, length or single-trace restriction. The $s=0$ component at power three is outside the third equality.

More generally, with the divided charge $q=(4\pi/g_{\rm YM})Q$, at every order $n\ge1$ where the stated current assumptions hold through that order,

$$
[g_{\rm YM}^{n},s]q=0\quad(s>n),\qquad
[g_{\rm YM}^{n},s=n]q=
\left(-\frac{i}{8\pi}\right)^n Q_n .
$$

This is a coefficientwise statement in perturbation theory. Lower shifts, finite changes of the operator frame and instanton terms require separate comparison.

## Counting legs

Let $r,t$ count active inputs and outputs, $\theta_i$ the number of occurrences of flavour $i$, and $d$ the total number of Taylor slots. The [charge equations](../g2_current_20261220/CURRENT.md#connected-terms) give
$$
\delta\theta_i=-s,\qquad \delta d=-s,\qquad r-t=s-1 .
$$
At power $m$ in $Q$, a connected component containing the current satisfies $r+t\le m+2$. For vertices of valence $m_i+2$ at powers $m_i$ the sum of valences loses at least twice the number of tree edges. Covariant jet expansions, field equations and contracted counterterm subgraphs obey the same inequality as in the cited prescription. When $s>0$ a single output would have dotted spin larger than the sum on the inputs. The vacuum is excluded by energy. Thus
$$
t\ge2,\qquad s-1+2t\le m+2,\qquad s\le m-1 .
$$
At $m\ge1$ the last bound includes $s\le0$. The free variation vanishes on saturated letters. In a component without the current one has $r-t=s$ instead, hence $s\le m-2$ for $s>0$. Every positive-power spectator component strictly lowers the total shift relative to its maximal value. This includes subtractions and inverse normal-product factors. A spectator at power zero acts by the free identification.

Consequently at $m=n+1$ and $s=n>0$ equality requires a connected tree with $n+1$ inputs and two outputs. If the inputs carry $l$ dots and the outputs $u,v$ dots, the dotted scalar condition gives
$$
u+v=l+2n,\qquad |u-v|\le l,\qquad \min(u,v)\ge n .
$$
Each output of the formal operation has the same property from the $n$ factors of the dotted determinant. On a monomial the operations sum over the $n+1$ active letters with the Koszul signs. The tree count refers to the current after separating the input legs. Quantum contractions at the insertion are included.

## The equation on singlets

Denote the difference of the two proposed coefficients at $s=n$ by
$$
D_n=[g_{\rm YM}^{n},s=n]q-\left(-\frac{i}{8\pi}\right)^n Q_n .
$$
Assume the lower equalities. Physical nilpotence on gauge singlets gives
$$
0=[g_{\rm YM}^n,s=n]q^2
=\{Q_0,[g_{\rm YM}^n,s=n]q\}
+\left(-\frac{i}{8\pi}\right)^n
\sum_{\substack{1\le k<n\\ \mathrm{ordered\ compositions}}}Q_k Q_{n-k}.
$$
The shift bound forces both factors to attain equality. Subtract [relative nilpotence of the ordered action](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map). Thus
$$
\{Q_0,D_n\}=0\quad\text{on singlets}.
$$
For $n=2$ this step reads
$$
\{Q_0,[g_{\rm YM}^2,s=2]q\}
=\frac{Q_1^2}{64\pi^2}
=-\frac{\{Q_0,Q_2\}}{64\pi^2}.
$$

We first prove the induction step at $n\ge2$. The [one-interaction calculation](PAIR.md) below supplies the base.

## A split that recovers the complete output for $n\ge2$

Take any linear combination of two-letter outputs at prescribed total degrees, with arbitrary colour coefficients. Both letters have at least $n$ dots. Keep in its $Q_0$ split only triples with at least one dot on **each** letter. This projected split is injective.

Indeed, choose a nonzero pair of jet labels with the smallest dot count on either side among all nonzero terms. Call this count $k$ and order the two counts as $k\le l'$. Split a dotted single off the first letter. The three counts are
$$
1,\quad k-1,\quad l',\qquad 2\le n\le k\le l'.
$$
Joining either of the first two letters to the third would leave one with fewer than $k$ dots. Thus the only parent in the support joins the first two. They determine the original jet, including its flavour set. The colour map at the join is the Lie bracket with a nonzero divided-letter coefficient. Its transpose is injective since the algebra is perfect and the metric is nondegenerate.

* If the two split labels coincide, both are dotted singles. Polarizing the two odd variables cancels the $1/2$ in $Q_0\Psi=[\Psi,\Psi]/2$. The bracket from the exterior square of colours is still onto.
* If both original labels coincide, the two placements of the split give the graded symmetric or exterior inclusion into the tensor square, followed by the same injective transpose on the first factor. Indeed a product of two fields of parity $\epsilon$ gives the two terms in orders $12,21$ with relative sign $(-1)^\epsilon$ after moving the split field first. The inclusion has a left inverse given by the quotient divided by two.

The selected triple therefore cannot vanish. In particular, at $n=2$ the argument applies to jets of the curvature and to arbitrary distributions of derivatives among all spectators.

## Testing open colours using gauge invariants

At fixed $n$ induct on the total input size, counting both flavours and dots. At equal size treat inputs containing a scalar first. A scalar here is a single undifferentiated flavour. There can be at most one, since with two scalars $n+1$ letters can supply at most $2+3(n-1)=3n-1$ flavour slots. The operation needs $3n$. The same bound forbids two size-one inputs of any kind.

Use scalar Lie words as colour tests. At generic values two scalar variables generate the full complex simple algebra. To see this choose a regular Cartan element with all root values nonzero and distinct and take a sum with one nonzero vector on every root line. Interpolating the adjoint action recovers each root line. Opposite brackets span the Cartan. A determinant of finitely many Lie words is therefore nonzero on a Zariski open set. Products of invariant pairings of individual letters with these words are legitimate singlets. The assertion is polynomial in the even scalar variables and holds separately in each exterior coefficient.

**One scalar input.** Pair the other $n$ letters individually with arbitrary scalar Lie words, and call the product $P$. For the selected scalar $T$ put $R=\kappa(T,T)/2$ with the supplied form $\kappa$. Apply the singlet identity to $PR$ and subtract its value on $P$ times $R$. The classical operation is a derivation and kills all scalar words. In the remainder:

1. Acting on two scalar slots is forbidden by the flavour count.
2. After a classical split the total size of the $n+1$ letters acted on by $D_n$ is strictly smaller. The split added a nonempty letter without adding size. Any additional scalar spectator used instead of a nonscalar can only lower that size.
3. The only surviving term takes all $n$ nonscalars and differentiates $R$ once. Its scalar colour test is $T$.

Project to the triples in the preceding section. No bare scalar occurs among these three outputs. Their coefficients at fixed scalar values hence have arbitrary tests on the $n$ nonscalars and the single test $T$ on the last colour. Since the words span at each generic scalar value, varying $T$ gives the open identity by linearity. The projected split is injective. Thus $D_n$ vanishes on these inputs before contraction.

**No scalar input.** Pair all $n+1$ letters with scalar words. Every term acting on a spectator has smaller input size or replaces a size-one dotted single by a scalar at equal size, already treated. Every term after a classical split again has smaller size. Projecting as above gives the open split equation, so $D_n=0$. The argument also covers identical labels by independent polarization of their colour tests followed by graded multiplication.

The size induction starts below $3n$, where the operation is zero. This proves the coefficient at every order from the base, using no nilpotence condition on nonsinglets.

## Verification and applications

Run `python3 -B verify.py` with NumPy and python-flint. The [receipt](receipt.txt) includes the two colour minors, the independent ordered and split checks of the base, and the unordered two-output tests for shifts two through five. For each of these shifts all eight subsets of the three flavours are allowed and zero through five excess dots are distributed in both dotted directions. The script checks the two repeated-label cases and the uniqueness of the parent label of every selected row at a fixed or later filtration step.

At $G_2$, the $s=2$ coefficient therefore applies in particular to the [length-thirteen singlet](../g2_current_20261220/README.md), whose corrected second residual is nonzero. Its $s=0$ component and the first correction are handled in that calculation. The [earlier exterior-pair test](../g2_current_20261220/JETS.md#three-inputs) gives an independent check on the undotted representative.
