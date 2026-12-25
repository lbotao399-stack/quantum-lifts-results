# A surviving state for which the direct two-loop term is unavoidable

[Quantum fortuity](README.md) · [Proof of the upper bound](HARMONIC.md) · [Three-colour coefficient](BRANE.md) · [Every three-colour representative](THREE.md) · [A nonzero second differential](PAIR.md) · [Verification](closure/verify.py)

## Which loop orders does a state require?

Take the relative ordered complex of $\mathcal N=4$ Yang–Mills with gauge group $SU(2)$. Let $O_0$ be the [level-24 threshold](../../nonperturbative-lift/contributions/dot-j24-formal-completion/README.md), in the Cartesian coordinates of its exact completion. Let $w=(w_2)^1$ be the [protected length-two graviton](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md), of level eight. For $m$ gravitons take the whole degree-$m$ space in the three $w_2$ components multiplying the threshold and its eight odd-translation components.

Every nonzero class in this space has an all-order completion. Its zero-dot projection is quantum fortuitous. Fix the ordered charge and vary the leading polynomial by **every** classical boundary. The table gives the exact direct actions required on that polynomial.

| Number $m$ of gravitons | Level of $w^m O_0$ | Direct actions unavoidable on every representative | First order which can be made zero together with all higher ones |
|---:|---:|---|---:|
| 0 | 24 | $Q_1,Q_2$ | 3 |
| 1 | 32 | $Q_1,Q_2,Q_3$ | 4 |
| 2 | 40 | $Q_1,Q_2,Q_3,Q_4$ | 5 |
| 3 | 48 | $Q_1,Q_2,Q_3,Q_4$ | 5 |
| $\ge4$ | $24+8m$ | $Q_1,Q_2,Q_3,Q_4,Q_5$ | 6 |

Each odd translation adds two to the level. There are $8\binom{m+2}{2}$ independent directions across the levels at each $m$, counting descendants and products. Only $m=0$ with no translations is the original threshold primary. The statement concerns direct operations on the **leading term**. Higher operations on the correcting terms may still be needed.

For example take any representative $U=O_0+Q_0 K$ and any $X$ with $Q_0 X=-Q_1 U$. The two identities are
$$
 \boxed{Q_0 Q_2 U=-Q_1^2 U\ne0,\qquad
 d_2[U]=[Q_2U+Q_1X]=0\quad\text{on the second page}.}
$$
Thus a direct term is indispensable even for a surviving state. The [level-72 pair](PAIR.md) has a nonzero second differential. In the [cubic theory at eight colours](EIGHT.md) the direct term vanishes but a second differential removes the higher-colour ancestors. These tests distinguish three different physical questions.

## Why this is a fortuitous sector

Use the formal loop variable $u$ of the [threshold archive](../../nonperturbative-lift/contributions/dot-j24-formal-completion/README.md). The archive solves the four positive equations on $O_0$. Higher equations have negative total flavour degree. Simultaneous odd translations and the [marked product](../centralizer_20261222/CHAIN.md#marked-multiplication) give completions for all displayed directions. Their leading terms are the ordinary products. They are nonzero and independent by the [derivative-free spectrum theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md).

Every positive action adds positive dotted orders. Thus at zero dots every quantum boundary, even one with a pole in $u$, projects to a classical boundary coefficient by coefficient. Every stable product there has even length because the simple two-colour scalar traces reduce to quadratic traces, and translation preserves length. The displayed classes have odd length $7+2m$. This excludes every [saturated stable image](RANK.md) and every incoming differential, with no truncation in $u$.

## A four-term measurement at level 24

In the [Cartesian certificate](closure/cartesian.py) let $\phi_i,\psi_i$ be the scalar and complementary fermion for flavour $i=1,2,3$, and $b$ the negative of $x_{123}$. Thus $\psi_1=x_{23},\psi_2=-x_{13},\psi_3=x_{12}$. With the ordinary three-component vector product on adjoint colours,
$$
 Q_0\phi_i=0,\qquad Q_0\psi_i=\phi_j\times\phi_k,\qquad
 Q_0 b=\sum_{\substack{i=1,2,3\\\mathrm{flavours}}}\phi_i\times\psi_i
$$
for cyclic $(i,j,k)$. The defining trace on two generators is half the Cartesian metric. The analytic tests use the reduced charge of the threshold archive throughout.

In a two-jet output keep the empty-flavour letter, or ghost, with divided orders $(2,0)$, then the ghost of orders $(0,2)$. Differentiate the remaining polynomial with respect to $\phi_i,\psi_i,\phi_j,\psi_j$ in that order and set the variables to zero. This means extracting the coefficient in the indicated order of the odd slots, with the usual factorial on repeated even slots. Sum over the ordered flavour pair $i,j$. Label the two ghosts and four tests by their positions $1,\ldots,6$. Denote the resulting number after pairing colours by the three listed Cartesian metric pairs by $[ij,kl,mn]$, with digits here referring to positions only. Use the functional
$$
 \Lambda=7[13,24,56]+3[13,25,46]+6[13,26,45]+3[14,26,35].
$$
The [exact calculation](closure/detector.py) gives
$$
 \Lambda Q_2 Q_0=0,\qquad \Lambda Q_2 O_0=-28800 .
$$
The first equality tests all **2,808** incoming monomials, including those with field strengths and those before taking gauge invariants. On the 9,000 monomials of the source the new functional has 1,206 nonzero coefficients. This independently detects nonexactness of $O_0$. Its normalization differs from the archived classical dual which gives $-30$.

Here is the direct calculation. Use a labelled path on three letters. The coefficient $-1/12$ and the two divided factorials $2!2!$ give $-1/3$. In each of the three flavours the two differences along the path must occupy two distinct slots. To leave two ghosts there must be precisely two copies of each flavour. Sum the six orders with their exterior signs and subtract the orientation with the outputs interchanged. The [replay](closure/detector.py) contracts the three Cartesian structure constants along the path.

Split the first ghost into first derivatives with colours in cyclic order. The tree split replaces the output test by the bracket. Thus two first ghosts in the two complementary colours recover the original tested colour with coefficient one. This defines the same test on the three-jet image of $Q_0Q_2$. A split of any other letter cannot give these three dotted orders.

For an independent calculation, the first triangle has to leave a first plus ghost and a minus carrier. Its minus derivative reaches the second minus output of the second triangle with moments $1/3,2/3$ in the two orientations. The divided factorial is $2!$. Pass the odd spectator with a minus sign and antisymmetrize the plus ghosts. The resulting $Q_1^2$ coefficient is the negative of the split direct coefficient on **all 108** eligible Cartesian triples. On the threshold the same three-jet test gives $+28800$. Neither path uses a solved first correction.

## From nonzero action to necessity

Write $\mathbf Q=Q_0+uQ_1+\cdots$. Suppose $U_0=U$ and the corrections $U_i$ solve the equations below order $r$. Applying $\mathbf Q^2=0$ to this truncated chain gives, for any numerical coefficient $z$,
$$
 Q_0\left(zQ_r U+
 \sum_{\substack{1\le i<r\\\mathrm{lower\ corrections}}} Q_{r-i}U_i\right)
 =(z-1)Q_0Q_rU .
$$
For $r\ge2$ the [extreme two jets](HARMONIC.md#the-two-endpoints) detect the full direct action on derivative-free inputs. Splitting their plus ghost into orders $1,r-1$ detects the very same tensor in $Q_0Q_r$. Thus if no representative has $Q_r U=0$, closure forces $z=1$ independently of all lower choices. In particular the nonzero $Q_0Q_2 U$ also forces $Q_1 U\ne0$.

Changing $U$ by $Q_0K$ is always allowed for a completed class. Add $\mathbf Q K$ to its full chain. The test keeps the ordered $Q_i$ fixed. A change of the entire prescription for renormalized operators can conjugate these maps and need not preserve the separation into individual terms.


## Four finite tests suffice for all the lower bounds

Let $L_i$ append flavour $i$ on the right with the exterior sign. In the Cartesian variables, $L_i\phi_j$ is the complementary fermion with the sign of the ordering $j,i,k$, $L_i\psi_i=-b$, $L_i\psi_j=0$ for $j\ne i$, and $L_i b=0$. A repeated index gives zero. Their anticommutators vanish. On a single letter $x$,
$$
 \{L_i,Q_0\}x=-\phi_i\times x .
$$
This is a gauge rotation. It vanishes on the invariant polynomials in this calculation. Put $T=L_3L_2L_1$. With the Cartesian metric indicated by a dot,
$$
 w=L_3L_2(\operatorname{Tr}\phi_1^2/2)
 =-\tfrac12(\phi_1\cdot b+\psi_2\cdot\psi_3),\qquad L_i w=0 .
$$

At the last descendant $w^m T O_0$ the undotted charges are $(5+2m,5+m,5+m)_{7+2m}$. To each invariant primitive $K$ of length $6+2m$ apply the tree split and then $Q_r$. Keep a pure plus ghost of order $r$ and every possible pure minus letter of order $r$, with $\phi_1$ in the third colour direction **after** taking the derivatives. The last column below adds $Q_r(w^m T O_0)$ to these columns.

| $m$ | $r$ | Nonzero pairing polynomials tested | Output rows | Rank from boundaries | Rank with the state |
|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 10 | 1,249 | 10 | 11 |
| 1 | 3 | 31 | 4,109 | 30 | 31 |
| 2 | 4 | 75 | 2,163 | 63 | 64 |
| 4 | 5 | 195 | 11,536 | 134 | 135 |

These are [rational ranks](closure/orders.py). To see completeness, suppose the primitive has $m+t$ field strengths. If $p_i$ counts the fermions $\psi_i$, the counts are
$$
 p_1+p_2+p_3=9-2t,\quad
 (\#\phi_1,\#\phi_2,\#\phi_3)=(m+t-4+p_1,t-4+p_2,t-4+p_3).
$$
Nonnegativity gives $0\le t\le4$. Each $p_i$ is at most three. Invariant tensors of $SO(3)$ are generated by the Cartesian metric and volume form. The number of slots is even, so every pair of volume forms reduces to a determinant of metrics. Enumerate all pairings with the exterior signs. Repeated pairings between two different odd flavours are allowed. A noninvariant primitive for an invariant boundary can also be averaged over the compact group.

The [trace contraction](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md#the-trace-contraction) in these coordinates is
$$
 \Delta_1=-2\left(
 \partial_{\phi_1}\cdot\partial_b+
 \partial_{\psi_2}\cdot\partial_{\psi_3}\right).
$$
Odd derivatives act from the left, rightmost first. Its commutator with $Q_0$ vanishes. Its commutator with multiplication by $w$ counts the first flavour. The [replay](closure/orders.py) checks the first identity on the unit, letters and pairs and the second through one letter, sufficient by differential order. The extreme jet test uses constant derivatives on the undotted variables, so it commutes with $\Delta_1$ on their spectator coefficients.

There is no odd-length cohomology at length five. Since $T O_0$ has first degree five,
$$
 \Delta_1[w^m T O_0]=m(m+4)[w^{m-1}T O_0] .
$$
A representative annihilated by $Q_r$ at any greater power would therefore give one in the tested row. For fixed $m$ the subspace admitting such representatives is linear and flavour invariant. The degree-$m$ polynomials in the gravitons times $T O_0$ form an irreducible symmetric power under $SL(3)$. The tests thus exclude every nonzero combination at the last descendant. Applying the translations complementary to a chosen subset takes its coefficient to the last descendant and kills every other subset of the same size. The [direct kernel is stable under these translations](HARMONIC.md#the-two-endpoints). This proves the lower bounds for all eight components.

## Why the upper bounds differ

On the ordinary product $w^m O_0$, each term has at most $m$ field strengths. At most three other inputs can be active, because each must omit a different flavour. Thus $Q_r(w^m O_0)=0$ for $r>m+2$. The same conclusion holds after translating. In fact the direct term at $r=m+2$ on this particular product never vanishes. In Cartesian colours $1,2,3$, retain $(\phi_1^3)^{m+2}\psi_1^1\psi_1^2$ as spectators, where superscripts on the letters denote colour components. In the certificate the only contributing term at $m=0$ is
$$
 20(\phi_1^3)^2\psi_1^1\psi_1^2\psi_1^3\psi_2^3\psi_3^3 .
$$
The $m$ active field strengths also have colour three. Let $J$ be the Cartesian matrix with entries $J_{ij}=\epsilon_{3ij}$. The [endpoint calculation](HARMONIC.md#the-two-endpoints) gives for the ordered pair of ghosts the matrix
$$
 \frac{(-1)^r 2^r}{(r+1)!}\,
 20(-1/2)^m(r+1)!\,J^{r+1}=80J^{r+1}\ne0 .
$$
Its nonzero entries have absolute value 80 even as $m$ increases.

At $m=3$ the [explicit primitive](closure/fifth.json) changes this conclusion. Each line records a product of Cartesian dot pairs and its rational coefficient. Species $0,1,2,3,4,5,6$ stand for $\phi_1,\phi_2,\phi_3,b,\psi_1,\psi_2,\psi_3$ respectively. Keep the written order. Writing $K$ for their sum, the [full substitution](closure/orders.py) gives
$$
 Q_5(8w^3O_0)\ne0,\qquad Q_5(8w^3O_0-Q_0K)=0 .
$$
The 77 products expand to 8,256 monomials. The corrected polynomial has 48,705 terms. All colours and endpoint flavours are retained. The matrix power rule implies that every higher direct action now vanishes. The [uniform proof for all $m$](HARMONIC.md) constructs a representative killed from order six onwards. Translation and flavour covariance preserve both upper bounds.

## Reproduction

From this directory run

~~~sh
python3 -B closure/verify.py
~~~

Use Python 3.13 with python-flint and assertions enabled. The [manifest](closure/inputs.sha256) pins the code and primitive. Only JSON members of the published archives are read, with both archive and member hashes checked. The independent [coefficient calculation](closure/fans.py) compares all 222 two-letter multisets and 1,582 triples in Cartesian colours against the matrix formula, then checks all nonzero complementary flavour patterns through order seven. See the [recorded output](closure/receipt.txt). The existence of the all-order threshold completion and the odd-length spectrum are separate inputs linked above.
