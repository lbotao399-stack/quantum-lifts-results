# One active input from the original source

[Examples](README.md) · [Direct coefficient](DIRECT.md) · [Plane restriction](PLANES.md) · [Checks](shorter.py)

Let $V$ be a one-second-jet source for a nonzero $d_r$, $r\ge3$, in the terminal $SO(N)$ problem. Here $N$ is the dimension **after** any added planes, and $p-r$ is its plus degree. If
$$
 N-2(p-r)\ge6 ,
$$
then the leading polynomial $D^r V$ satisfies
$$
 Q_0Q_r(D^r V)\ne0,
 \qquad D=\operatorname{Tr}_N(\Phi f+x_{13}x_{12}).
$$
For the plane transfers the image is also nonzero by [the same coefficient extraction](PLANES.md#the-surviving-coefficient) with $q=r$. Here the marked product is used to construct the earlier corrections. Its leading term is ordinary multiplication. The restriction calculation there needs only a nonnegative number of copies. The larger number used in the first examples entered the proof of the direct term.

## Mixed input

In $V$ at least one two-flavour jet $x_{ij}$ has nonzero coefficient. Otherwise $Q_1V=0$ by the active-slot bound, and $V$ itself continues to all orders. Pull that jet to the left and write the corresponding part as $\operatorname{Tr}_N(x_{ij} M)$ with $M$ a skew matrix polynomial in the first jets. There is only one second jet in each monomial. The defining trace is nondegenerate on skew matrices.

Select $x_{ij}$ with minus order $r$ and plus order zero in the output. This requires $3r+2$ input flavours. The maximum from $r+1$ active inputs is attained only by all $r$ field strengths $f$ from $D$ and the indicated jet from $V$. With one fewer $f$ the maximum is $3(r-1)+4$. All selected inputs are undifferentiated. No spectator or split of another field can produce the chosen jet. The other output is the pure plus ghost of order $r$.

For colour tests $A$ on the ghost and $B$ on the minus jet, in this order, the coefficient before splitting the ghost is
$$
 \frac{(-1)^{r+1}4^r}{r+1}
 \left.\frac{d}{dt}\operatorname{Tr}_N\big((R_{\Phi+t M}^{r+1}A) B\big)\right|_{t=0},
 \qquad R_\Phi A=[A,\Phi].
 \tag{1}
$$
It suffices to read the derivative separately for each coefficient of $M$ in the exterior variables.

Indeed the [ordered path](DIRECT.md#the-extreme-two-outputs) puts the distinguished jet at each of the $r+1$ vertices with equal weight. Its two exterior signs, ghost first and ghost last, are now both $(-1)^r$. To see the first sign, number the vertices from zero and omit the third flavour at position $l$, after relabelling flavours if necessary. Moving the odd input past the subsequent triples and losing one input coordinate changes the old sign by $(-1)^{r-l+1}$. The edges at and beyond $l$ change endpoint for that flavour, giving $(-1)^{r-l}$. The displaced coordinates each pass two other flavours per step. Moving the ghost past a pair instead of a triple gives the last minus. For the opposite placement the two retained flavours each move through $r$ edges, with even total endpoint sign. The reordered pairs pass the third coordinates with even total sign. There is no ghost crossing at this end. The two odd outputs have an additional interchange sign when tested in the first order. Thus their combined factor is unchanged. Polarizing one of the $r+1$ field-strength inputs in the original trace gives (1), including the divisor $r+1$.

Only first jets remain as spectators. Applying $Q_0$ and selecting the split $1,r-1$ replaces $A$ in (1) by the bracket of the two ghost colours. The two orders are distinct and the larger one does not occur in $M$.

## Exterior variables and finite colour

Suppose the indicated coefficient after splitting vanished. By equivariance restrict $\Phi$ to a generic block Cartan, leaving every other colour free. This preserves a nonzero $M$ since conjugates of regular semisimple matrices are dense. Use a complex weight basis of the defining representation with labels $\pm1,\ldots,\pm\lfloor N/2\rfloor$, and $0$ also for odd $N$. Opposite weights pair to one and all other pairings vanish. Write $E_{ij}$ here for the skew generator given by the wedge of the two basis vectors with labels $i,j$.

Fix a nonzero matrix coefficient of $M$ in exterior monomials, still denoted by $M$ in (1). There are exactly $p-r$ first plus ghosts in it. Their colour wedges use at most $2(p-r)$ basis labels. At least five **nonzero** labels $u$ have $-u$ absent. For each such $u$ and any $w\ne\pm u$ choose a second such label $v$ outside $\{\pm u,\pm w\}$. Test the ghost of order $r-1$ at $E_{uv}$ and append $E_{-v,w}$ to the first plus monomial. The appended factor is new. None of the original factors can contribute to the bracket since each commutes with $E_{uv}$. The new bracket is $\pm E_{uw}$. This reads precisely the chosen coefficient of $M$ without mixing other exterior monomials.

Consequently the derivative in (1) would kill every such $E_{uw}$, since $B$ is arbitrary. These wedges are root vectors. For an input eigenvalue $\lambda$ of $R_\Phi$ and output eigenvalue $\mu$, the derivative multiplies the corresponding component of $[E_{uw},M]$ by
$$
 \begin{cases}
 (\mu^{r+1}-\lambda^{r+1})/(\mu-\lambda), & \mu\ne\lambda,\\
 (r+1)\lambda^r, & \mu=\lambda .
 \end{cases}
$$
Here $\lambda\ne0$. At generic Cartan values the only possible zero would require opposite roots. Bracketing cannot send a root to its opposite because twice a root is not a root. Thus $[E_{uw},M]=0$ for all these pairs.

Commuting with a nonzero wedge forces $M$ to preserve its two-dimensional span and have trace zero on that span. For each fixed $w$ choose two different admissible $u$ outside $\{\pm w\}$. Intersecting the two spans forces the line with label $w$ to be invariant. All diagonal entries must therefore sum to zero in each tested pair. Three of the five available labels lie in distinct opposite pairs. Applied to their triangle these equations force all three entries to vanish, and every remaining entry pairs with at least one of them. This contradicts the choice of $M$.

## Consequences

The [nilpotence test](DIRECT.md#independence-of-the-earlier-corrections) now forces the coefficient of $Q_r$ to be one for any earlier corrections to $D^r V$. For the unbounded family with $a\ge3$, $N=4a+3+2k$, $p=2a+2$, $1\le k\le a$ and $a\le r\le2a-1$, the margin is $2k+2r-1\ge7$. Its level satisfies
$$
 6p+4k+8r\le32a+4 .
$$
The proof does not assert minimality or independence of this separate summand under a change of the leading representative.
