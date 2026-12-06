# All incoming maps of three two-letter jet targets

At $SU(3)$ let the target have two letters, dotted Taylor degrees $(n,n)$, and zero flavour degrees. For $n=3,4,5$ its classical cohomology has dimension one and every allowed incoming differential vanishes. At $n=5$ the unrestricted $Q_5$ has rank one. The complete lower equations and the preceding boundaries give the following rational dimensions.

| $n$ | Correction variables | Equations | Coupled rank | Kernel dimension | Rank from the preceding degree | Parent cohomology |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 132 | 1280 | 125 | 7 | 3 | 4 |
| 4 | 741 | 12541 | 728 | 13 | 9 | 4 |
| 5 | 3936 | 100524 | 3906 | 30 | 26 | 4 |

At filtration grade $g=0,\ldots,n$ the weight is $(g,g,n-g,n-g,n-g)$. The preceding cochains, correction variables and equations have lengths $n-g,n+1-g,n+2-g$, respectively. The operator $Q_i$ advances the grade by $i$ and changes the length by $1-i$. These charges determine the entire interval.

At $n=5$ every admissible trace and both charge-conjugation parities are included.

| Grade $g$ | Preceding cochains | Correction variables | Equations | Rank of the bare action into grade 5 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 46 | 1112 | $\operatorname{rank}Q_5=1$ |
| 1 | 5 | 822 | 20772 | $\operatorname{rank}Q_4=0$ |
| 2 | 12 | 2085 | 51565 | $\operatorname{rank}Q_3=5$ |
| 3 | 8 | 884 | 25232 | $\operatorname{rank}Q_2=6$ |
| 4 | 0 | 99 | 1826 | $\operatorname{rank}Q_1=13$ |
| 5 | 0 | 0 | 17 | $\operatorname{rank}Q_0=0$ |

Allowing parents from the last $r+1$ grades and imposing zero on every earlier target row leaves $0,4,12,24,29,30$ free coefficients for $r=0,\ldots,5$. Their images on the last 17 rows all vanish. At grade zero the classical kernel has dimension one and equals the image of the preceding cochain. The fifth-page source therefore has dimension zero. The four permanent parent classes occur at grade four. At the other two orders the four classes occur at grades two and three, respectively. The receipts contain representatives and dual covectors which vanish on every boundary and pair to the identity on the four classes. [Third-order classes](data/pure-terminal/order-3-parent-classes.json) · [Fourth-order classes](data/pure-terminal/order-4-parent-classes.json) · [Fifth-order classes](data/pure-terminal/order-5-parent-classes.json)

## Classical target at arbitrary dotted degrees

For $SU(N)$ with $N\ge3$, take two pure dotted jets at total degree $(a,b)$ with $a,b>0$. Let $f(u,v)$ be the coefficient for the first jet of degree $(u,v)$ in the oriented two-letter trace, with half weight if summing both orientations. Both jets are odd. Graded cyclicity gives $f(a-u,b-v)=-f(u,v)$. The constant ghost is removed.

The classical differential $Q_0$ splits a divided Taylor jet into every ordered pair of nonconstant jets. For three nonzero degrees $p,q,t$ with $p+q+t=(a,b)$, the coefficient of their cyclic trace vanishes exactly when

$$
f(p)+f(q)+f(t)=0,\qquad f(p+q)=f(p)+f(q).
$$

Here each argument of $f$ is a pair of dotted degrees. The three-letter cyclic tensors are independent before the graded identifications. Indeed three distinct colour labels on the cycle give the defining matrix units $E_{12},E_{23},E_{31}$ and isolate its cyclic orientation. Polarization in independent exterior parameters gives the same coefficient test for repeated species. Repeated cyclic rotations give a positive integer multiplicity. Thus the classical equations impose additivity on every proper split of the rectangle. Antisymmetry supplies additivity at its top corner when $f(a,b)=0$.

$$
f(u,v)=u f(1,0)+v f(0,1),\qquad
a f(1,0)+b f(0,1)=0.
$$

There are no gauge-invariant single jets of a traceless field. The classical cohomology has dimension one. Its native graviton representative is the coefficient of dotted degree $(a-1,b-1)$ in the trace of the two ordered first dotted derivatives of the pure superfield. Its oriented coefficient is

$$
u(b-v)-(a-u)v=bu-av.
$$

Evaluate the $(a,0)$ and $(0,b)$ jets on $\operatorname{diag}(1,-1,0,\ldots,0)$ times two distinct odd generators, and set the other jets to zero. The ordered exterior coefficient is $2ab$. Every positive-order incoming image has zero Cartan restriction by the pagewise theorem in the formal relative complex. No positive-order outgoing target has nonnegative flavour degree. This proves survival for every $a,b>0$ under the hypotheses of that theorem. The three finite computations above decide their full incoming equations directly. [Pagewise restriction and product hypotheses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

## Finite-colour and rank certificates

For a fixed letter content, a permutation of the slots contracts fundamental colour indices. Its cycles give traces, and polarization restores the sign of the odd letters. A fixed point contributes the trace of a single traceless matrix and vanishes. Antisymmetrization of $N+1$ outgoing indices gives a relation. The remaining dimensions agree with the Weyl character of the tensor product of the prescribed symmetric and exterior powers of the adjoint representation. This equality proves completeness of the relations actually used. Renaming identical multiplicity and parity patterns transports one calculation to every content of that type. [Finite trace spaces](trace_relations.py)

The rational calculation eliminates sparse original rows, assigns one coordinate to each free column, and substitutes every resulting kernel vector back into every row. An independent calculation evaluates all trace types on traceless integer matrices and checks the dimensions using symmetric-group characters. It reconstructs the classical action by literal insertion, the first two actions by the archived trace kernels, and the higher actions by ordered fundamental colour indices, determinant flavour integrals and an independent Taylor expansion. [Rational solver](sparse_fibre.py) · [Integer trace frames](review_colour_frames.py) · [Higher-action reconstruction](review_word_action.py)

At order five the independent calculation reproduces 2024838 nonzero coefficients across 18767 source-word actions and checks 384769 literal trace evaluations. Elimination modulo 1000033 gives rank 3906. The 30 rational kernel columns form the identity on their free coordinates, giving the matching rational upper bound $3936-30=3906$. For each possible starting grade the same rank lower bound holds with the last 17 equations removed. Composing the preceding map with the correction equations cancels all 2774689 nonzero summands. [Third-order matrices](data/pure-terminal/order-3.zip) · [Fourth-order matrices](data/pure-terminal/order-4.zip) · [Fifth-order matrices](data/pure-terminal/order-5.zip) · [Independent fifth-order receipt](data/pure-terminal/order-5-review.json)

From this directory set <code>production</code> to the [pinned native checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) and <code>scratch</code> to a writable directory. With Python, NumPy and python-flint, run

~~~sh
n=5
g=$((n-1))
python -B sparse_fibre.py --repository "$production" --colours 3 --weight "$n" "$n" 0 0 0 \
  --length 2 --out "$scratch/current"
python -B sparse_fibre.py --repository "$production" --colours 3 --weight "$g" "$g" 1 1 1 \
  --length 2 --out "$scratch/previous"
python -B review_terminal_words.py --repository "$production" --packet "$scratch/current" \
  --order "$n" --out "$scratch/review.json"
python -B source_pages.py --repository "$production" --previous "$scratch/previous" \
  --current "$scratch/current" --out "$scratch/parents.json"
~~~

The same commands apply with $n=3,4$ in separate directories. The matrix-entry polynomial backend independently constructs the spaces and affine equations from the charges. Its <code>--rhs</code> option takes one rational column for each grade. Both this backend and the determinant construction give the ranks in the first two rows of the table. [Matrix-entry backend](native_fibre.py)
