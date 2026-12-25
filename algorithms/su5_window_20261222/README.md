# All five-colour classes through level 27 are products or single traces

[Native blocks](data/native.csv.gz) · [Per level](data/levels.json) · [Taylor multiplicities](data/diagrams.json.gz) · [Reproduction](receipt.txt)

In the [relative Taylor complex](../n4_d2_20261219/WARD.md) of $\mathcal N=4$ SYM with gauge group $SU(5)$, the marked protected generators of degrees two through five and their translations span the cohomology by multiplication through $j=2(E+J_L)=27$. Here $E$ is the energy and $J_L$ the left spin component. In particular no classical class in this range is fortuitous under restriction from stable rank.

| $j$ | Charge tuples | Nonempty signed length blocks | Classical | Proper products | Outside stable rank |
|---|---:|---:|---:|---:|---:|
| 26 | 615 | 3,777 | 4,104,393 | 4,103,532 | 0 |
| 27 | 660 | 4,252 | 7,193,372 | 7,192,470 | 0 |
| Through 27 | 4,763 | 25,059 | 16,613,879 | 16,604,441 | 0 |

There are $100\,964-25\,059=75\,905$ empty signed blocks. Including the unit, the classical dimension and the quotient by products and dotted derivatives are respectively
$$
1\,131\,836\,641-2\cdot557\,611\,381=16\,613\,879,
\qquad
9\,438-(5\,458\,242-5\,449\,237)=433.
$$
The proper-product quotient has dimension $9\,438$. The $433$ counts the unit and independent single-trace components remaining after dotted derivatives. The [ordered protected-product construction](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) supplies closed completions under its stated hypotheses. Every incoming or outgoing differential preserves $j$, so every one of the $16\,613\,879$ classical components survives formally. This does not evaluate a physical instanton matrix.

## Signed ranks

Use the [Taylor decomposition](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations). For a transposed diagram $t$ of degree $d$ retain $t_4\le2$ and $2d+|t_{>3}|\le27$, where $|t_{>3}|$ counts boxes below row three. The 275 diagrams include the unit. For length $Y$ keep both eigenvalues $(-1)^b$ of charge conjugation with $b=0,1$. Each line in the [251](data/ranks-251.txt) and [239](data/ranks-239.txt) tables gives the diagram in row letters $A=1,B=2,\ldots$, the value of $b$, then outgoing rank and residual dimension for $Y=0,\ldots,d$.

[The signed frames](fold.patch) extend the [highest-weight calculation](../su4_window_20261221/README.md#rational-dimensions) to four simple roots. Reversal exchanges simple roots one and four and two and three. On the highest root it gives sign $-1$. For an independent check [colour_check.py](colour_check.py) acts on matrix units by $E_{ij}\mapsto-E_{6-j,6-i}$ on the torus with weights $(x,y,0,-y,-x)$. The extra inner conjugation relating the two actions is trivial on invariants. On an odd cycle only $i+j=6$ contributes. On an even cycle all matrix units contribute. Subtract the scalar line. In doubled weight units the folded denominator uses $(1,-1),(1,1),(2,0),(0,2)$. These two traces give the same signed multiplicities as [the permutation calculation](../su_windows_20261220/characters.py) for every partition through degree thirteen. Independently [expand the nonempty Taylor letters](../frontier_20261220/unitary.py) in the two dotted and three flavour counts. The comparison checks all cochains, including the $1\,309\,908\,957-1\,131\,836\,641=178\,072\,316$ finite-colour relations.

At $Y=d$ the [terminal scalar quotient](../su_windows_20261220/PROOF.md#terminal-scalar-quotient) is the multisymmetric ring with the common scalar removed. Conjugation on the diagonal is simultaneous negation up to permutation. Thus the full top dimension has sign $(-1)^d$. The largest degree needed in the determinant twist is $5\cdot13=65<239$. The [terminal step](terminal.patch) subtracts this top dimension from the last cochain dimension to obtain the incoming rank.

For each fixed diagram and sign, [filtered elimination](../su3_window_20261221/level36/RANKS.md) gives lower bounds on the split ranks over the rationals. Subtraction of the two incident ranks gives an upper bound for cohomology. Every bound in parity $Y\ne b\bmod 2$ is zero. Every split touches that parity, so both its incident ranks must be exact. Equivalently the signed Euler sum already exhausts the upper bounds. [The verifier](verify.py) checks both arguments and all 5,988 signed multiplicity positions.

## Restriction to diagonal matrices

Every boundary restricts to zero. Use [the four-dimensional standard representation of $S_5$](permutations.py) on the traceless eigenvalues. The two-element subsets give the five-dimensional representation by removing the incidence image of the permutation representation on singletons. Together with the exterior square of the standard representation and sign twists, the complete irreducible dimensions are $1,4,5,6,5,4,1$. The character inner products on all 120 permutations check orthogonality and the squared dimensions sum to 120.

Tensoring each representation with the standard one is multiplicity free. Average matrix units over the group to get the nonzero inclusions. Exchange adjacent factors by solving over the rationals on the two-step paths. Each solution is checked against every matrix entry before reduction. In [the product calculation](cart.cpp) append one Taylor translation or a symmetric invariant of degree two through five. Project onto the corresponding one-box or horizontal strip. These operations commute with restriction. At 251 generate the scalar products recursively, starting with all symmetric rows of degrees two through five. At 239 the entire terminal scalar quotient supplies seeds, and the order of the operations is reversed.

[Each row](data/cartan.txt) gives the diagram, length, full diagonal dimension and dimension attained by protected products and their translations. The last number equals the cohomology upper bound in every case. Hence the image is the entire cohomology. The [connected hook argument](../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns) removes the unit and one copy at $t=(Y,1^{d-Y})$ for $2\le Y\le5$ to give the proper-product ranks. All derivatives remain present until the [two dotted images and their intersection](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) are counted.

## Reproduction

Use Python with NumPy and python-flint, C++17 or later, patch and Accelerate or OpenBLAS. Keep assertions enabled. The short signed check directly reduces seven diagrams at both primes, including nonempty scalar endpoints. The full signed command accepts optional row letters to restrict the calculation.

~~~sh
python3 -Bu verify.py
python3 -Bu replay.py cartan
python3 -Bu replay.py smoke
python3 -Bu replay.py signed C E DAA CCB DCA EBA FBB
python3 -Bu replay.py signed
~~~

The split runs use a level-28 frame to preserve the input ordering of the distributed calculation. Only the level-27 window is claimed here.
