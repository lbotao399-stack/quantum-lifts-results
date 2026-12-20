# Derivative coefficients and the three-input residue

Continue the [current calculation](CURRENT.md). For an ordered pair of input colour tests $X,Y$ and output fields $u,v$, the possible four-leg tensors of $D$ are spanned by
$$
\kappa([X,u],[Y,v]),\qquad
\kappa([X,v],[Y,u]).
$$
Indeed the third bracketing is their difference. The same basis works for ordered coefficients of odd fields, with the sign for permuting those coefficients imposed after evaluating the colour tensors. In particular this step includes all changes of trace topology.

## The two-output kernel

Suppose that $Q_0$ of a putative pair output vanishes with the two input colours arbitrary. Its total Taylor size is the total input size less one. Test all outputs with at least one dot on each letter, of total sizes three and four. Flavour incidences are the two inputs added and then diminished by one of each flavour, so each remaining flavour occurs once at most.

The result of [jets.py](jets.py) is as follows. The entries are pairs (number of coefficients, rank after the split), from zero to the maximal number of minus dots. Here $n$ is the total number of output dots and $r$ is the number of remaining flavours.

| $n$ | $r$ | Pairs |
|---|---|---|
| 2 | 1 | $(2,2),(4,4),(2,2)$ |
| 2 | 2 | $(4,4),(8,8),(4,4)$ |
| 3 | 0 | $(2,1),(4,3),(4,3),(2,1)$ |
| 3 | 1 | $(4,4),(8,8),(8,8),(4,4)$ |
| 4 | 0 | $(3,2),(6,5),(7,6),(6,5),(3,2)$ |

Here is the matrix construction. Choose every unordered bipartition into allowed jet labels $u,v$. Use the two displayed tensors on distinct labels. On equal labels take the first with its graded symmetrization. For a row, choose three nonempty jet labels in increasing order and polarize the three output colours individually. Move each selected pair to the front with its Koszul sign and bracket the two colours. If their flavour sets in order are $I,J$, the multiplier for that join is
$$
(-1)^{|I|(1+|J|)+\#\{(i,j)\in I\times J:i>j\}} .
$$
This is the sign of extracting the two coefficients in $[\Psi,\Psi]/2$. The reversed choice cancels the division by two. There is no dot binomial on divided letters. Pair this merged colour and the remaining colour with the column, including the interchange sign. Test each row on the six indicated colour assignments in [jets.py](jets.py). All ranks are over the rationals.

For the row tests [colour_test.py](colour_test.py) realizes the complexified $G_2$ on traceless three-by-three matrices, columns and rows. The matrix acts naturally on columns and contragrediently on rows. Two columns give twice their cross product, two rows give minus twice theirs. A column $u$ and row $f$ bracket to $3uf-f(u)1$. The form on the matrix sector is a common multiple of the trace pairing and the column-row cross pairing is the same multiple of $3f(u)$. Cancel this common factor in rank tests only. The diagonal Cartan has the six differences of the three weights and the three weights and their negatives as roots, with the cross-product and mixed brackets above. This is the $G_2$ root system with the long-root $\mathfrak{sl}_3$. The script checks the metric, the adjoint trace and Jacobi on the full basis. The colour tests have determinant $-69984$ on the six nested bracket words with the last inner argument fixed. The long-root test of [the universal colour calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/1ab48ec1e5bd34b0bbb972916d674199e4464318/algorithms/su3_second_reverse_ward_20261207/UNIVERSAL_COLOUR.md#2-five-external-legs-an-exact-faithful-test) independently gives $128$.

As a second test [ordered.py](ordered.py) splits the output instead of joining triples. It expands both commutators in the free associative algebra, rotates the trace to the first input colour, and collects identical words with the sign for sorting the field coefficients. It tests all choices of the remaining flavours. This gives the same table. The trace calculation uses only cyclicity, so gives an upper bound on the ranks. The numerical colour minors realize those ranks in $G_2$.

There is a direct way to see what the deficiencies in the table mean. For an all-dot output, split the full single jet and couple its colour to $[X,Y]$. Jacobi gives zero upon a second split. This column is nonzero for every division of the dots into the two magnetic labels. Its entries on distinct jet types are $1,-1$ in the colour basis, and on equal ones $1$. This accounts for the entire defect. These columns transform as the symmetric $n$-dot jet, of spin $n/2$. The two input letters have combined spin at most $(n-2)/2$. Since the charge is a dotted scalar, there is no intertwiner into that kernel. Thus $Q_0 D=0$ on the active pair implies $D=0$ there.

## Using only gauge singlets

The identity initially available is $\{Q_0,D\}=0$ **on singlets**. We justify the open tests of the preceding section.

Two scalar fields at generic values generate $\mathfrak g_2$ by Lie words. In the basis of [colour_test.py](colour_test.py) take the first diagonal difference plus four times the second and the sum of all twelve root vectors. The fourteen successive independent Lie words selected in the script have determinant $678668231316531308396544000$. Nonvanishing persists on a Zariski open set. Hence a product of two contractions with such spectator words tests arbitrary open colours, provided all other active pairs vanish. This argument is polynomial in the even scalar variables. It applies coefficient by coefficient to exterior variables. If a spectator type occurs in the output, evaluate all scalar variables first and vary the two testing words at those fixed generic values.

1. For two size-two inputs all pairings with scalar spectators have total input size at most three. On the split of an active letter the same bound holds for any new pair. Thus on the singlet test only the split of $D$ on the selected pair remains. The two-output calculation gives zero for $D$.
2. For a size-three jet with exactly two flavours, the only active single is its complementary scalar. Use the two other scalar types as spectators. They cannot complete the three flavours. The split terms again have total active size at most three. A size-three jet with fewer flavours admits no active single.
3. For the three-flavour size-three jet, the undifferentiated curvature, every scalar is active. The next calculation removes this case first. With all scalar cases removed one can test the curvature and one dotted single against arbitrary scalar words. The two-output calculation then applies.
4. For a size-three and a size-two input all other pairs, before and after a classical split, have total size at most four. The scalar-word tests therefore isolate $Q_0 D$ of the chosen pair. This time the output size is four. The last three applicable rows of the table, including $(2,2)$, give $D=0$.

### Curvature and one scalar

Write $F$ here for the curvature letter. For $F$ and a scalar $T$ the two outputs must be a dotted gaugino and the one-dot jet of $T$, in the spin-zero combination. The classical split of the latter is the commutator of a dotted gaugino with $T$. Extract the coefficient of the product of the two independent gaugino components at the same colour $z$. Removing the same nonzero spin factor from both columns, the two terms on colours $X,Y$ are
$$
\kappa([X,z],[Y,[z,T]]),\qquad
\kappa([Y,z],[X,[z,T]]) .
$$
The scalar flavour coefficient is common by flavour symmetry. On $\kappa(F,S)$ the contraction of the two tests gives a multiple of $\kappa(z,[z,S])=0$ in either column. Use three scalar flavours $S,T,U$ and apply the identity to
$$
\kappa(F,S)\,\frac{\kappa(T,T)}{2},
\qquad
\kappa(F,S)\,\kappa(S,[T,U]).
$$
Only differentiated second factors remain. In the first put $X=S,Y=T$. In the second put $X=S$ and use the three cyclic choices of the tested scalar, with $Y$ the bracket of the other two in cyclic order. The terms hitting the split of $F$ have already vanished by the calibrated size-three rule. With $E_{ij}$ a matrix unit in the long-root subalgebra, use in the first test $(z,S,T)=(E_{12},E_{11}-E_{22},E_{21})$ and in the second $(z,S,T,U)=(E_{12},E_{21},E_{13},E_{31})$. After cancelling the common metric factor one obtains
$$
\begin{pmatrix}4&0\\-1&1\end{pmatrix},\qquad \det=4 .
$$
Both coefficients vanish. In particular a gauge variation on all the spectator letters cannot conceal a discrepancy in this comparison.

## Three inputs

The [source](../g2_d2_20261219/README.md#classical-matrices-and-the-first-equation) $O_0$ uses only undotted size-one and size-two letters. Every first-order pair on it gives only letters of sizes at most two. Hence the preceding calculation fixes the **two successive** actions on it. On the $s=2$ component of the physical nilpotence equation,
$$
Q_0\left([g_{\rm YM}^2]q\,O_0\right)_{s=2}
=-\left(-\frac{i}{8\pi}\right)^2 Q_1^2 O_0
=Q_0\left(-\frac{1}{64\pi^2}Q_2 O_0\right).
$$
The subscript specifies the increase of each dotted count from zero. At this power only three active inputs and two outputs can contribute there. Supplying each flavour twice requires three matter fermions. The outputs have four dots and no flavours. Their dotted spins must agree, so each is a two-dot gaugino jet.

In the difference of these two candidate outputs, project the classical split onto terms with exactly one remaining two-dot jet and two gaugino singles. Splitting a spectator cannot contribute. The single-jet split on the three components is respectively
$$
\tfrac12[\lambda_+,\lambda_+],\qquad
[\lambda_+,\lambda_-],\qquad
\tfrac12[\lambda_-,\lambda_-].
$$
It is injective by surjectivity of the Lie bracket, with three separate dotted counts. Its matrix has rank $42$ in $378$ rows. Splitting the first of an exterior pair after antisymmetric inclusion thus has rank $\binom{42}{2}=861$. The second placement duplicates that same alternating inclusion with its graded sign. The spectator space has neither a two-dot jet nor a gaugino single. Tensoring with the spectator monomials and then taking invariants preserves injectivity. Therefore
$$
\boxed{\left([g_{\rm YM}^2]q\,O_0\right)_{s=2}
=-\frac{Q_2O_0}{64\pi^2}.}
$$

[First correction and physical energy](README.md)
