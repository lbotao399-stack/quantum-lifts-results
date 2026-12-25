# Tests at the first bosonic rectangle

[Schur result](README.md) · [Prediction](TEST.md) · [Proof](PROOF.md) · [Two-point functions](OPE.md) · [Receipt](receipt.txt)

The all-rank statement is an argument about current modes. There is a separate numerical test. Compute the Schur index at the doubled rectangle by gauge integration. Then determine the old descendant contribution using only the affine Lie brackets. Neither calculation uses the predicted multiplicity three to choose a relation or truncate a module.

## The two counts

At $m=n-2$, the target is the flavour representation with $m$ rows of length two at $h=n+1$. The index separates by the total weight of vector letters, including their derivatives.

| $n$ | Vector weight 0 | 1 | 2 | 3 | Index | Vacuum form rank | First module contribution | Excess |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 23 | $-32$ | 23 | $-4$ | 10 | 7 | 0 | 3 |
| 6 | 29 | $-52$ | 41 | $-8$ | 10 | 7 | 0 | 3 |
| 7 | 23 | $-32$ | 23 | $-4$ | 10 | untested | 0 | untested |

The zero in the first module column at odd $n$ follows from half-integral weight. At $n=6$ it requires an extra form calculation. The signed excess agrees with the three components $r=-1,0,1$ of the new top. A signed excess alone cannot exclude additional cancelling copies.

## Gauge and flavour projections

[schur_index.py](schur_index.py) uses the half-hyper and vector letters $\sqrt q/(1-q)$ and $-2q/(1-q)$ with the representations of the [Schur index](../SCHUR.md#a-signed-coefficient-that-attains-the-bound). Extract a highest weight by multiplying by the shifted Weyl denominator. Fold the absolute values of torus exponents into decreasing order. The gauge integrand before the denominator is invariant under all signed permutations, also for even $n$. The gauge denominator itself uses the even-sign subgroup for type $D$.

For each flavour weight in this projection, keep both signs of every quark and all derivative orders. Store a product of symmetric powers of the gauge vector by the list of their degrees. At least $2m$ quarks are required. This leaves at most six units of twice-weight for extra pairs, derivatives and gauginos. The vector term uses both exterior towers on the adjoint. The integration takes the zero coefficient after the gauge Weyl subtraction, entirely over the integers.

## Affine forms

[affine.py](affine.py) builds the usual ordered negative modes on a finite top by the Poincaré–Birkhoff–Witt theorem. For defining symplectic matrices $X,Y$, at integer mode numbers $i,j$ the commutator is
$$
 [X_i,Y_j]=[X,Y]_{i+j}-\frac n2 i\,\delta_{i+j,0}\operatorname{Tr}(XY).
$$
The contravariant form moves $X_{-i}$ to $(X^t)_i$. Start at the target finite weight $(2^m)$, then impose every simple raising operator over the rationals. For the first module at $n=6$ start from the fourth exterior power and also impose symplectic contraction on the finite top. The form is computed before taking a simple quotient.

| $n$ | Top | Grade | Weight columns before equations | Finite highest vectors | Rank |
|---:|---|---:|---:|---:|---:|
| 5 | vacuum | 6 | 1,790 | 10 | 7 |
| 6 | vacuum | 7 | 21,578 | 10 | 7 |
| 6 | primitive fourth exterior | 4 | 2,231 | 1 | 0 |

[gram.py](gram.py) uses monomial probes for the bras. Filter by the number of negative modes. The associated graded is the symmetric algebra of negative currents times the top. Complete reducibility of the **finite** flavour group identifies the corresponding graded highest spaces with the highest spaces on that symmetric algebra. The associated graded admits the auxiliary positive form with orthogonal monomials from the trace and exterior bases and the symmetric-power factorials. The primitive subspace uses the restriction of this form.

Choose a basis of highest vectors by pivots of largest mode length, and the pivot monomials themselves as probes. At each length the projections of the probes onto the highest space span, since the coefficient minor is nonsingular and each of its probe columns is multiplied by a nonzero auxiliary norm. Projection onto highest vectors is taken along the images of finite lowering operators. This projection preserves the filtration. Thus the lifted probes span modulo finite lowering by triangularity. Finite lowerings pair to zero with the ket highest vectors in the actual contravariant form. These probes therefore determine the full rank. Reversing the monomial order within each length and adjoining both sets of probes gives the same answer. The radical in each induced module is its maximal proper submodule, since any proper graded submodule pairs trivially after moving positive modes down to the top. No modular zero is used.

## Other finite identities

[poles.py](poles.py) checks the rectangular tensor rule with Weyl alternants and the polynomial mode bound at $3\le m\le8$, $1\le p\le10$. It computes the signed determinants through twelve fields and acts with the positive current modes directly on powers of the meson determinant, independently of the Laplacian evaluation. For example the two-current-pair check gives
$$
 n=5:\quad \frac{2\cdot6\,451\,200}{480^2}=56 .
$$
The modes acting on the primary contribute the extra factor $(2!)^3$. After that factor the ratio is $7$. At $n=6$ the corresponding calculation gives $2\cdot2\,477\,260\,800/(5760^2\cdot16)=28/3$.

## Replay

At the [input revision](https://github.com/lbotao399-stack/quantum-lifts-results/tree/8af8dcf154023899a054a33ec9f63f0502310ac0/algorithms/quantum_fortuity_20261224) the lower bound for the first odd weight and the null relations are already available. The analytic arguments here use them and the stated physical inputs. The executable tests use just this directory, Python 3.13.2 and python-flint 0.9.0. The [manifest](inputs.sha256) fixes the code. From this directory run

~~~sh
python3 -B verify.py > /tmp/schur-tower-replay.txt
cmp receipt.txt /tmp/schur-tower-replay.txt
~~~

A successful replay exits zero. The [receipt](receipt.txt) records the new finite checks. The proof for arbitrary $p$ and $n$ uses the mode identities.
