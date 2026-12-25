# Checks on polynomial descent

[Theorem](README.md) · [Transfer](TRANSFER.md) · [Exact checks](check.py) · [Execution record](receipt.txt)

## A second construction with a weaker onset

One can prove nonvanishing without the root-weight estimate or the argument about disjoint block classes. This also tests the direction of the trace map and which powers of the resultant may be cleared.

In the two-block slice let $F_2,F_{N-2}$ be the monic characteristic factors of the scalar. The adjugate of the Sylvester coefficient matrix provides a Bézout identity with right side the resultant $R$ up to sign. Evaluating on $\Phi$ gives the two scalar projectors with denominators at most $R$. The slice invariants are spanned by contractions of block matrix indices into cycles. Indeed polarize and take the two general linear group invariants, pairing each fundamental slot with an antifundamental slot of the same block. The joint scalar acts trivially, so using the full product instead of imposing total determinant one gives the same invariants. Graded specialization imposes all exterior signs.

In each cycle contract the other letters with the two projectors between successive slots. Consecutive scalar powers commute with the projectors. Pure scalar cycles belong to $B$. Thus $R^n$ suffices for any slice polynomial with $n$ other letters. Since $n\le16$, the two steps in the [construction](TRANSFER.md#a-polynomial-annihilator-on-the-second-map) now cost $8+16=24$ and $10+16=26$ powers. This gives $R^{50}[v]$ by restriction of a first-page survivor over $B$.

Multiply it before the trace by $R$ times the discriminant of the complementary block. For a selected pair overlapping the designated one the resultant vanishes. For a disjoint pair the complementary discriminant vanishes. The only surviving coefficient after setting the first eigenvalues equal is therefore
$$
 \left(\prod_{\substack{3\le i\le N\\\mathrm{complement}}}(t-\lambda_i)^{102}\right)
 \left(\prod_{\substack{3\le i<j\le N\\\mathrm{complementary\ pairs}}}
       (\lambda_i-\lambda_j)^2\right) f .
$$
It is a nonzero polynomial times the arbitrary symmetric input $f$. This yields the same partition bound with shift $(N-2)(N+99)$. In particular positive images at high level are independent of the sharper pole bound. Both constructions use the [previous two-colour theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) and the same filtered block map.

## Review of the sharper steps

* **Pole test.** The root weight for the crossing torus is twice the exponent of a root-group substitution starting at weight zero. One weight-two component for each of the two odd species contributes at most two units in total above residual cost. Including the cost-one slots without index one and the first dotted scalars gives maximum weights 21 and 23 in the two cochains to be extended. Only even weights can occur in the indicated root string. This gives powers 10 and 11. The estimate is on the whole tensor space before invariance. At a generic zero of $R$ the scalar with one extra matrix unit is regular. Testing on a diagonal matrix there would lose the pole test.
* **Kernel versus cokernel.** The initial defect of the neutral section begins one filtration step later than the source. In contrast an element in the kernel with an arbitrary block primitive can begin already at seven. This is why the exponents $16-9+1$ and $16-7+1$ differ. Homotopies use the inverse of the off-block commutator only after multiplying by its determinant. A primitive on the slice gains the second pole cost before passing to the original complex.
* **Scalar action.** At no stage is the raw one-loop kernel applied to a function of individually chosen eigenvalues. The operation tensored with $B$ is on the first page. The inclusion of that page's kernel after a flat scalar extension is the extension of the original kernel. The scalar trace operates there by $A$-linearity. Specializing to a repeated root occurs on the coefficient of $d_2[v]$ killed by $s$. Specialization of arbitrary cohomology before taking a quotient could fail to be exact.
* **Disjoint choice.** The simple factor of the selected disjoint pair restricts to its own diagonal before reading the first pair. Its odd simple length forces zero there. Every original $d_2$ image is restricted by the same order-zero substitution on its representative. Thus the disjoint contributions vanish through the **page map**, independent of the other coefficient choices in a tensor decomposition.
* **Sign.** On the factor retaining a pair and the remaining lines, charge conjugation acts by an inner operation on the pair and by minus one on each central scalar. The detected degree-$k$ coefficients have sign $(-1)^k$. Projecting the source to this sign preserves the lower bound. The bound also holds on the whole weight pair.
* **Degree check.** The scalar image at the generic collision has multiplicity one over the discriminant. The leading pole coefficient from the hypersurface presentation is $N(N-1)/(2\cdots N)=1/(N-2)!$, agreeing with the symmetric polynomial calculation on its normalization. An exact finite-level rank outside three colours would also need the kernel and cokernel supported on smaller strata.

## Finite verification

For Python 3.11 or later with `python-flint` run

~~~sh
python3 -B algorithms/su_collision_family_20261224/check.py
~~~

At $N=4,\ldots,12$ the tests expand both rectangular commutator matrices on blocks with internal Jordan parts and verify their integral adjugate identities. At a cross collision they test the change of frame, cyclicity and the one-dimensional common factor of the polynomial and its derivative. Separate signed-slot optimization checks the worst weights and the filtration endpoints. The trace check counts both classes of unwanted pairs and validates the complementary-discriminant calculation independently in scalar coordinates. The page-map argument above proves the vanishing of a disjoint **state**. The predicted multiplicities through 24 extra scalar degrees are compared with enumeration of conjugate partitions. These computations test the identities used in the all-rank argument. The high-level ranks follow from the analytic proof.
