# Polynomial coordinates and the scalar deletion

[Line proof](README.md) · [Vectors](vectors.txt.gz) · [Coordinates](section.py) · [Deletion](deletion.py)

## Reading the certificates

The three headers record a tag, a common positive denominator and the number of monomials. Each subsequent line gives its numerator and a list of factors. Within a factor the first character is the kind of path, the second its component, and the remaining digits are the symmetric Taylor labels starting at one. The code uses zero-based Taylor labels internally.

| Header | Highest rows | Paths | Odd ends | Meaning |
|---|---|---:|---:|---|
| `X 1 4197` | $(5,4,2,2,2)$ | 11 | 1 | Cycle for the first action |
| `T 2 2066` | $(6,5,3,2)$ | 10 | 0 | Coefficient times a formal hook |
| `V 9538427289600 54013` | $(6,5,3,2)$ | 11 | 1 | Remaining cut preimage |

For auxiliary spinors $z,\xi$ with $z$ even and $\xi$ odd, the path types `A,B,C` have ends $zz,z\xi,\xi\xi$. Type `B` anticommutes. Type `L` denotes an ordinary scalar circle. The paired factors `R,T` encode the extra slot and symmetric slots of a [projected hook](TRACE.md#the-one-hook-differential). A path of singles has a two by two endpoint matrix $P$. Its components `0,1,2,s` are
$$
 \frac{P_{00}+P_{11}}2,\quad
 \frac{P_{00}-P_{11}}2,\quad
 \frac{P_{01}+P_{10}}2,\quad
 \frac{P_{01}-P_{10}}2 .
$$
Here the subscripts are ordered component labels on the two auxiliary ends, both using $0,1$ independently of parity. The first three transform as a rotation vector with quadratic form $\operatorname{diag}(1,-1,-1)$ by the determinant identity. The last is a scalar. Reversal of a path of length $k$ contributes $(-1)^{k-1}$ times the sign of exchanging its ends. The code enforces the allowed components.

## Why restriction to three singleton vectors is exact

Let $A_i$ denote the three components of a single `A` with Taylor label $i$, starting at zero in this paragraph. The section sets $A_0,A_1,A_2$ equal to the three coordinate vectors and $A_i=0$ for $i\ge3$. These singleton factors are suppressed in the data. We need polynomials invariant under the auxiliary rotations and highest under Taylor substitutions.

On the dense set with nonzero successive leading Gram minors, upper triangular Taylor substitutions, diagonal rescalings and determinant-one rotations bring any list of singleton vectors to this section. Orthogonalize the first three, normalize their lengths over the algebraic closure and eliminate each later vector. The remaining choices on the first three are simultaneous sign changes of determinant one. With highest weight $t$, the missing number of singletons of label $i$ in a monomial is $t_i$ minus its displayed count of $i$. For $i\ge3$ this must be zero. For the first three indices subtract the count of vector components with that index from the missing count. The three differences must have the same parity. These tests express the sign stabilizer. On the remaining labels the weight test and the simple raising equations impose covariance under the entire triangular stabilizer. Thus the highest transformation rule extends the given section uniquely to a rational function. Changing the choices of square roots does not change this extension.

Here is a sufficient test for polynomiality. Write $E_{ij}$ for the operation replacing $j$ with $i$, and $E_i=E_{i,i+1}$, $F_i=E_{i+1,i}$. For $i=0,1,2$ take $\lambda_i=1,-1,0$, respectively. On the section the vector field $F_i+\lambda_i E_i$ agrees on the singleton variables with the rotation acting on vector components by the substitutions $i+1\mapsto i$ and $i\mapsto\lambda_i(i+1)$ for $i<2$. For $i=2$ the rotation is zero. Subtract this rotation and call the resulting operator on the displayed factors $L_i$. No normal derivative of a missing singleton is needed in $L_i$. With $v_j$ the restriction of $F_i^j v$ and $d_i=t_i-t_{i+1}$, the $\mathfrak{sl}_2$ commutator gives
$$
 v_{j+1}=L_i v_j-\lambda_i j(d_i-j+1)v_{j-1}.
$$
The second term is zero for $j=0$. Require $v_{d_i+1}=0$. This singular vector is killed by every simple raising, so vanishing on the section implies vanishing on the dense orbit. For $i\ge3$ the ordinary polynomial action on the displayed factors already gives the corresponding lowering relation.

The rational function therefore generates a finite-dimensional Taylor module by the defining relations of the finite-dimensional highest-weight representation. Its poles can only come from the singleton matrix, since the transformation to the section is polynomial in all other variables. The union of the pole divisors of a basis of this finite module is invariant under the full Taylor group. One can see invariance by integrating each simple root action, a finite exponential on the module. That group is transitive on rank-three singleton matrices. The locus of smaller rank has codimension $n-2\ge2$ for $n=4,5$ labels. Hence there is no pole divisor. All three sections represent genuine polynomials over the rationals. The same argument proves that the section detects zero on any highest output.

## Derivatives and cuts

To recover a missing singleton derivative of component $a$ and label $i$, use the weight difference when $i=a$. For $i>a$ the raising equation for $E_{ai}$ gives minus its action on the displayed terms. For $i<a$ use the rotation in the $i,a$ plane followed by the raising equation for $E_{ia}$. This is `dx`. The second derivative needed to select two fifth labels uses only the first raising formula for $i=4$, whose raising vector field commutes with the first such derivative. Other selections use at most one missing singleton.

For an ordinary edge the cut inserts a pair of component labels $(j,3-j)$ with coefficient $(-1)^j$, using $0,1$ for $z$ and $2,3$ for $\xi$. Include the sign of moving the cut past the initial endpoint and all earlier odd factors. Split the symmetric slots at every interior position, with the uniform average on subsets. A scalar circle of length $k$ has cut $-4k$ times the scalar component of the mixed path, in these coordinates. The [endpoint derivation](../../../so11_window_20261220/OPERATIONS.md#symmetric-open-paths) gives these rules.

Write $U$ for the odd substitution $z\mapsto\xi$, $\alpha$ for $\xi\mapsto z$, and $m$ for the path count. On the kernel of the three traceless reverse shifts the projector $1-U\alpha/(2m)$ selects the representative killed by all four reverse shifts. This follows from $U\alpha+\alpha U=2m$. The verifier checks the four shifts separately on the certificates and projected outputs. All cut equations are in this quotient.

## Deleting the quadratic

Use the [dual multiplication](../../../so11_window_20261220/RANKS.md#stable-proper-and-derivative-quotients) by the quadratic scalar. Remove one length-two scalar circle with two copies of the second Taylor label, counting multiplicities. The weight drops from $(6,5,3,2)$ to $(6,3,3,2)$. Project to the highest component at the latter weight. This reads the desired horizontal pair since its lower highest term times the two removed slots has nonzero coefficient, and the strip has multiplicity one.

In ordinary Taylor coordinates the operator
$$
 \mathcal L=\sum_{\substack{i<j\\\text{Taylor labels}}} E_{ji}E_{ij}
$$
has eigenvalue the difference between the sums of the box contents of the containing highest diagram and of the current dominant weight. This follows by writing the quadratic Casimir as twice $\mathcal L$ plus its diagonal weight term. A box has content column minus row. Only horizontal deletions of two boxes from $(6,5,3,2)$ are possible. The positive differences are $2,4,7,10$. Apply the product of $1-\mathcal L/k$ over these four differences $k$. The terms involving the first row vanish since its length is unchanged. In the section commute the raisings through the lowerings and then through the indicated circle derivative, using the highest equations on the original polynomial. For example commuting $E_{ij}$ past deletion of a pair containing $i$ gives minus the deletion with this $i$ replaced by $j$, times one plus the original count of $j$. The remaining lowerings act on displayed variables directly when their destination has index at least three. Otherwise use $F_1=L_1+E_1$ on the section. The code checks the final raising and finite-weight relations.

[deletion.py](deletion.py) also applies the Laplacian directly to the full trace test before any endpoint reduction. Its 11,439 terms after deletion give zero after projection. The direct loop over all strips repeats a factor at 2, which does not change the zero test. On the hook certificate the projected deletion vanishes. On $V$ it leaves 985 terms, cut closed, with no scalar mixed path of length three. Absence of that whole type can be checked on the section because projection to terms with such a factor commutes with the group actions.
