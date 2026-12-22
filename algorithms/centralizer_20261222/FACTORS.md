# Products on a sum of commuting ideals

[Application to zero blocks](VACUA.md#the-first-two-zero-blocks) · [Marked hypotheses](CHAIN.md#marked-multiplication)

Work over the power series ring in $\hbar$. For two commuting orthogonal ideals denote their relative complexes by $C_1,C_2$. The complex for their direct sum is the graded tensor product. Indeed gauge invariance factors, the classical split has no mixed bracket and a connected ordered path has only one colour ideal. For homogeneous cochains $A,B$ of the first ideal and $D,E$ of the second we claim a homotopy of **maps** between
$$
(A D)\star (B E),\qquad
(-1)^{|D||B|}(A\star B)(D\star E).
$$
Juxtaposition between ideals is ordinary multiplication. In particular this comparison applies to a total cycle that cannot be expressed as a sum of tensor products of cycles.

## The three-input identity

Use the [common-root homotopy](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dce551d92bb68944579064e256fbc07a797deca6/main.tex#L3050-L3118) under the twisted quadratic identities there. With third input $B$ the homotopy compares
$$
A\star(D\star B),\qquad (-1)^{|A||D|}D\star(A\star B).
$$
Here is a way to keep the input-differential terms when using the formula written for closed insertions.

At any fixed level each relative complex is finite free over the coefficient ring. For each input complex $C$ take an independent copy of its graded dual, with differential on a homogeneous functional $\ell$ given by
$$
(d\ell)(v)=-(-1)^{|\ell|}\ell(\mathbf Qv).
$$
Extend this as an odd derivation on the free graded-commutative algebra of the copies. Extend all graph operations over this algebra with the tensor signs. The twisted identities still hold with the total differential. In fact the added coefficient differential has zero graded commutator with every extended operation by its derivation rule and it kills the interaction. No auxiliary Wick contraction acts on these coefficients.

In the factor linear in one copy of the dual, take the canonical even tensor representing the identity on $C$. It is closed for the total differential since the identity commutes with $\mathbf Q$. Use these three tensors as the three closed insertions in the common-root formula. The term linear in each copy is the Hom complex on the three ordered inputs. Under this identification its differential on an odd homotopy $H$ is exactly
$$
\mathbf Q H+H(\mathbf Q\otimes 1\otimes 1+
1\otimes\mathbf Q\otimes 1+1\otimes1\otimes\mathbf Q)
$$
with graded tensor convention. Exchanging two inputs in this identification gives the indicated graded exchange. Thus the common-root formula gives a chain homotopy on all inputs, with no splitting of cycles over the coefficient ring.

The double-mark terms preserve the relative subcomplex. As for [one mark](CHAIN.md#marked-multiplication), the surviving cubic fields must carry a dotted derivative by the degree-two current test. The insertion spectators are already positive jets. All operations are equivariant. With $n$ cubic vertices the double-mark term has $2n+1$ physical contractions, so it changes length by $-n-2$ at order $\hbar^{n+1}$. This gives continuity in the fluctuation completion order by order.

## Regrouping

Putting $B=1$ and using the strict unit gives a homotopy of the product with its graded opposite. Interchanging the two outer factors, applying the three-input homotopy, then interchanging the inner factors gives associativity up to homotopy. The total sign is
$$
(-1)^{(|A|+|B|)|D|+|A||D|+|B||D|}=1.
$$
These homotopies compose with products and inclusions since those are chain maps.

The product between different pure ideals equals ordinary multiplication on cochains. Every positive product tree meets both insertions and would force a mixed colour contraction. Hence the two displayed maps at the start are compared by writing $AD=A\star D$, $BE=B\star E$, regrouping and moving $D$ across $B$. The last multiplication again has pure disjoint factors. This proves the assertion, including the sign. Iteration handles any finite number of factors and a free centre.

Consequently a tensor product of factorwise chain isomorphisms preserving each factor product is multiplicative up to homotopy for the full product. Its map on regular cohomology is a ring isomorphism, **including state torsion**. This argument does not require a Künneth isomorphism on the cohomology modules.
