# Why the second reverse Ward colour identity is universal

This is an independent colour argument for the complete second-order replay
in this directory. It does not extrapolate from a sample of colour entries.
The entire native three-colour tensor calculation, its Taylor-slot limit,
and its unchanged coefficients remain required inputs.

The conclusion is that the verified identity

$$
\{Q_2,\bar P_0\}+\{Q_1,\bar P_1\}=0
$$

holds for every finite-dimensional Lie algebra equipped with a nondegenerate
invariant symmetric form, on the same tested Taylor-slot domain. In
particular it holds for the native $F_4$ algebra. The braces are the
anticommutators of the odd native operations. This proof adds no higher
Taylor-slot coverage and no calculation of an induced differential.

## 1. The complete colour-graph inventory

The native definitions have the following input/output arities and colour
tensors. A colour vertex is the invariant trilinear tensor obtained by
pairing a Lie bracket with the chosen invariant form. An internal edge is
its inverse form.

| Operation | Input letters | Output letters | Trivalent colour vertices |
|---|---:|---:|---:|
| $\bar P_0$ | 1 | 1 | 0 |
| $\bar P_1$ | 2 | 1 | 1 |
| $Q_1$ | 2 | 2 | 2 |
| $Q_2$ | 3 | 2 | 3 |

The two colour vertices of $Q_1$ are joined by one inverse-metric edge.
The three vertices of $Q_2$ form the displayed native path. No defining
representation trace identity, primitive higher invariant, or dimension
factor is part of these definitions.

In the anticommutator of $Q_1$ and $\bar P_1$, disjoint operations on four
input letters cancel term by term: moving one odd operation past the other
gives the opposite Koszul sign, with identical remaining coefficients.
The same argument cancels disjoint $\bar P_0$ insertions in its
anticommutator with $Q_2$. The remaining possibilities are exhaustive:

1. **Three inputs and two outputs.** The connected graph has three
   trivalent vertices and five external legs. The number of internal edges
   is $(9-5)/2=2$, so it is a tree.
2. **Two inputs and one output.** The connected graph has three trivalent
   vertices and three external legs. It has $(9-3)/2=3$ internal edges,
   hence one cycle. In the literal composition this is the triangle
   obtained by joining both outputs of $Q_1$ with $\bar P_1$.

There is no connected symbol of larger arity and no connected symbol with
more colour vertices. Repeated equal odd letters simply antisymmetrize
the corresponding external legs. This stays inside the same graph
spaces. The complete replay uses all ordered colour assignments and
canonicalizes the resulting graded words, so it tests these graded
tensors on all colour inputs, including repeated even-letter assignments.

## 2. Five external legs: an exact faithful test

Root a tree at its fifth external leg. Invariance of the form identifies
it with the pairing of that leg with a bracket word in the other four.
Antisymmetry and Jacobi reduce every such word to the six right-nested
words with the fourth input fixed innermost:

$$
\left\langle x_5,
 [x_{\sigma(1)},[x_{\sigma(2)},[x_{\sigma(3)},x_4]]]
\right\rangle,
\qquad \sigma\in\mathfrak S_3.
$$

For clarity, the permutations are
$(123),(132),(213),(231),(312),(321)$, in that order. These are input
permutations, not six additional colour tensors chosen from a particular
Lie algebra. The right-nested spanning reduction is the usual iteration of

$$
[[a,b],c]=[a,[b,c]]-[b,[a,c]],
$$

together with antisymmetry to keep the specified fourth input innermost.
Equivalently, these are the standard fixed-last-letter basis words of the
multilinear free Lie algebra. The verifier enumerates all 15 unoriented
rooted four-leaf trees, records their coefficients in this basis, and
checks all $15\cdot24=360$ coefficients after associative expansion.
Jacobi gives the universal spanning statement; the following independent
matrix calculation proves independence.

Use the literal traceless $3\times3$ matrices

$$
E_{01},E_{02},E_{10},E_{12},E_{20},E_{21},
E_{00}-E_{11},E_{11}-E_{22}
$$

with labels $0,\ldots,7$, where $E_{ij}$ has its single nonzero entry
equal to one at row $i$, column $j$. The form is
$\operatorname{Tr}_3(AB)$, exactly the metric of the native
three-colour check. Evaluate the six tree tensors on the ordered colour
tuples

$$
\begin{gathered}
(0,0,2,2,6),\quad(0,0,2,3,4),\quad(0,0,2,6,2),\\
(0,1,2,2,5),\quad(0,2,0,2,6),\quad(0,2,0,3,4).
\end{gathered}
$$

Direct matrix multiplication gives

$$
\begin{pmatrix}
0&4&0&4&4&4\\
0&1&0&1&0&0\\
-4&-4&-4&-4&0&0\\
0&0&0&-2&-1&-1\\
4&0&4&4&0&4\\
1&0&0&0&0&1
\end{pmatrix},
\qquad \det=128.
$$

Thus evaluation on $\mathfrak{sl}_3$ is injective on the complete
universal five-leg tree space. For each fixed input/output Taylor pattern,
the connected Ward coefficient is a rational linear combination of these
six universal tensors. If its **complete** $\mathfrak{sl}_3$ colour
tensor is zero, all six rational coefficients are zero. Consequently it
vanishes for every metric Lie algebra, independently of its rank or
additional invariant tensors.

Raising output colour indices does not weaken the argument: the invariant
form is nondegenerate, so raising or lowering them is an invertible map on
the external tensor space. No source, trace or supercharge is rescaled.

## 3. Three external legs: the one-loop term

For an element $a$, $\operatorname{ad}_a$ means the linear map
$x\mapsto[a,x]$. The Killing form is
$\operatorname{Tr}_{\mathfrak g}(\operatorname{ad}_a
\operatorname{ad}_b)$. Skew adjointness with respect to the invariant
symmetric form and cyclicity of the ordinary matrix trace give

$$
\begin{aligned}
\operatorname{Tr}_{\mathfrak g}
(\operatorname{ad}_a\operatorname{ad}_b\operatorname{ad}_c)
&=-\operatorname{Tr}_{\mathfrak g}
(\operatorname{ad}_a\operatorname{ad}_c\operatorname{ad}_b),\\
2\operatorname{Tr}_{\mathfrak g}
(\operatorname{ad}_a\operatorname{ad}_b\operatorname{ad}_c)
&=\operatorname{Tr}_{\mathfrak g}
\bigl(\operatorname{ad}_a[\operatorname{ad}_b,\operatorname{ad}_c]\bigr)\\
&=\operatorname{Killing}(a,[b,c]).
\end{aligned}
$$

This is valid without simplicity or positivity. Any one-cycle trivalent
three-leg graph reduces to this tensor: a double-edge bubble gives the
Killing form followed by the remaining bracket; the triangle gives half
that tensor; a self-edge is zero by antisymmetry. Invariance and Jacobi
identify the different placements and orientations. Thus the complete
one-loop graph space has dimension at most one.

The independent matrix calculation gives

$$
\operatorname{Killing}(a,b)=6\operatorname{Tr}_3(ab)
$$

on all 64 ordered basis pairs, and verifies the triangle identity on all
512 ordered triples. At the native tuple $(0,2,6)$,

$$
\operatorname{Tr}_{\mathfrak{sl}_3}
(\operatorname{ad}_{0}\operatorname{ad}_{2}\operatorname{ad}_{6})=6,
\qquad
\operatorname{Killing}(0,[2,6])=12.
$$

The universal one-loop tensor therefore has a nonzero
$\mathfrak{sl}_3$ evaluation. Complete vanishing of the two-input Ward
symbol forces its rational Taylor coefficient to vanish identically.

The Killing-to-native-metric factor need not equal six in another Lie
algebra. It is not carried across as an assumed normalization. The
coefficient multiplying the **universal Killing-bracket tensor** is what
the faithful three-colour test proves to be zero.

## 4. Scope and use in the spectral sequence

The tree and loop arguments together exhaust the second-order operator
identity. Their combination with the complete native Ward replay proves
the same identity for every metric Lie algebra, for the Taylor patterns
actually included in that replay. One must still establish that every
active pattern in a proposed cochain sector lies inside this finite
window. A claim at unrestricted derivative order is not established by
this certificate.

For a first-corrected cycle $Q_0O_0=0$,
$Q_0O_1+Q_1O_0=0$, the first-order Ward identity on gauge invariants and
the new second-order identity give the continuation
$\bar P_0O_0,\;\bar P_1O_0+\bar P_0O_1$. Its second residual is

$$
Q_2\bar P_0O_0+Q_1(\bar P_1O_0+\bar P_0O_1)
=-\bar P_0(Q_2O_0+Q_1O_1)-Q_0\bar P_1O_1.
$$

The identity holds for **every** allowed $O_1$. No homogeneous
correction has been fixed or removed. The first-order Ward theorem,
the required module structure, and the relevant Taylor-slot bound remain
separate inputs to any representation-theoretic consequence.

For the existing $F_4,S^7$ task, the source inventory has already selected
Taylor diagram $(5,5,3,3)$. Its adjacent dimensions
$217297,62866,8553$ already include that selection. The present universal
colour argument therefore supplies no further dimension reduction and
does not decide the incoming second differential.

## Independent reproduction

This proof and verifier were developed by the separate internal analytic
review agent. They reconstruct the defining matrices, every commutator,
all six tree evaluations and all adjoint triangles directly; they import
no production structure constants or Ward residuals.

```sh
python -B algorithms/su3_second_reverse_ward_20261207/universal_colour.py \
  --out /tmp/universal-colour.json
cmp /tmp/universal-colour.json \
  algorithms/su3_second_reverse_ward_20261207/data/universal-colour.json
```

The [exact output](data/universal-colour.json) records every tree reduction,
all matrix entries, the determinant, and the independent one-loop control.
