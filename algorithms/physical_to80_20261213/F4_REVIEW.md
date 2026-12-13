# Independent review of the complete four-ghost calculation

**The complete pure-ghost and dotted-spin kernel has dimension 30112 after
pairing with every nine-scalar singlet.** This verifies the domain reduction
in [the production packet](../f4_to80_20261213/). It does not decide the
third differential or earn a new gate. The matter and differentiated-scalar
equations, both homogeneous dual directions, and both source compatibility
conditions remain mandatory.

## Complete scalar multiplicities

The nine-scalar flavour singlet has colour shape `(3,3,3)`. The independent
calculation uses the exterior-character determinant, with complete tensor
products in each term:

\[
\begin{aligned}
\operatorname{ch}S_{(3,3,3)}\mathfrak g
={}&(\operatorname{ch}\Lambda^3\mathfrak g)^3
-2\operatorname{ch}\Lambda^2\mathfrak g\,
   \operatorname{ch}\Lambda^3\mathfrak g\,
   \operatorname{ch}\Lambda^4\mathfrak g\\
&+\operatorname{ch}\Lambda^1\mathfrak g
   (\operatorname{ch}\Lambda^4\mathfrak g)^2
 +(\operatorname{ch}\Lambda^2\mathfrak g)^2
   \operatorname{ch}\Lambda^5\mathfrak g\\
&-\operatorname{ch}\Lambda^1\mathfrak g\,
   \operatorname{ch}\Lambda^3\mathfrak g\,
   \operatorname{ch}\Lambda^5\mathfrak g.
\end{aligned}
\]

Here `ch` denotes the weight character, so the equation computes integer
multiplicities and constructs no state operator. Full integer polynomial
multiplication gives 87385 distinct weights. Every coefficient is positive
and invariant under each simple Weyl reflection. The complete 1152-term
Weyl alternant gives **190 irreducible types and 16151 copies**. Their
dimension sum is

\[
\sum_\lambda \text{multiplicity}(\lambda)\dim V_\lambda
=\prod_{i,j=1}^{3}\frac{52+j-i}{7-i-j}
=321034823460.
\]

Every one of the 190 multiplicities agrees with the production input,
including types with zero final ghost partner. The source, full
decomposition and exact character digest are in
[f4_schur333.py](f4_schur333.py) and [f4_schur333.json](f4_schur333.json).

## Direct completeness of A3 and A4

Use the existing native bracket contraction, original trace metric `B`,
Casimir, and positive contravariant form from
[TENSORS.md](../f4_seventh_extension_20261212/TENSORS.md).
The independent checker verifies all 1326 exterior two-slot inputs and
9735 output coefficients of the literal identity

\[
\text{bracket}^{\mathsf t}\text{bracket}
=\sum_{a,b}B^{ab}\operatorname{ad}(e_a)\otimes
                          \operatorname{ad}(e_b)
\quad\text{on }\Lambda^2\mathfrak g.
\]

The superscript `t` is transpose in the original bilinear trace form.
Summing this identity over every pair of exterior slots gives
`(Casimir-18r)/2` for the transpose square on degree `r`. The native
anti-automorphism reverses the bracket sign; consequently the adjoint in
the positive contravariant form has square

\[
\text{bracket contraction}^{\dagger}
\text{bracket contraction}
=\frac{18r-\text{Casimir}}2.
\]

All 52 elementary Casimir actions equal 18. The anti-automorphism is checked
on all 2704 ordered colour pairs. Positivity is certified by the four
Cartan pivots `4,3,2/3,1/2` and all 48 positive root-line norms. Thus the
kernel consists exactly of the maximal-Casimir summands. The independent
complete exterior decompositions give

| Exterior degree | Full dimension | Unique maximal-Casimir type | Casimir | Kernel dimension | Bracket rank |
|---|---:|---|---:|---:|---:|
| 3 | 22100 | (0,0,2,0) | 54 | 19448 | 2652 |
| 4 | 270725 | (0,0,2,1) | 72 | 205751 | 64974 |

Both summands have multiplicity one. This verifies the required
irreducibility of `A3` and `A4` directly from native identities and exact
characters. [Code](f4_exterior_review.py) ·
[Complete exterior decompositions and receipts](f4_exterior_review.json).

## Why the first-leg test is complete

Interior multiplication commutes with the bracket contraction when the
latter's remaining exterior slots carry the interior multiplication.
Therefore deleting one slot of any vector in `A4` lands in `A3`.
The mixed and spin outputs consequently have first factor `A3`, not an
arbitrarily selected part of the exterior cube.

Both operations are colour-equivariant. Their outputs from a highest vector
are highest vectors. A highest tensor with irreducible first factor `A3`
is determined by its contraction against the lowest line, since every
positive-root action transfers to the other factor. Vanishing of that
contraction therefore tests the entire output. The mixed output's other
factor is the complete adjoint tensor exterior cube; the spin output's
other factor is the complete exterior fifth power.

The native lowest words are `(11,12,42)` and `(11,12,18,42)`. Prepending
colour 18 to the former and sorting gives the latter with positive sign.
For first factor `A4`, every admissible seed has weight
`lambda-(0,0,2,1)` and satisfies the four raising powers `(1,1,3,2)`.
Together with its complete second-leg bracket equation, this is the full
highest-weight presentation, not a restricted seed family.

For `beta=wt(e_a)+wt(u3lowest)`, the inherited Casimir recurrence becomes

\[
\bigl(72-c(-\beta)\bigr)f_a
=\sum_{E>0,\,F=-E}2B^{EF}E
      \sum_b[F,e_a]^b f_b.
\]

The lowest three-ghost word is killed by every lowering operator, so only
the displayed action on `e_a` remains. The coefficient at colour 18 is the
seed. Nonpositive denominators away from a genuine lowest line give zero;
all other entries follow in triangular order. The rational checker detects
a recurrence cycle and checks every reconstructed second leg against the
bracket equation again.

On equal dotted ghost degrees `(4,4)`, the complete one-box transfer kernel
is exactly the dotted-spin singlet: a nontrivial finite-dimensional `SL(2)`
module has no raising-killed weight-zero vector. The checker evaluates the
full transfer and mixed contraction, with all original inverse-metric
entries and every exterior sign.

## Exact independent lower dimensions

The production reconstruction used eight declared prime fields. The
independent reviewer authenticated every saved modular seed file, checked
primality and all recurrence denominators, and matched every per-type modular
upper dimension. It then rebuilt the rational actions using sorted tuples
and inversion signs, independently of the production bit-mask arithmetic.

All 182 rational ghost columns passed. Their declared pivot rows form an
identity matrix, proving independence within every type. The complete
verification includes:

| Exact check | Number |
|---|---:|
| Scalar types, including zero ghost kernels | 190 |
| Types with nonzero ghost kernels | 97 |
| Independent rational ghost columns | 182 |
| Seed bracket rows | 19777 |
| Simple-root power equations | 728 |
| Reconstructed exterior-word coefficients | 1266212 |
| Full mixed output rows | 140126 |
| Full dotted-spin output rows | 276777 |

These row counts sum the literal equations checked separately for every
rational column; they are not asserted matrix ranks. The rational lower
dimensions equal the production modular upper dimensions in all 190 types.
All `F4` irreducibles are self-dual, as also checked by the native longest
Weyl action. Pairing every scalar copy with every ghost copy therefore gives
the exact invariant dimension

\[
\boxed{\sum_\lambda
  \text{scalar multiplicity}(\lambda)\,
  \text{ghost kernel multiplicity}(\lambda)=30112.}
\]

The checked rational input has SHA-256
`75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c`.
[Independent checker](f4_ghost4_review.py) ·
[All per-type checks](f4_ghost4_review.json).

## Replay and retained obligations

```sh
python3 -B algorithms/physical_to80_20261213/f4_schur333.py
python3 -B algorithms/physical_to80_20261213/f4_exterior_review.py
python3 -B algorithms/physical_to80_20261213/f4_ghost4_review.py \
  --input /path/to/restored/ghost4-work/exact-kernels.json
```

The last command requires the modular seed files named in that input and
every `mod<prime>.txt` log in the same restored directory. The character
calculation requires `python-flint`; the rational tensor reviewer uses the
Python standard library.

This proves the complete pure-ghost and dotted-spin domain. It supplies no
inhomogeneous matter solution, differentiated-scalar extension, or source
page quotient. In particular the two homogeneous dual freedoms and both
composed compatibility conditions must remain in the next solve. No score
or gate status is changed by this review.
