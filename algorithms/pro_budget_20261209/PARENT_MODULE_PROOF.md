# Direct complete parent module, without companion transport

The rank and native charge conventions are those of
`discovery_identity_20261205/REVIEW_PRIMITIVE_ROUTE.md`. Write its existing
first flavour count as `k=2N-1`, with `N>=3`. The complete parent has
dotted-first weight `(1,1,k,2,2)`, letter length `k+4`, and coordinate degree
`k+6`. All the following are uniform statements. No new rank-specific
dimension, identity, rank, primitive or quantum result was computed.

## Exhaustive branching

The dotted highest partition is `(1,1)` and the flavour highest partition
is `(k,2,2)`. In the polynomial `GL(2|3)` tensor category used by the pinned
primitive proof, the odd flavour partition is transposed. Its coordinate
partition is `(3,3,1 repeated k-2 times)`. Tensoring with the dotted
partition adds exactly two boxes in distinct rows by the vertical-strip
Pieri rule. Equal row lengths force the following six and only six choices:

| Complete coordinate diagram | Odd-first highest native weight, dotted first | Native Casimir |
| --- | --- | --- |
| `(4,4,1 repeated k-2 times)` | `(1,1,k,2,2)` | `12-k^2` |
| `(4,3,2,1 repeated k-3 times)` | `(1,0,k,3,2)` | `6-k^2` |
| `(4,3,1 repeated k-1 times)` | `(1,0,k+1,2,2)` | `8-k^2-2k` |
| `(3,3,2,2,1 repeated k-4 times)` | `(0,0,k,4,2)` | `-4-k^2` |
| `(3,3,2,1 repeated k-2 times)` | `(0,0,k+1,3,2)` | `-k^2-2k` |
| `(3,3,1 repeated k times)` | `(0,0,k+2,2,2)` | `-k^2-4k` |

Each branching multiplicity is one. The base diagram's content sum is
`(-k^2+k+8)/2`. The two added boxes contribute respectively
`5`, `2`, `3-k`, `-3`, `-k-1`, and `-2k-1`. Substituting these into the
unchanged native formula `-(k+6)+2*(sum of contents)` gives the six entries.
All are distinct for odd `k>=5`. The only additional possible equality
among the middle entries would require `k=6`, outside this domain.

The complete native complex is a subquotient of the same polynomial tensor
category as the accepted primitive proof. Its characteristic-zero tensor
semisimplicity and full `GL(2|3)` equivariance are the inherited hypotheses.
Consequently these six modules exhaust every class contributing to this
even highest weight. They are not selected from a partial list of examples.

## Complete Casimir action and independent literal identity

The new helper applies all twenty-five original supermatrix-unit terms to
every relation in the independently certified complete quotient. It pairs
the result with every complete quotient detector. This gives the entire
Casimir matrix, not a selected scalar coefficient. For each of the six
distinct allowed eigenvalues it solves the complete rational kernel. The
union must have full rank equal to the entire quotient dimension. Every
eigenspace, including zero and undesired modules, remains in the output.

There is a separate coefficientwise check using the published suspended
odd operators. On a vector satisfying all three even raising equations,
the even Casimir is its complete highest-weight value. The two odd matrix
units obey their full anticommutator, which is the sum of their diagonal
units. Hence the full native Casimir equals

```text
(n_plus^2+n_minus^2+n_plus-n_minus
 -theta1^2-theta2^2-theta3^2-2theta1+2theta3
 -3(n_plus+n_minus)-2(theta1+theta2+theta3)) * the full input
 -2 * the sum of all six native A_i,a B_i,a actions on that input.
```

Here `A` and `B` are precisely the pre-existing suspended forward/reverse
operators, with the reverse operator equal to minus the standard odd
matrix unit. Every term of all six actions is retained. The helper requires
this separate action formula to equal the full twenty-five-term polynomial
coefficient by coefficient. On the parent its scalar term is
`-k^2-4k-16`; on the published companion it is `-k^2-4k`.

The Casimir is even, commutes with the classical differential and all even
raising maps, and preserves the complete finite identity ideal. Its action
therefore descends to the connecting quotient. Since the source length
`k+4` is odd, the pinned stable symplectic theorem makes that quotient the
entire finite classical cohomology at this complete highest weight.

## Primitive obligations after module determination

The desired first module has the parent itself as its odd-first highest
line and its least possible even-coordinate occupation. Positive-energy
linear odd generators cannot produce that lowest-energy line. This is a
complete irreducible-module conclusion, not an inference from a few zeros
on a representative. No statement about the other five modules is inferred.

Removing every removable corner of the desired diagram gives exactly
`(4,3,1 repeated k-2 times)` and `(4,4,1 repeated k-3 times)`. Their full
odd-first highest weights are `(1,0,k,2,2)` and `(1,1,k-1,2,2)`. Both complete
translation-predecessor cohomologies must be computed. If either is nonzero,
the complete translation image must be included jointly; this helper does
not declare it zero.

The existing uniform first-identity proof makes every proper product at
this parent length a stable specialization. It uses the full minimal
Pfaffian polynomials and their distinct leading pair-trace coefficients;
no truncated polynomial is used in the new calculation. Combining a
fortuity detector with complete predecessor decisions excludes the whole
joint product/descendant span in the desired module. The frozen accepted-
family span and semantic novelty comparison remain additional obligations.

The direct parent route thus removes companion transport and every compact
highest projector. It does not remove finite identities, discarded
modules, descendants, known families, quantum channels or resource costs.
