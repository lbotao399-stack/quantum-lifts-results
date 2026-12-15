# Complete classical descendant inputs

This file concerns the native relative Taylor complex and `Q0`. It proves
no quantum Ward identity and makes no statement about a new Sp4 class.
All tuple entries and factorial coefficients are the existing repository
conventions: a letter is `(a,b,S)`, with `S` an increasing subset of
`{0,1,2}`, and its parity is `(len(S)+1) mod 2`.

## The actual eleven positive generators

The positive noncompact part of the BPS commutant has two translations,
three odd translations and six positive odd linear substitutions. The
compact flavour and dotted generators are treated by the complete
`SU(3) × SU(2)` highest-weight equations. In `descendants.py` the native
single-letter actions are as follows.

| Generator | Condition | Output letter | Exact coefficient |
|---|---|---|---|
| `z_translation`, plus | always | `(a+1,b,S)` | `a+1` |
| `z_translation`, minus | always | `(a,b+1,S)` | `b+1` |
| `theta_translation`, `i` | `i` absent from `S` | `(a,b,sorted(S+i))` | `(-1)^(number of entries of S greater than i)` |
| `odd_linear`, plus, `i` | `i` in `S` | `(a+1,b,S without i)` | `(a+1)*(-1)^(number of entries of S greater than i)` |
| `odd_linear`, minus, `i` | `i` in `S` | `(a,b+1,S without i)` | `(b+1)*(-1)^(number of entries of S greater than i)` |

An absent condition gives zero. On a multitrace, an odd generator acquires
the sign of every preceding odd native letter, including letters in earlier
traces. The resulting expression is reduced with the existing graded
cyclicity, symplectic reversal and graded permutation of trace factors.

These are the published actions `outside` and `substitution(increase=True)`
in the public `algorithms/dual_singlets_20261118/so8_instanton_sources.py`
and `so8_level24_descendant.py`, respectively, at the pinned public source
commit `9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9`. Their application does
not change the native normalization. The literal Taylor convention is also
specified by Chang–Lin, *Words to describe a black hole*,
[arXiv:2209.06728](https://arxiv.org/pdf/2209.06728), equations (2.7)–(2.10)
and Table 1. The identification of the positive algebra uses its usual
Poincare-generator decomposition, not an assumption of quantum protection.

## Exact chain-map identities

Write the single-letter matrix as its native Taylor coefficient. The
following formulas use the same `(a,b,S)` indexing and graded matrix
commutator; the first-jet matrices are written out to avoid identifying
them with differently normalized physical fields.

For the plus translation, the literal coefficient of the commutator with
`Q0` is

```
Q0(z_translation_plus(letter)) - z_translation_plus(Q0(letter))
  = (1,0,()) * letter - (-1)^parity(letter) * letter * (1,0,()).
```

For the minus translation it is

```
Q0(z_translation_minus(letter)) - z_translation_minus(Q0(letter))
  = (0,1,()) * letter - (-1)^parity(letter) * letter * (0,1,()).
```

For an odd translation it is

```
Q0(theta_translation_i(letter)) + theta_translation_i(Q0(letter))
  = -(0,0,(i,)) * letter + letter * (0,0,(i,)).
```

For either dotted direction of the odd linear substitution it is exactly

```
Q0(odd_linear_alpha_i(letter)) + odd_linear_alpha_i(Q0(letter)) = 0.
```

These identities follow directly by sorting the ordered theta subsets in
the coefficient expansion of `Q0 Psi = Psi^2`. Every split with both
subletters nonzero occurs on both sides. For a total translation, the only
extra splits are the two endpoint splits containing the indicated new
first jet; the displayed graded commutator is their complete sum. An odd
linear substitution preserves the nonzero-letter condition, so it has no
endpoint defect. Extending by the graded Leibniz rule gives an inner
derivation on each trace for a translation. Graded cyclicity makes that
trace zero, and the same conclusion holds for arbitrary products of traces.
Thus all eleven maps induce genuine maps on the complete finite and formal
`Q0` cohomologies.

The two kinds of positive odd generator satisfy

```
theta_translation_i * odd_linear_alpha_j
  + odd_linear_alpha_j * theta_translation_i
  = delta_ij * z_translation_alpha.

theta_translation_i * theta_translation_j
  + theta_translation_j * theta_translation_i = 0.

odd_linear_alpha_i * odd_linear_beta_j
  + odd_linear_beta_j * odd_linear_alpha_i = 0.
```

The translations commute with these positive generators. These statements
are identities on the native letter module; they do not require choosing
a colour rank or cohomology representative. The reverse odd linear action
is included only for algebraic controls and possible future explicit
identifications. It is not an additional positive descendant direction.

`verify_descendants.py` independently expands `Q0` before taking traces and
checks the displayed defects. Its generic receipt records 79 admissible
letters, 1,343 free-letter identities, 395 explicit inner-derivation
defects, 6,399 positive odd anticommutators and 19,414 invariant-trace checks
over 1,142 distinct canonical controls. There are zero finite-colour
evaluations and zero new target-sector computations in that receipt.

## Complete predecessor coverage

Every nonempty word in positive noncompact generators ends in one of the
eleven elementary maps. Its argument is a class in the entire immediate
predecessor cohomology. Therefore the sum of the images of all eleven maps
from **complete predecessor weight spaces** contains every longer
descendant. No finite truncation in descendant-word length is needed.

One must retain non-highest-weight components of each predecessor. Tensor
products and odd generator images can create a highest-weight vector from
components that are not individually highest weight. The constructor uses
`NativeWeightSpace`; its full factor and ancestor weights are combined
before the target highest-weight test.

Because every generator is also a formal chain map, its image on a formal
class lies in the complete formal image of the target. Once that entire
image is included in the joint excluded span, it is sufficient to apply
the elementary maps to a complete complement representing
`H_finite / image(H_formal)` in each predecessor. This is a quotient
identity, not an assumption that the predecessor has no formal cohomology.

For the proposed lower weight `(1,1,7,2,2)`, the eleven immediate
predecessors, all at length 11, are

```
(0,1,7,2,2), (1,0,7,2,2),
(1,1,6,2,2), (1,1,7,1,2), (1,1,7,2,1),
(0,1,8,2,2), (0,1,7,3,2), (0,1,7,2,3),
(1,0,8,2,2), (1,0,7,3,2), (1,0,7,2,3).
```

This list follows from charges alone and contains no target dimension,
rank, candidate or lift answer. A formal trial must regenerate its own
task-specific list from the frozen generic rules after disclosure.

## The single joint quotient

`primitive.py` expresses the complete formal image, every required proper
product, all eleven complete descendant images, and every applicable frozen
family image in the **same complete full-weight finite cohomology**. Let
`joint` denote exactly that column list and `highest` the inclusion of the
complete target highest-weight cohomology, using the existing code names.
The exact primitive-fortuity dimension is

```
rank([joint, highest]) - rank(joint).
```

The selected native representatives come from `highest`. Each reported
native dual annihilates every incoming boundary and every column of
`joint`, and pairs with the selected representatives by an identity matrix.
`primitive_verify.py` reconstructs every product and descendant independently
and checks these exact rational ranks and pairings. Historical completeness
of the frozen-family list remains a separately pinned review requirement;
the program does not infer novelty from an empty image list.
