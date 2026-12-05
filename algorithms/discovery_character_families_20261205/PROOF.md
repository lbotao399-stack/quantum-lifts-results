# Exact family characters and lossless fortuity screening

All native notation and normalizations are inherited from
[`../discovery_character_20261205/PROOF.md`](../discovery_character_20261205/PROOF.md).
The five-weight order, divided-Taylor alphabet, omitted constant ghost,
fermion signs, even-group highest weights, `Q0`, letter count `Y`, stable
trace complex and finite identity complex are unchanged. This file proves
the additional SU and odd-SO character and specialization statements.

The family parameter has its existing meaning: defining dimension for
`SU(N)` and `SO(N)`, rank with defining dimension `2N` for `Sp(N)`.

## 1. Why a permutation cycle contributes one adjoint character

The projector onto the gauge-invariant part of an adjoint tensor power is
the group average. For a permutation with cycle lengths `k_1,...,k_s`,
the trace of that permutation followed by the tensor-power group action
is the product of the adjoint traces at `g^(k_1),...,g^(k_s)`. This follows
by contracting the matrix index of each tensor factor with the next one
around its permutation cycle. A cycle of length `k` contracts to

```text
sum R(g)_(i1,i2) R(g)_(i2,i3) ... R(g)_(ik,i1)
    = Tr(R(g)^k)
    = character_adjoint(g^k).
```

Integration gives the trace of this permutation on the full invariant
tensor space. Fermionic signs do not alter this colour identity: they
enter separately through antisymmetrization of the external odd species.

## 2. SU(N): inclusion-exclusion is over cycles

As a representation,

```text
End(V) = adjoint + trivial.
```

Thus a cycle of length `k` contributes

```text
character_adjoint(g^k) = p_k(g) p_k(g^-1) - 1.
```

The product over all cycles expands by selecting either its first term or
its `-1` term in each factor. Keeping a subset of cycles gives
`p_cycles(g) p_cycles(g^-1)`, with sign

```text
(-1)^(number of omitted cycles).
```

The sign does **not** depend on the sum of the omitted cycle lengths.
For example, a transposition has one cycle of length two. In SU(3),

```text
integral p_2(g) p_2(g^-1) = character_(2)((2))^2
                            + character_(1,1)((2))^2
                          = 1^2 + (-1)^2
                          = 2,
invariant permutation trace on adjoint^tensor2 = 2 - 1 = 1.
```

Two cycles of length one instead give

```text
integral [p_1(g)p_1(g^-1)-1]^2 = 2 - 2*1 + 1 = 1.
```

Both are checked independently as sign-sensitive controls.

The power-sum-to-Schur expansion and Haar character orthogonality give,
for each retained cycle type,

```text
integral p_cycles(g) p_cycles(g^-1)
  = sum over partitions lambda of sum(cycles), len(lambda)<=N
      [symmetric_group_character(lambda,cycles)]^2.
```

It is legitimate to compute the integral over U(N). The adjoint integrand
is invariant under the scalar U(1), so it descends to the same projective
unitary action as the SU(N) adjoint. Equivalently, in each balanced
power-sum product the two Schur partitions have the same degree; distinct
partitions of that degree cannot differ by a nonzero determinant power.

At `N>=sum(cycles)` all partitions occur. Symmetric-group character
orthogonality then gives exactly

```text
sum_lambda character(lambda,cycles)^2
  = product_k k^(m_k) m_k!,
```

where `m_k` is the multiplicity of cycles of length `k`. The constructor
uses this stable identity; the independent checker sums the literal
rim-strip characters instead, including at stable comparison rank.

## 3. Odd SO(N): no epsilon sector survives in adjoint tensors

For SO(N), the adjoint is `Lambda^2(V)`. A cycle of length `k` has character

```text
(p_k^2 - p_(2k))/2.
```

Expand this product over all cycles and sum the fundamental tensor
characters over Schur shapes with every row even and with at most `N`
rows. Each such Schur representation contains precisely one O(N)
invariant. This is the complete SO(N) result when `N` is odd.

There are two equivalent reasons that the determinant/epsilon sector is
absent. First, an adjoint tensor power of length `Y` has `2Y` defining
indices. An odd number of epsilon tensors in odd dimension consumes an
odd number of indices; adding paired contractions preserves odd parity,
so it cannot fill `2Y` indices. An even number of epsilon tensors reduces
to a signed sum of Kronecker pairings.

Second, when `N` is odd, `-identity` has determinant `-1`, and every
orientation-reversing orthogonal transformation is `-identity` times an
SO(N) transformation. It acts on `V^tensor(2Y)` as
`(-1)^(2Y)=1`. Therefore SO(N) and O(N) have exactly the same invariant
subspace in this tensor power. The adjoint symmetrizers and all external
species projectors preserve that equality.

For even SO(N) this proof fails: the epsilon tensor has even defining
degree and can produce genuine additional invariant sectors. In
particular, the Pfaffian sector cannot be silently dropped. The public
driver rejects every even SO parameter instead of applying this formula
outside its proved domain. SO(3) is also rejected under the research
programme's scan restriction.

## 4. Species projectors and all jets

The complete species cycle indices are applied to these invariant
permutation traces. Bosonic species use symmetric powers; fermionic
species use exterior powers with the sign
`(-1)^(number_of_positions-number_of_cycles)`. This is a different sign
from the SU cycle-subtraction sign and is handled at a separate step.

The constructor performs the cycle-index arithmetic with integer
numerators and factorial denominators, checking exact divisibility. The
independent checker uses rational coefficients throughout. Both retain
all native letter contents and every dotted/flavour Weyl-difference term.
The previously published native content construction is reused without
modification. It includes derivative-free and full-jet weights alike.

In particular, no SU charge-conjugation component is discarded. The new
SU screen reports the complete specified highest-weight space, containing
both charge-conjugation components where both occur. The known primitive
SU(3) control is contained in that whole space; its smaller historically
selected charge-conjugation block is not substituted for the screen.

## 5. Stable dimensions and surjective trace restriction

For SU(N), Schur partitions in the balanced `End(V)` character of `Y`
letters have at most `Y` rows. Rank/defining dimension at least `Y`
therefore gives the stable dimension. The subtraction of the trivial
summand cannot require a larger rank. The implementation uses
`max(3,Y)` to keep every public comparison inside the allowed family.

For Sp(N), comparison rank `max(3,Y)` includes every possible Schur shape
of defining degree `2Y`. For odd SO(N), comparison defining dimension
`max(5,2Y+1)` is odd and exceeds `2Y`, so it also includes every relevant
shape. These conservative choices are sufficient for every species and
highest-weight projection. At fixed total weight, these reported
dimensions equal those in a single large-rank complex covering all
lengths; no length-dependent differential is introduced.

Trace generation is complete in all three admitted cases:

- SU adjoint tensors are traceless parts of balanced defining/dual tensor
  powers. Invariant contractions pair defining and dual indices. Their
  permutation cycles give traces. Any paired epsilon contractions reduce
  to the same pairings; length-one traces vanish by tracelessness.
- Sp adjoints are symmetric pairs of defining indices. The symplectic
  first fundamental theorem supplies all pairings. Degree-two contraction
  vertices form cycles, giving traces with the inherited reversal signs.
- Odd SO adjoints are antisymmetric pairs of defining indices. By the
  preceding epsilon argument their invariant contractions are all O(N)
  pairings. Again every contraction graph is a union of cycles and hence
  of traces, with the inherited orthogonal reversal signs.

Thus specialization from the stable trace space onto each finite-colour
cochain space is surjective. Taking repeated-species projections and
highest multiplicity spaces for the even reductive raising groups
preserves surjectivity in characteristic zero. The exact identity-space
dimension at each length is the stable dimension minus the finite one.

## 6. The fortuity conclusion

The native `Q0` is a derivation compatible with trace specialization and
the even raising groups. Its identity kernel is a subcomplex. The complete
connecting-map proof in the preceding Sp screen therefore applies
unchanged to each admitted family:

```text
H^Y(C_finite) / image[H^Y(C_stable)] -> H^(Y+1)(I_finite)
```

is injective, and

```text
0 <= dim(fortuitous quotient at Y)
  <= min(dim(C_finite at Y), dim(I_finite at Y+1)).
```

The implementation reports exact zero only if the displayed upper bound
is zero. It never treats a positive bound as a cocycle, nor sets ordinary
cohomology to zero. Stable acyclicity is not assumed. This proves that
omitting exactly the excluded blocks is lossless for classical
fortuitous discovery in the complete registered highest-weight domain.

The SU and SO formulas extend the prefilter; they do not supply the
remaining native differentials, primitive exclusions or quantum maps.
The already earned three-family solver gate is not awarded a second time.
