# A rational primitive for every terminal boundary

Number the [native terminal basis](data/minor.json) from 0 to 703. For rational coefficients in that order, the terminal cochain is a classical boundary precisely when

$$
8957952(c^{0}+c^{61})+1244160c^{90}=0.
$$

At every position from 1 through 703, the [primitive packet](data/trace-primitives.json.gz) supplies a length-thirteen cochain. Its image is the basis element at that position, with the Gram representative at position 0 subtracted once at position 61 and with coefficient `5/36` at position 90. Multiplying these primitives by the given coefficients and adding gives a rational solution of the entire outgoing equation. Every other solution differs from it by an arbitrary element of the 3017-dimensional middle kernel.

## The 540 transpositions

The first jets satisfy `Q0 X_i=0`, and the oriented second jet satisfies `Q0 Y_ij=[X_i,X_j]`. In each of 540 trace products one trace contains two slots from the same epsilon column. Interchanging their labels reverses the full alternation. Move the two slots past their neighbours by adjacent interchanges in that trace. At each move insert a single second jet in the position of the pair being swapped. For the surrounding words in first jets the elementary identity is

$$
Q_0\operatorname{Tr}_{26}(U Y_{ij} V)
=\operatorname{Tr}_{26}(U X_i X_j V)-\operatorname{Tr}_{26}(U X_j X_i V).
$$

Keep the original spectator traces at every move. The intermediate words cancel. The endpoints give twice the original cochain after the four prescribed epsilon contractions. Half this marked sum is its primitive. The interchange follows positions in the original word, so the entire source still has the original highest weight.

## The remaining two traces

In the native defining representation, the coefficient identity

$$
12\operatorname{Tr}_{26}(X^4)=\operatorname{Tr}_{26}(X^2)^2
$$

holds on all 35 degree-four Cartan monomials and extends by conjugation and density of regular semisimple elements. Polarizing it expresses the average of the 24 ordered four-letter traces as the sum of the three pairings of two ordinary traces, each with coefficient `1/36`. The independent checker multiplies the native colour matrices and verifies the polarized identity at all `52^4 = 7,311,616` ordered basis quadruples.

For each ordered quartic trace, subtract each permuted trace by an adjacent-interchange primitive and average these differences. Replace the remaining symmetric expression by the three pairings. Apply this operation to every quartic occurrence. The remainder now contains only the ten entries of the symmetric four-vector Gram matrix with entries `Tr26(X_i X_j)`. Expansion of all 20,736 flavour assignments gives the following exact polynomial identities. The Gram representative is the product of its leading three-dimensional determinant and its full determinant.

| Basis position | Original trace recipe | Remainder after applying the primitive |
|---:|---:|---:|
| 61 | 4969 | One Gram representative |
| 90 | 4934 | `5/36` times the Gram representative |

Both identities hold coefficient by coefficient on all 69 monomials of the Gram determinant product. The second checker reduces ordered trace words by their cyclic and reversed orders and the independently verified native quartic identity. The 542 trace primitives use 1419 marked terms before the original labelled alternations.

## The 161 cubic graphs

Each terminal graph has a native commutator in each half. Open the left one to obtain the supplied primitive. The graded derivation sends it back to the original terminal graph. Opening the right one gives another primitive. The verifier expands the two substitutions on all 270 distinct oriented half patterns. Every joining permutation and every extra cubic contraction is independent of the fields and commutes with this substitution.

The 703 resulting images are independent since each has coefficient one at a distinct nonzero basis position and all other changes lie at position zero. Every classical image vanishes on a commuting quadruple. The original Gram representative takes the integer value 8957952 there. Thus the outgoing rank is exactly 703 and its kernel has dimension `3720−703=3017`. This proof constructs the images and preimages directly in the native algebra. The rank of the incoming map from dimension 10007 remains between 3016 and 3017. Resolving it requires the boundary status of the last closed product. [Independent verifier](verify_primitives.py) · [Existing complete-kernel theorem](../f4_complete_source_20261124/D03_PROOF.md)
