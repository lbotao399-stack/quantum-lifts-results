# Two products lost on the diagonal in four colours

[Singlet calculation](README.md) · [Split and product check](hidden.py) · [Diagonal check](colour4.py) · [Receipt](control.txt)

In the ordered relative $SU(4)$ complex, take positive charge conjugation and twelve letters. Use [transposed Taylor rows](../../su_windows_20261220/PROOF.md) with $A=1,B=2,\ldots$. At EEEB the Cartan restriction of the stable products has rank 218 over the field with 251 elements. Two further independent directions are visible before restriction. Together these products span the entire classical cohomology at this sign and length.

## Product minors

Use the same [signed path frames](../../su4_window_20261221/level30/RANKS.md#exact-signed-ranks) on both sides of every product and split. The signed cochain modules have free lifts over the rationals with denominator prime to 251. Here $4\cdot18<251$. Equations between matrices in this section are reduced modulo 251 unless specified otherwise.

Start with the scalar invariants of degrees two through four. At degree four include the product of quadratics as well as the quartic. Use all one-box translation and horizontal multiplication paths between the spaces in [plan.txt](plan.txt). Each row gives the diagram, length, maximum number of columns retained and whether to save the result. [mixtures.cpp](../transfer/mixtures.cpp) takes fixed linear combinations after each step. The coefficients are the centred residues of the successive outputs of `mt19937` seeded at 251. Only the resulting minors are used. Every column is a rational product after lifting those integer coefficients. [Streamed multiplication](../transfer/streamcup.hpp) is compared entry by entry to the full multiplication matrix whenever the output has fewer than 9,000 cochains.

At each final space adjoin the sixty columns to the classical split from eleven to twelve. Omit the independent pivot coordinates of the preceding split. Nilpotence makes the omitted columns redundant. For the two [rank tests](../transfer/kernel.cpp) one obtains

| Top | Length-eleven dimension | Preceding rank bound | Augmented rank | Nullity | Output rows |
|---|---:|---:|---:|---:|---:|
| EDDB | 184,464 | 99,128 | 85,387 | 9 | 128,506 |
| EEEA | 106,739 | 46,383 | 60,407 | 9 | 108,607 |

The nine relations in each case are checked on every output row. Projection onto the sixty product coordinates has rank nine in both cases. The dimension contributed by the products is at least
$$
85\,387-(184\,464-99\,128)=
60\,407-(106\,739-46\,383)=51 .
$$
Independently, the [diagonal algorithm](colour4.py) generates the entire marked algebra by translation and multiplication through the same shapes. Its two images have rank 50 each in this field. Hence each space has a nonzero product class with zero restriction. This argument needs no rational upper bound on the diagonal ranks.

## Why the two classes remain independent at EEEB

Both classes are killed by all Taylor lowerings. Lowering commutes with restriction and every one-box predecessor has injective restriction. The following table uses the [signed splits through 30](../../su4_window_20261221/level30/data/su4-30.json.gz), the [additional EEDA row](../../su4_window_20261221/level31/data/ranks-251.txt) and diagonal minors.

| Top | Predecessor | Cochains | Incoming | Outgoing | Diagonal rank |
|---|---|---:|---:|---:|---:|
| EDDB | DDDB | 10,020 | 7,728 | 2,292 | 0 |
| EDDB | EDCB | 39,309 | 30,110 | 9,187 | 12 |
| EDDB | EDDA | 16,030 | 12,094 | 3,925 | 11 |
| EEEA | EEDA | 72,927 | 47,168 | 25,705 | 54 |
| EEEA | EEE | 6,606 | 4,263 | 2,339 | 4 |

Translate the EDDB kernel class by the vertical strip in rows two and three. Translate the EEEA kernel class in row four. For the contraction $D$ of a [Taylor lowering followed by an append](../../su_windows_20261220/PROOF.md#taylor-lowering), the two eigenvalues at EEEB are
$$
2(15+1)-\big((5-2)+(5-3)+1\big)=26,\qquad
16-(2-4)=18 .
$$
The exchange of the two appended slots acts by $-1$ in the exterior strip. The two-slot lowering argument also uses the one-box step from EDDB to EEDB, with coefficient $15-(5-2)=12$. All three coefficients are units. Thus the two Pieri images are nonzero by the lowering identity on the starting tensors. They have distinct eigenvalues and both still have zero restriction. They are independent of any 218 columns with independent restrictions.

At EEEB the length-eleven upper bound is zero, fixing the rank of the incoming split at twelve to $344\,503$ over both fields. The outgoing minor has size $355\,786$. Therefore
$$
218+2=220=700\,509-344\,503-355\,786 .
$$
The left side is a lower bound over the rationals as well. Adjoin the 220 product columns to the incoming split and lift an independent minor. Subtracting the same incoming rank gives the lower bound without lifting any presumed kernel of the rational restriction. The right side gives the matching upper bound. In particular the entire length-twelve homogeneous freedom in this projection consists of boundaries and stable products.
