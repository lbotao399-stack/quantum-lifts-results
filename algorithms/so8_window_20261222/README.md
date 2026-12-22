# Triality and a first differential in $SO(8)$

[Classical ranks](RANKS.md) · [All native blocks](data/native.csv.gz) · [Level counts](data/levels.json) · [Checks](receipt.txt)

In the [relative Taylor complex](../n4_d2_20261219/WARD.md) of undeformed $\mathcal N=4$ SYM, the first nonzero map through level $j=2(E+J_L)=24$ pairs two singlets at 24. Here $E$ denotes energy and $J_L$ the left spin component. Write transposed Taylor row lengths as $A=1,B=2,\ldots$ with letter number in the subscript. In native order, the two dotted counts precede the three flavour counts. Both spaces are even under orthogonal reflection.

$$
d_1\colon CCCB_{10}\longrightarrow BBBBB_{10},
\qquad
(1,1;3,3,3)\longmapsto(2,2;2,2,2).
$$

The source is an independent classical generator. The target is a product of five quadratic rows. The corresponding product of four rows survives. Triality excludes its only possible first image from the two copies of $CCC_8$.

## Three counts

The trace algebra is the restriction of stable orthogonal classes. The marked algebra includes the quartic Pfaffian as well. Proper products allow *all* positive classical factors. The counts include the unit in cohomology and both subalgebras.

| $j$ | Charges | Nonzero signed length blocks | Classical | Trace | Marked | Proper products | Survivors |
|---|---:|---:|---:|---:|---:|---:|---:|
| 22 | 360 | 1,830 | 245,532 | 144,300 | 237,678 | 243,930 | 245,532 |
| 23 | 390 | 2,022 | 433,488 | 249,576 | 420,078 | 431,592 | 433,488 |
| 24 | 475 | 2,582 | 761,177 | 429,514 | 737,887 | 759,029 | 761,175 |
| Through 24 | 2,978 | 13,131 | 1,753,749 | 1,017,620 | 1,699,502 | 1,740,397 | 1,753,747 |

The classical dimensions outside the trace and marked subalgebras are $736\,129$ and $54\,247$. The quotient by proper products has dimension $13\,352$. Its intersection calculation with the trace image leaves
$$
1\,753\,749-1\,017\,620-1\,740\,397+1\,012\,065=7\,797
$$
classes modulo the sum of trace classes and proper products. Quotienting the full algebra by the span of proper products and the two dotted translations leaves 1,918 components, including the unit.

In addition to the four basic invariants, there are **four lowest copies** modulo proper products and all Taylor translations.

| Lowest type | First level | Reflection | Components including the allowed translations through 24 | Fate |
|---|---:|---|---:|---|
| $CC_6$ | 12 | odd | 4,879 | survives |
| $CCC_8$ | 18 | even and odd | $2\cdot431$ | survives |
| $CCCB_{10}$ | 24 | even | 1 | paired by $d_1$ |

The quartic Pfaffian hook adds 2,055 components outside the trace algebra. Thus the same quotient has dimension $4\,879+2\cdot431+1+2\,055=7\,797$.

## Triality

The automorphism group of the $D_4$ diagram permutes three outer roots. At $CCC$ the only cohomologies are two reflection-even copies at length six and one copy of each reflection sign at length eight. The length-six space is trivial under triality, since the three transpositions are conjugate and one acts as the identity.

For the order-three element, [triality.py](triality.py) uses the twining character formula. Folding by the three-cycle sums each orbit of outer roots and retains the central root. On a permutation cycle of length $k$ the adjoint contributes the trace of the $k$th power of the twisted torus element. For $3\nmid k$ the zero-weight trace is one. The six fixed roots give the six short roots of the orbit system at power $k$. For $3\mid k$ the zero-weight trace is four. Each orbit of three roots contributes three times the orbit sum at power $k/3$. Multiplying these characters against the folded Weyl denominator extracts the three-cycle trace on the invariants. The induced traces on $CCC$ cochains in increasing length are
$$
(0,0,0,0,2,9,13,3,3,5),\qquad 2-9+13-3+3-5=1.
$$
Thus the trace on length eight is $1-2=-1$. This two-dimensional space is the irreducible standard representation. The one-dimensional $BBBB_8$ is trivial. The bracket and invariant form in the ordered action commute with triality, so $d_1$ vanishes on $CCC_8$ over the rationals.

## The nonzero image

[The first-map calculation](first.cpp) uses the [ordered strips](../g2_window_20261221/ARROW.md#ordered-first-kernel) with the $D_4$ adjoint Casimir in [the same colour frames](../adjoint_paths_20261222/README.md). Each source contains a single double letter. Only its interaction with a single can contribute. The target has only singles. The ranks below use both reflection signs together, before the reflection test.

| Source | Cochains | Incoming | Outgoing | Kernel modulo incoming | Target cochains | Target incoming | With $Q_1\ker Q_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $CCC_8$ | 57 | 29 | 26 | 2 | 12 | 11 | 11 |
| $CCCB_{10}$ | 649 | 504 | 144 | 1 | 29 | 28 | 29 |

The last row gives $649-504-144=1$. A dual killing all incoming target columns pairs with a source cycle with residues $-74$ at 251 and $-20$ at 239 in the respective frames. The exact incident ranks lift both kernels over the local rings. Thus the full rank is one. This reasoning uses the rational triality test for the preceding zero.

Use the [Taylor selection rule](../g2_window_20261221/ARROW.md#translations-and-cutoff) with all homogeneous corrections. A first nonzero order $r$ from $t$ requires $t_3\ge 2+r$. Neither $CC_6$ nor the basic rows can act. Both other types have $t_3=3$. The result extends to translations by the translation identity, and to products by the page derivation under the [ordered product hypotheses](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The first pair is at the cutoff, so no multiple with a positive factor or translate of it enters the window. The remaining page is spanned by products and translates of surviving generators. This gives all formal perturbative fates through 24. No physical instanton matrix is inferred.

## Replay

Use Python with NumPy and python-flint, C++17, patch and Accelerate or OpenBLAS. Keep assertions enabled.

~~~sh
python3 -Bu verify.py
python3 -Bu replay.py smoke
python3 -Bu replay.py full
python3 -Bu ../adjoint_paths_20261222/control.py
~~~

The short run recomputes both maps and their parent diagrams. The full run regenerates every signed and trace-only row and compares product routes as well as ranks. The last command repeats the first maps with the [Python Taylor construction](../adjoint_paths_20261222/control.py).
