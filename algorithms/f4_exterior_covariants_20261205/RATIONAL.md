# Characteristic-zero middle cohomology of the level-36 F4 source

In the sixth-power second-source sector of the relative holomorphic jet complex, the classical differential $Q_0$ has rational ranks

$$
10007 \xrightarrow[\operatorname{rank}\,3016]{Q_0} 3720
      \xrightarrow[\operatorname{rank}\,703]{Q_0} 704.
$$

The [original closed product](../f4_complete_source_20261124/closed_product_rational.json) generates the one-dimensional middle cohomology.

The [rational primitive solver](FIBRES.md) evaluates all 6991 free predecessor coordinates, decomposes a native middle cochain, and gives exact ranks for both projections of the boundary image.

## A rational functional on every boundary

Extract the coefficient of the oriented second jet $Y_{23}$. It vanishes identically on all 1869 middle cochains of first-jet shape $(4,3,3,2)$. On the 1851 cochains of shape $(4,4,3,1)$ it equals four times the original highest covariant. Take the 1851 specified evaluations on the original colour generators at 43 integral quadruples of first jets. Multiplication by 81 clears the native metric denominators. The determinant of this integer middle table is 756 modulo 1009. [Middle basis proof](../f4_third_jet_injection_20261205/MIDDLE.md) · [Registered test](INTEGER_TEST.md) · [Integer table](data/rational/middle.i64.gz)

Choose weights on the columns of that table so that the first 1850 native rows pair to zero. The last row pairs to the nonzero integer recorded in the detector. Dividing the functional by its value on the last native cochain gives the functional that selects that cochain's coefficient. Every entry and the primitive integer weight vector are supplied. [Exact solve](rational_separator.py) · [Weights and point indices](data/rational/detector.json.gz)

| Native predecessor | Rows | Rational pairings equal to zero |
|---|---:|---:|
| Third jet $(3,3,3,2)$ | 234 | 234 by flavour |
| Third jet $(4,3,3,1)$ | 670 | 670 |
| Symmetric $(3,3,2,2)$ | 714 | 714 by flavour |
| Alternating $(4,2,2,2)$ | 858 | 858 by flavour |
| Symmetric $(4,3,3)$ | 604 | 604 |
| Alternating $(4,4,2)$ | 749 | 749 |
| Alternating $(3,3,3,1)$ | 649 | 649 |
| Symmetric $(3,3,3,1)$ | 656 | 656 |
| Alternating $(4,3,2,1)$ | 2417 | 2417 |
| Symmetric $(4,3,2,1)$ | 2456 | 2456 |

The original flavour couplings give identically zero $Y_{23}$ coefficient on 1806 rows. On the remaining 8201 rows the calculation pairs all $8201\cdot1851=15180051$ integer entries with the weights. Every result is exactly zero. [Native integer images](integer_images.py) · [Integer archives and digests](data/rational/pairings.json)

A separate reconstruction uses forward ordered trace words, signed permutations of the original Albert tensor arms, and adjoint structure constants for the inserted brackets. It checks all 15,180,051 incoming integer entries and all $1851^2=3426201$ integer entries of the middle table. [Trace reconstruction](review_integer_traces.py) · [Albert reconstruction](review_integer_graphs.py) · [Coverage receipts](data/rational/native-review.json)

For the original 87-term product, substituting $Q_0Y_{ij}=[X_i,X_j]$ gives zero coefficient for every alternating trace of three first jets at each fixed pair of spectators. The normalized rational functional evaluates to $243/2$. Independent multiplication with the original oriented Albert tensors reproduces all 1851 product entries. [Original evaluations](data/rational/product.json) · [Independent product, closure and pairing calculation](review_rational.py)

The [original incoming minor](data/incoming-ranks.json) has order 3016 and determinant 207 modulo 1009. Its rational rows are independent. The [terminal primitives and Cartan evaluation](../f4_terminal_saturation_20261205/RIGHT_INVERSE.md) give outgoing rank 703. Since $Q_0^2=0$, every boundary belongs to the 3017-dimensional middle kernel. The functional vanishes on every boundary and is nonzero on the closed product. Hence

$$
3016\leq \operatorname{rank}_{\mathbb Q} Q_{0,\mathrm{in}}
\leq (3720-703)-1=3016,
\qquad
\dim_{\mathbb Q} H_{\mathrm{middle}}=3720-703-3016=1.
$$

The [matched-product construction](../f4_complete_source_20261124/D03_PROOF.md) supplies a formally closed completion of this 87-term product. It also gives a nonzero class modulo $\hbar$ in regular formal cohomology. Indeed, if the completion differed from $\hbar$ times a closed series by an exact regular series, its constant coefficient would be $Q_0$ of the constant coefficient of a primitive. The rational functional would then give both zero and $243/2$. Possible $\hbar$-torsion depends on incoming higher differentials.

## Homogeneous solutions in the original cochains

Use the ordered [3016 pivot rows and columns](data/incoming-ranks.json) of the [rational action](rational_image.py). For each of the other 6991 predecessors, take its evaluations at those columns. In the square pivot matrix replace pivot row $i$ with this row. Its determinant divided by the original determinant is the coefficient of pivot predecessor $i$. Subtract the resulting combination of pivot predecessors from the chosen predecessor. Its image vanishes on the pivot columns. Evaluation there is injective on the entire incoming image by the equality of ranks just proved, so its image is zero on all 3720 coordinates.

The free predecessor coordinates of these 6991 relations form the identity. Subtracting their free-coordinate multiples from any kernel vector leaves a relation among the independent pivot rows, hence zero. The relations are therefore a rational basis. The corresponding basis over the field of 1009 elements gives $6991\cdot3720=26006520$ directly verified zero residuals. [Modular reconstruction of every relation](homogeneous.py) · [Receipt](data/rational/homogeneous-modular.json)

For example, zero-based predecessor 3152 is alternating $(4,4,2)$ row 72, and predecessor 2533 is symmetric $(4,3,3)$ row 57. Both have identically zero second projected component. In the first component the two integer rows sum to zero at **all 1851** independent tests. Their first numerators are $-4170528$ and $4170528$. Their sum is an exact homogeneous predecessor.

The 3016 pivot images and the closed product give a basis of the 3017-dimensional outgoing kernel. For a closed middle cochain, multiply its selected coefficient by $2/243$ to obtain its product coefficient in this basis. Subtract that multiple of the product and solve on the same 3016 pivot columns for a predecessor. Adding any of the 6991 homogeneous directions gives every primitive of the boundary part. For the outgoing equation the [703 terminal primitives](../f4_terminal_saturation_20261205/RIGHT_INVERSE.md) supply a particular solution whenever the Cartan obstruction vanishes.

## Replay

Run in this directory with NumPy, SciPy and python-flint. Each signed 64-bit gzip table is little-endian in native row order. The table columns are the detector's zero-based point-colour indices.

```sh
python -B review_rational.py --replay-product
python -B homogeneous.py
scratch=$(mktemp -d)
for family in third-4331 433-sym 442-alt 3331-alt 3331-sym 4321-alt 4321-sym
do
    for kind in traces graphs
    do
        python -B "review_integer_$kind.py" --family "$family" \
            --archive "data/rational/$family.i64.gz" --detector data/rational/detector.json.gz \
            --checkpoint "$scratch/review-$kind-$family.json"
    done
done
for kind in traces graphs
do
    python -B review_integer_middle.py --kind "$kind" --frame data/rational/middle.i64.gz \
        --detector data/rational/detector.json.gz --checkpoint "$scratch/review-middle-$kind.json"
done
python -B review_receipts.py --replays "$scratch"
```

To regenerate the primary data, evaluate both kinds of middle cochains with `integer_frame.py --folder "$scratch/middle" --first 20261208500 --last 20261208546 --kind "$kind"`. Then run

```sh
python -B rational_separator.py --folder "$scratch/middle" --points 46 \
    --frame "$scratch/middle.npz" --write "$scratch/detector.json.gz"
for family in third-4331 433-sym 442-alt 3331-alt 3331-sym 4321-alt 4321-sym
do
    for kind in traces graphs
    do
        python -B integer_images.py --family "$family" --folder "$scratch/$family" \
            --last 20261208543 --kind "$kind"
    done
    python -B integer_obstruction.py assemble --family "$family" --detector "$scratch/detector.json.gz" \
        --checkpoint "$scratch/$family" --archive "$scratch/$family.i64.gz"
    python -B integer_obstruction.py test --family "$family" --detector "$scratch/detector.json.gz" \
        --archive "$scratch/$family.i64.gz"
done
python -B integer_obstruction.py product --detector "$scratch/detector.json.gz"
```
