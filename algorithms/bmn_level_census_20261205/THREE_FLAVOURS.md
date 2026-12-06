# Three-flavour cohomology at level 30

The seven letters, the spin label $2J$ and the classical differential $Q_0$ are those of the [level census](README.md). The following are multiplicities at flavour **highest weight**. Every displayed class has a representative that is a product of at least two universal closed traces of positive degree. The fortuitous and primitive quotients vanish on these columns. Each triple gives the multiplicities at $2J=1,3,5$ in that order. Every other spin in a solved column has zero cohomology.

| Flavour highest weight | $Sp(3)$ | $G_2$ |
|---|---:|---:|
| $(13,1,1)$ | $(27,0,0)$ | $(7,0,0)$ |
| $(12,2,1)$ | $(46,25,0)$ | $(7,6,0)$ |
| $(11,3,1)$ | $(55,53,0)$ | $(6,10,0)$ |
| $(11,2,2)$ | $(19,58,0)$ | $(0,14,0)$ |
| $(10,4,1)$ | $(53,72,0)$ | $(5,10,0)$ |
| $(10,3,2)$ | open | $(0,21,3)$ |
| $(9,5,1)$ | open | $(3,6,0)$ |
| $(8,6,1)$ | open | $(2,4,0)$ |
| $(7,7,1)$ | open | $(1,2,0)$ |

## Calculation

For ordinary weight $(x,y,z)$, an irreducible polynomial flavour representation of highest weight $(a,b,c)$ contributes once for each integer $p$ satisfying

$$
a\ge p\ge b\ge x+y-p\ge c,\qquad p\ge x\ge x+y-p .
$$

These are the interlacing conditions for restriction to two and then one flavour. Applying them separately at every spin and fermion number gives the exact cochain dimensions. The independent calculation uses the Weyl character formula and the archived unsigned cochain counts. [Ordinary weights and Cartan products](three_flavour_products.py) · [Independent character and trace calculation](review_three.py)

The closed factors are the native symmetrized scalar traces $u_n$, the traceless one-fermion components $v_n$ and the mixed field-strength and two-fermion components $w_n$ for $n=2,4,6$. Each factor is checked against the unreduced symbolic $Q_0$. On a common Cartan all classical boundaries vanish. An integral Cartan substitution gives the even letters ordinary coordinates and the odd letters exterior generators. A nonzero minor of the proper products at prime $1000003$ gives the same lower bound over the rationals.

For the opposite bound, insert the native noncommuting Lie matrices and apply $Q_0$ to actual trace sources of the specified charge. All target fermion degrees occupy distinct column blocks of a single evaluation matrix. In particular both terms in the variation of a source containing the field strength and a matter fermion contribute to the same source row. If the two adjacent minor orders and the proper-product minor order sum to the complete cochain dimension, all three ranks are exact over the rationals. This argument includes finite-colour identities and any exceptional invariant outside the trial trace span. [Native boundary construction](three_flavours.py)

At ordinary weight $(10,4,1)$ the symplectic cochains have dimensions $1118,5579,7798,5799,2188,263$. The successive boundary ranks are $1118,4084,3714,1925,263$. Thus

$$
5579-1118-4084=377,\qquad
7798-4084-3714=0,\qquad
5799-3714-1925=160 .
$$

At ordinary weight $(10,3,2)$ the exceptional cochains have dimensions $505,2700,4588,3944,1680,286$. The boundary ranks are $505,2118,2470,1397,283$. The three nonzero cohomology dimensions are

$$
2700-505-2118=77,\qquad
3944-2470-1397=77,\qquad
286-283=3 .
$$

Multiplication by the three-flavour Weyl denominator recovers the highest weights in the table. The proper-product subspace is invariant under flavour rotation, and the alternation uses only complete ordinary weights. Including the earlier two-flavour results, this calculation covers 54 of 171 nonempty symplectic blocks and 83 of 170 exceptional blocks. The earlier exceptional singlet is recorded separately in the [native calculation](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/bmn_rank_certificates_20261117). [Charge inventory](three_flavour_inventory.py)

## Reproduction

Set the native checkout and compile the two libraries as in [the two-flavour reproduction](README.md#reproduction). Each archive contains the ordinary-weight source words, graded evaluation specifications, full-rectangle hashes, named proper products, nonzero minor determinants and the independent review. The reviewer expands the commutators symbolically before matrix multiplication, checks $Q_0^2$ on every selected source, and evaluates the Cartan products by antisymmetrizing their ordered odd coordinates. It reproduces 51214361 symplectic and 132835351 exceptional boundary entries. [Symplectic certificates](data/three-Sp3.zip) · [Exceptional certificates](data/three-G2.zip)

~~~sh
for g in Sp3 G2
do
    dir="$scratch/three-$g"
    mkdir -p "$dir/native" "$dir/published"
    unzip -q "data/three-$g.zip" -d "$dir/published"
    unzip -p "data/$g.zip" characters.json > "$dir/characters.json"
    for packet in "$dir/published/"[0-9]*.json
    do
        set -- $(python -c 'import json,sys; print(*json.load(open(sys.argv[1]))["weight"])' "$packet")
        python -B three_flavours.py --repository "$production" --libraries "$scratch/lib" \
            --characters "$dir/characters.json" --weight "$1" "$2" "$3" --out "$dir/native"
        cmp "$packet" "$dir/native/$(basename "$packet")"
    done
    python -B review_three.py --repository "$production" --libraries "$scratch/lib" \
        --out "$dir/review.json" "$dir/native/"*.json
    python - "$dir/review.json" "$dir/published/review.json" <<'PY'
import json, sys
def records(path):
    with open(path) as src:
        return sorted(json.load(src), key=lambda row: row["weight"])
assert records(sys.argv[1]) == records(sys.argv[2])
PY
    python -B three_flavour_inventory.py --two "data/$g.zip" --three "data/three-$g.zip"
done
~~~
