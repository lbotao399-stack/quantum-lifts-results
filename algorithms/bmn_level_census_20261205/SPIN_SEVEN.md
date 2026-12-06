# Level 30 at spin $2J=7$

For both $G_2$ and $Sp(3)$, the complete derivative-free classical cohomology at $2J=7$ has dimension 80. Its four flavour highest weights occur once each.

| Highest weight | Dimension | Multiplicity of the ordinary weight $(5,5,5)$ |
|---|---:|---:|
| $(8,4,3)$ | 35 | 2 |
| $(7,5,3)$ | 27 | 3 |
| $(7,4,4)$ | 10 | 1 |
| $(6,5,4)$ | 8 | 2 |

Every class is a product of one native $v_2$ and three native $w_2$ gravitons. Both the fortuitous quotient and the quotient by proper products vanish at all 27 dominant flavour weights. [Native factors](THREE_FLAVOURS.md) · [Product witnesses in ordinary weights](data/spin-seven-flavours.json)

## Balanced weight

At ordinary weight $(5,5,5)$ the two adjacent maps are the classical differential $Q_0$ from spin label eight to seven and from seven to six. The incoming ranks were determined at spin eight. For the outgoing ranks, apply the differential to native multitraces, evaluate the resulting cochains on noncommuting colour matrices and take a single linear map out of the direct sum of the target fermion degrees. A nonzero minor of these joint evaluations gives a rational lower bound on the outgoing rank. [Spin-eight calculation](BALANCED.md) · [Native witnesses, probes and independent reviews](data/spin-seven.zip)

| Group | Cochains | Incoming rank | Outgoing minor order | Determinant modulo 251 | Cartan product minor order | Determinant modulo 1000003 |
|---|---:|---:|---:|---:|---:|---:|
| $G_2$ | 7376 | 661 | 6707 | 113 | 8 | 682337 |
| $Sp(3)$ | 16123 | 1257 | 14858 | 208 | 8 | 567036 |

Nilpotence bounds the cohomology dimension above. On the Cartan all classical boundaries vanish, so the eight independent closed products bound it below. The bounds agree over $\mathbb Q$.

$$
7376-661-6707=8,\qquad 16123-1257-14858=8 .
$$

The independent replay expands $Q_0$ on every retained source, checks $Q_0^2=0$, builds the same joint rectangle from literal target traces and recomputes its minor. It reproduces 45942950 exceptional and 234162080 symplectic rectangle entries. [Native differential](compressed_images.py) · [Independent symbolic variation and trace evaluation](review_compressed.py)

## Flavour decomposition

The three components of $w_2$ form the defining flavour representation multiplied by the determinant character. The components of $v_2$ form its traceless endomorphisms, with one determinant factor. The three $w_2$ factors are even. Their symmetric cube has dimension ten, while the traceless $v_2$ has dimension eight. Multiplication in cohomology gives a flavour-equivariant map from this 80-dimensional tensor product, including its four determinant factors, to the spin-seven cohomology.

At weight $(5,5,5)$, a diagonal component of $v_2$ multiplies the product containing each $w_2$ component once. The three diagonal components obey one trace relation. Each of the six off-diagonal components fixes one cubic monomial by its charge. Thus the balanced weight in the domain has dimension $3-1+6=8$. The product minor proves injectivity there. The cohomology dimension proves surjectivity there.

Every polynomial irreducible flavour representation of degree 15 contains $(5,5,5)$. In the representation with highest weight $(a,b,c)$ that weight occurs $1+\min(a-b,b-c)$ times. The kernel and cokernel of multiplication are polynomial flavour representations of degree 15, so both vanish. Multiplying the domain weight character by the three-variable Weyl denominator gives the four rows above. Re-expanding their characters recovers every ordered weight. Direct Cartan evaluation checks the product multiplicity in every dominant ordinary weight. [Balanced-weight proof](BALANCED.md#detecting-every-flavour-representation) · [Character and Cartan calculation](spin_seven.py)

## Reproduction

Use the production checkout and Python environment specified in the [level census](README.md#reproduction). Set `scratch` to a new directory. The two independently regenerated reviews include their Cartan product determinants.

~~~sh
mkdir -p "$scratch/lib"
unzip -q data/spin-seven.zip -d "$scratch/seven"
unzip -q data/balanced.zip -d "$scratch/top"
native="$production/algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
for g in G2 Sp3
do
    case "$g" in
        G2) n=7; width=6850 ;;
        Sp3) n=6; width=15760 ;;
    esac
    c++ -O3 -std=c++17 -shared -fPIC -DTRACE_FRAME_MATRIX_SIZE="$n" -DTRACE_FRAME_PRIME=251 \
        "$native/bmn_derivation_rank_v1.cpp" -o "$scratch/lib/bmn_derivation_rank_v1_d${n}_p251.dylib"
    unzip -p "data/$g.zip" characters.json > "$scratch/$g-characters.json"
    python -B compressed_images.py --repository "$production" --libraries "$scratch/lib" \
        --characters "$scratch/$g-characters.json" --weight 5 5 5 --spin 7 --width "$width" \
        --out "$scratch/$g-boundary.json"
    cmp "$scratch/$g-boundary.json" "$scratch/seven/$g/boundary.json"
    python -B review_compressed.py --repository "$production" --libraries "$scratch/lib" \
        --packet "$scratch/$g-boundary.json" --top-review "$scratch/top/$g/top-review.json" \
        --out "$scratch/$g-review.json"
    cmp "$scratch/$g-review.json" "$scratch/seven/$g/review.json"
done
python -B spin_seven.py --repository "$production" --out "$scratch/spin-seven-flavours.json"
cmp "$scratch/spin-seven-flavours.json" data/spin-seven-flavours.json
~~~
