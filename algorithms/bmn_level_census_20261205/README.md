# Derivative-free cohomology at level 30 for Sp(3) and G₂

The seven native letters are the three scalars, three matter fermions and the field strength. The level is twice the sum of the three flavour degrees. At level 30 there are 27 dominant flavour triples per group. The exact unsigned cochain counts give 171 nonempty flavour and spin blocks for $Sp(3)$ and 170 for $G_2$. The spin label is $2J$, equal to the number of matter fermions plus twice the number of field strengths. [Character calculation](characters.py) · [All symplectic blocks](data/Sp3.zip) · [All exceptional blocks](data/G2.zip)

The complete two-flavour classical cohomology consists of proper products. Its fortuitous quotient and its quotient by proper products both vanish at every spin. In the table the column indexed by $b$ has flavour highest weight $(15-b,b,0)$. All spin labels omitted from the table have zero cohomology.

| Group and spin | $b=0$ | $b=1$ | $b=2$ | $b=3$ | $b=4$ | $b=5$ | $b=6$ | $b=7$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $Sp(3)$, $2J=1$ | 0 | 16 | 21 | 26 | 24 | 22 | 15 | 8 |
| $Sp(3)$, $2J=3$ | 0 | 0 | 0 | 1 | 3 | 2 | 3 | 1 |
| $G_2$, $2J=1$ | 0 | 5 | 4 | 3 | 3 | 2 | 1 | 1 |

At level 30 the symplectic Cartan images of universal proper products have dimensions $73589,86039,9371,80$ at spin labels $1,3,5,7$. Their total leaves a signed difference of $169249-169079=170$ in five flavour highest weights. [All product ranks and index comparison](CARTAN_KERNEL.md#symplectic-proper-products-and-the-native-index)

All 170 nonempty $G_2$ blocks are resolved. The only nonzero cohomology occurs at $2J=1,3,5,7$ with dimensions $8431,10759,2656,80$. All $21926$ classes are proper products. Restriction to the colour Cartan has rank $21543$, kernel dimension $383$ and cokernel dimension $6572$. The kernel dimensions at $2J=3,5$ are $155,228$. [Full flavour spectrum](data/flavour-spectrum-G2.json) · [Boundary and proper-product calculations](THREE_FLAVOURS.md#the-final-exceptional-columns) · [Cartan restriction](CARTAN_KERNEL.md#the-complete-exceptional-restriction-map)

All 171 nonempty $Sp(3)$ blocks are resolved. At $(7,5,3)$ the multiplicities at spin labels three and four are $99$ and $0$. The 99 closed proper products have Cartan rank $97$. [Final boundary and product minors](THREE_FLAVOURS.md#the-final-symplectic-column) [The $(6,5,4)$ column](THREE_FLAVOURS.md#the-symplectic-column-at-654) The spin-one Cartan restriction has rank $73589$ and cokernel dimension $4585$. At spin label seven the 80 proper products map injectively to the 6051-dimensional Cartan space. At spin label five all $9371$ classes are proper products and Cartan restriction is injective. [Spin-five boundary and restriction](THREE_FLAVOURS.md#complete-symplectic-cohomology-at-spin-label-five) At spin labels two and six every cohomology class vanishes. [Spin two](THREE_FLAVOURS.md#the-complete-symplectic-row-at-spin-label-two) [Flavour columns](THREE_FLAVOURS.md) · [Spin seven](SPIN_SEVEN.md) · [Spin six](SPIN_SIX.md) · [All level-30 blocks](data/level-coverage.json) · [Symplectic spin-one restriction](CARTAN_KERNEL.md#symplectic-spin-one-restriction) · [Complete spin-one row](THREE_FLAVOURS.md#completion-of-the-symplectic-spin-one-row) · [Native specialization at spins one and seven](CARTAN_KERNEL.md#specialization-on-native-cohomology-at-spins-one-and-seven) · [$(6,6,3)$ spin-two ranks](THREE_FLAVOURS.md#the-symplectic-second-spin-block-at-663)

Multiplication into symplectic level 30 by the first-flavour quadratic scalar trace has rank $47640$ from level 26. Its square and cube have ranks $11982$ and $2653$ from levels 22 and 18. The three kernels vanish. [Native source spectra and multiplication minors](CARTAN_KERNEL.md#quadratic-scalar-multiplication-into-symplectic-level-30) The polarized scalar image at spin five has dimension $4320+720=5040$. [All scalar products at spin five](CARTAN_KERNEL.md#all-scalar-factors-at-symplectic-spin-five)

The complete two-flavour windows with at most two marked slots at levels 18, 22, 26 and 30 have exact colour characters, native boundary witnesses and proper-product bases. [Derivation and registered comparison](TWO_IMPURITY.md)

## Perturbative survival at level 30

The native scalar, one-fermion and field-strength graviton components are denoted by $u,v,w$. At trace degrees $2,4,6$ their respective rational ranks in cyclic words are $(6,8,3)$, $(15,24,10)$ and $(28,48,21)$. Acting on the fully polarized scalar traces with the native supersymmetry $Q^m_+$ gives the first and second odd Taylor derivatives. The rational coefficient matrices express all $49+102+34=185$ named components in their span, with every cyclic-word coefficient checked. [Rational decompositions](data/perturbative-products.json) · [Native word calculation](perturbative_products.py)

Each component of the single trace $\operatorname{Tr}(dC)^p$, with $C$ the native superfield and $p$ the trace degree, has zero positive-order variation. Its order-$n$ kernel retains at least $3n-(n+1)=2n-1>0$ relative odd factors at coincidence. Total odd Taylor derivatives annihilate those differences. The colour trace only contracts the Lie algebra factors after this vanishing. The quantum product therefore supplies a closed completion for every certified product at either gauge group. An incoming differential of order $r$ would require $1\le r\le\min(n_+,n_-)=0$, since both dotted degrees vanish. Consequently these classical products are independent on the final perturbative page, including products with zero colour Cartan restriction. [Marked product and single-graviton proof](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4695) · [Charge bounds](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L5575)

For $G_2$ the full permanent spectrum has dimension $8431+10759+2656+80=21926$. It includes all $155+228=383$ classes in the Cartan kernel. For $Sp(3)$ the full permanent spectrum has dimension $73589+86209+9371+80=169249$. It includes all $170$ classes in the spin-three Cartan kernel. [Full symplectic rank calculation](THREE_FLAVOURS.md#the-final-symplectic-column) Across both groups the independent native catalogue check verifies every factor and all $95+598=693$ two-flavour product witnesses. [Product census](data/graviton-survival.json) · [Independent native check](graviton_survival.py)

Using the pinned kernel source above as the file `main.tex`, run

~~~sh
python -B perturbative_products.py --repository "$production" --kernel-source main.tex --verify data/perturbative-products.json
python -B graviton_survival.py --repository "$production" --verify data/graviton-survival.json
~~~

## Cochains

For a permutation of the letters, each cycle of length $k$ contributes the adjoint character evaluated on the $k$th power of the torus element. In the flavour character choose one of the seven letters for that cycle. An odd letter contributes the sign $(-1)^{k-1}$. Multiply by the permutation class size and divide by the factorial of the cochain length. Extract the colour singlet by the constant term after multiplication by the Weyl denominator. The three-variable alternant extracts the flavour highest weights. Retaining the fermion counter separately resolves boson–fermion cancellations. All 594 flavour and spin counts, including each fermion coefficient, agree with the archived character calculation. Their sums are 1350612 and 360698 highest-weight cochains respectively. [Independent source tables](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/bmn_rank_certificates_20261117/evidence/inputs)

## Cycles and boundaries

With third flavour degree zero the letters are $X=\phi_1$, $Y=\phi_2$ and $\psi_3$. The native classical differential fixes $X,Y$ and gives $Q_0\psi_3=[X,Y]$. Since $[X,Y]=[X+uY,Y]$ for a scalar variable $u$, graded cyclicity gives

$$
Q_0\operatorname{Tr}\!\left((X+uY)^{d-1}\psi_3\right)
=\operatorname{Tr}\!\left((X+uY)^{d-1}[X+uY,Y]\right)=0 .
$$

Every coefficient of this trace and of $\operatorname{Tr}((X+uY)^d)$ is a universal closed cochain. The product witnesses use at least two positive-degree factors. On the Cartan every boundary vanishes. The signed-permutation Weyl group of $Sp(3)$ acts on three Cartan coordinates. For $G_2$ the group permutes three coordinates of sum zero and can reverse all their signs. Averaging the two symmetric-power characters and the exterior-power character counts every Cartan invariant of each weight. The stored product minors attain those dimensions. [Product witnesses and Weyl calculation](cartan_products.py)

For the ordinary weight $(8,7,0)$ of $Sp(3)$, the cochain dimensions in increasing spin are $315,2258,3397,2521,1237,346,34,0$. Direct substitution of noncommuting Lie matrices gives consecutive boundary ranks $315,1811,1586,925,312,34$. The Cartan product ranks are 132 at spin one and 10 at spin three. In particular,

$$
2258-315-1811=132,\qquad
3397-1811-1586=0,\qquad
2521-1586-925=10 .
$$

At the same ordinary weight of $G_2$ the cochain dimensions are $71,526,846,659,351,116,14,0$. The six boundary ranks are $71,436,410,249,102,14$. The sole nonzero cohomology dimension is $526-71-436=19$, again attained by proper products. In every weight, the two adjacent minor orders and the independent product minor order sum to the exact cochain dimension at each spin. This proves all the stated ranks over the rationals. Every multitrace used for a boundary is an actual invariant cochain. Rank saturation also accounts for all exceptional finite-colour invariants.

The nonzero minors first give the dimensions on ordinary weights. Each two-row flavour representation contains every intervening two-flavour weight once. Subtracting the preceding ordinary weight therefore gives its highest-weight multiplicity. The product subspace is flavour invariant by polarization, so this subtraction also applies to the product quotient. The independent check expands each symbolic commutator before evaluating its traces and exterior signs. It reproduces 12058906 symplectic and 820610 exceptional boundary entries. [Native calculation](two_flavours.py) · [Independent calculation](review.py)

The two-flavour calculation covers 32 nonempty highest-weight and spin blocks per group. The other 139 symplectic and 138 exceptional blocks have three nonzero flavour degrees. Their dimensions are included in the archives.

## Reproduction

Use the [native checkout](https://github.com/lbotao399-stack/quantum-lifts-results/tree/c778cd7c3ceb72ad8082d791b2aee5f0df082164) as `production`, with the Python dependencies of its BMN rank package. From this directory, set `scratch` to a writable absolute path.

~~~sh
mkdir -p "$scratch/lib"
native="$production/algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
for n in 6 7
do
  c++ -std=c++17 -O3 -shared -fPIC -DTRACE_FRAME_MATRIX_SIZE="$n" -DTRACE_FRAME_PRIME=1000003 \
    "$native/bmn_derivation_rank_v1.cpp" -o "$scratch/lib/bmn_derivation_rank_v1_d${n}_p1000003.dylib"
done
for g in Sp3 G2
do
  dir="$scratch/$g"
  mkdir -p "$dir"
  python -B characters.py --group "$g" --level 30 --out "$dir/characters.json"
  python -B cartan_products.py --group "$g" --level 30 --out "$dir/cartan.json"
  python -B two_flavours.py --repository "$production" --libraries "$scratch/lib" --group "$g" --level 30 --out "$dir/boundaries"
  python -B review.py --repository "$production" --libraries "$scratch/lib" --group "$g" \
    --characters "$dir/characters.json" --cartan "$dir/cartan.json" --boundaries "$dir/boundaries" --out "$dir/review.json"
  unzip -p "data/$g.zip" review.json | cmp - "$dir/review.json"
done
~~~
