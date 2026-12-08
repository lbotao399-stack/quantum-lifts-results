# The scalar and two highest spin rows at level 30

For both $Sp(3)$ and $G_2$, every derivative-free cohomology group at $2J=0,8,9$ vanishes at level 30. This includes all 27 dominant flavour weights. The symplectic scalar argument holds at every rank and every odd total scalar degree.

## Detecting every flavour representation

Let $(a,b,c)$ be a dominant flavour highest weight of total degree $3m$. The multiplicity of the **ordinary** weight $(m,m,m)$ is the number of integers $p$ satisfying

$$
\max(b,2m-b,m)\le p\le\min(a,2m-c).
$$

For $b\ge m$ the bounds are $b$ and $a$. For $b\le m$ they are $2m-b$ and $2m-c$. The multiplicity is therefore $1+\min(a-b,b-c)>0$. The differential is flavour equivariant. A vanishing balanced weight in cohomology implies vanishing of every irreducible summand. Here $m=5$. [Independent Weyl and interlacing counts](balanced_top.py)

## Explicit scalar primitives

Write $W$ for a word in the three scalar matrices. An exchange of two neighbouring distinct scalar letters changes the word by

$$
U\phi_i\phi_j V-U\phi_j\phi_i V=Q_0(U\,\epsilon_{ijk}\psi_k V)
$$
Here $i,j$ are fixed distinct flavour labels, $k$ is the remaining label, and $\epsilon_{ijk}$ is the sign of that ordering. Each other letter in $U,V$ is a scalar. Successive adjacent exchanges carry $W$ to its reversal. The corresponding one-fermion words sum with their signs to a primitive of $W-W^{\mathrm{rev}}$ in the free word algebra. In a representation preserving a nondegenerate bilinear form, transposition gives
$$
\operatorname{Tr}(W^{\mathrm{rev}})=(-1)^{|W|}\operatorname{Tr}(W),
$$
where $|W|$ is the word length. Every multitrace of odd total scalar degree has an odd-length factor. Apply half of the exchange sum to that factor and multiply by the other traces. This produces its exact native primitive. [Construction and 22143 free-word checks](scalar_boundaries.py)

For the symplectic algebra, lowering a defining-representation index with its invariant form makes each adjoint slot symmetric. Polarize any scalar invariant. By the first fundamental theorem for the symplectic group it is a linear combination of complete pairings of these defining-representation indices. Each vertex has two paired legs, so every contraction is a union of cycles and evaluates to a product of traces. Specializing the polarized arguments recovers the asserted primitive at finite rank. The same scalar vanishing also follows from symplectic Chevalley restriction and the simultaneous sign reversal in the Weyl group. [Chen and Ngô, Theorem 1.1](https://arxiv.org/abs/2102.01849)

For $G_2$ at ordinary weight $(5,5,5)$, the colour-singlet multiplicity in three copies of the fifth symmetric power of the adjoint is **7879**. It follows by multiplying the three symmetric-power characters and extracting the Weyl constant term. The exact source supplies 7879 odd scalar multitraces and their one-fermion primitives. Their evaluation determinant is **218 modulo 251**. The trace span thus fills the entire invariant cochain space in this weight, including all exceptional colour identities. The native symbolic differential checks all 209348 primitive terms. A separate seven-dimensional matrix calculation recovers all 62141673 values and the same determinant. This proves vanishing on the entire level-30 scalar row. [Native minor](scalar_trace_rank.py) · [Independent primitives, character and determinant](review_scalars.py) · [Full certificates](data/balanced.zip)

## The two highest spins

The unsigned character has no degree above $2J=9$. In the balanced component the native differential ranks and dimensions are

| Group | $\dim C_9$ | $\operatorname{rank}(Q_0:C_9\to C_8)$ | $\dim C_8$ | $\operatorname{rank}(Q_0:C_8\to C_7)$ |
|---|---:|---:|---:|---:|
| $G_2$ | 29 | 29 | 690 | 661 |
| $Sp(3)$ | 56 | 56 | 1313 | 1257 |

Here $C_s$ denotes the cochains of spin label $2J=s$ at this ordinary weight. All target fermion degrees enter each outgoing map. Nilpotence gives the upper bounds, and all four native minors are nonzero modulo $1000003$. Thus
$$
29-29=690-29-661=0,\qquad
56-56=1313-56-1257=0.
$$

The independent symbolic variations and exterior-matrix substitutions reproduce 1572132 exceptional and 5763269 symplectic entries. [Complete native calculation](balanced_top.py) · [Witness words and independent receipts](data/balanced.zip)

## Reproduction

Use the native checkout and environment in [the level census](README.md#reproduction). Run from this directory. The coverage file includes the independently published exceptional singlet and counts each nonempty block once. [All 594 positions](data/level-coverage.json) · [Coverage calculation](level_coverage.py)

~~~sh
unzip -q data/balanced.zip -d "$scratch/balanced"
native="$production/algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
c++ -O3 -std=c++17 -shared -fPIC scalar_trace_rows.cpp -o "$scratch/lib/scalar_trace_rows.dylib"
c++ -O3 -std=c++17 -shared -fPIC -DTRACE_FRAME_MATRIX_SIZE=7 -DTRACE_FRAME_PRIME=251 \
    "$native/bmn_derivation_rank_v1.cpp" -o "$scratch/lib/bmn_derivation_rank_v1_d7_p251.dylib"
python -B scalar_boundaries.py
python -B panel_minor.py
python -B scalar_trace_rank.py --repository "$production" --library "$scratch/lib/scalar_trace_rows.dylib" \
    --weight 5 5 5 --count 23000 --points 7887 --out "$scratch/scalars.json"
cmp "$scratch/scalars.json" "$scratch/balanced/G2/scalars.json"
python -B review_scalars.py --repository "$production" --libraries "$scratch/lib" \
    --packet "$scratch/scalars.json" --out "$scratch/scalars-review.json"
cmp "$scratch/scalars-review.json" "$scratch/balanced/G2/scalars-review.json"
for g in G2 Sp3
do
    unzip -p "data/$g.zip" characters.json > "$scratch/$g-characters.json"
    python -B balanced_top.py run --repository "$production" --libraries "$scratch/lib" \
        --characters "$scratch/$g-characters.json" --lowest 8 --out "$scratch/$g-top.json"
    python -B balanced_top.py review --repository "$production" --libraries "$scratch/lib" \
        --characters "$scratch/$g-characters.json" --packet "$scratch/$g-top.json" --out "$scratch/$g-top-review.json"
    cmp "$scratch/$g-top.json" "$scratch/balanced/$g/top.json"
    cmp "$scratch/$g-top-review.json" "$scratch/balanced/$g/top-review.json"
done
python -B level_coverage.py --repository "$production" --out "$scratch/level-coverage.json"
cmp "$scratch/level-coverage.json" data/level-coverage.json
~~~
