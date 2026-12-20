# One colour changes an entire physical first map

[Predictions before computation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/803a12603165b628020a1a043bce4daa2c99f1bf/algorithms/orthogonal_current_20261220/REGISTRATION.md) · [Identities and products](IDENTITIES.md) · [Native first image](PAIR.md) · [Physical current and charge one](PHYSICAL.md) · [Exact data](data.json) · [Reproduction receipt](receipt.txt)

Take the reflection-even sector of undeformed four-dimensional $\mathcal N=4$ SYM at $SO(N)$. In the [registered domain](REGISTRATION.md), $(a,b,c)$ is an odd-row flavour partition with $a\ge b\ge c\ge3$, $d=a+b+c$, $N\ge d-2$ and $j=2d$. The extra source has no dots, $Y=d-1$ letters and one matter fermion. At the matched physical charges keep the entire line of allowed spins, lengths and derivatives.

| $N$ | Multiplicity outside stable cohomology | Modulo stable classes and all products | First perturbative map | Fate of the extra source |
|---|---:|---:|---:|---|
| $d-2$ | 1 | 1 | rank 1 at order one | pairs with the four-row target |
| $d-1$ | 1 | 1 | 0 at all orders | survives, charge-one matrix also zero |
| $\ge d$ | 0 | 0 | 0 at all orders | absent already classically |

The same determinant controls both sides. The degree-$d$ relation exists at $N<d$. Its first current contact marks a mixed gaugino path. After that contact the determinant still has $N-d+2$ unused powers of the constant entry. Differentiation counts them, and contact subtraction removes one. The remaining factor $N-d+1$ is zero at the last colour with the class. At precisely this dimension the terminal operators already inject into diagonal-jet polynomials. Any leading physical image there would survive multiplication by all scalar invariants, in more independent directions than the source Ward identity permits. This last argument excludes arbitrary higher orders, including a physical instanton lift. At one colour less the target acquires exactly one direction lost on the diagonal. The contact fills it. Thus the physical rank agrees with the relative first-hit decision, without assuming agreement of the higher local kernels.

### Prospective tests

The multiplier uses the **formal** ordered pair and the registered singly marked operator. In the physical coefficient of $g_{\rm YM}^2$ it is multiplied by $-i/(64\pi^2)$ in the specified class frame. These are multiplicities per flavour component. For brevity the dimensions in this table are given at the first dimension in each triple, before pairing.

| $(a,b,c)$ | Defining dimensions | Source | Target | Predicted and verified multipliers at the first two dimensions |
|---|---|---:|---:|---|
| $(33,7,3)$ | 41, 42, 43 | 39,250,705 | 5,193,070 | $-840,0$ |
| $(31,9,5)$ | 43, 44, 45 | 970,912,395 | 93,652,395 | $-1650,0$ |
| $(29,11,7)$ | 45, 46, 47 | 11,884,948,440 | 966,389,401 | $-2604,0$ |

Each source at the second dimension has the same multiplicity and each target gains three. At the third dimension each source loses the extra copy. No other charge-conserving pairing is available. [data.json](data.json) also gives the incoming dimensions, all splits by dotted pairs and the survivor counts. The flavour dimension multiplying each result is
$$
 (a-b+1)(b-c+1)(a-c+2)/2.
$$

### Complete domain and low cases

The proof covers arbitrary equality of rows. [verify.py](verify.py) tests all 314 partitions in the domain through degree 47 against auxiliary spin characters. At $d=9$ the only partition is $(3,3,3)$. The $SO(7)$ multiplicities from $2J_L=2$ to $1$ to $0$ are $5,3,3$. The first map at the last step has rank one and native multiplier $-60$. At $SO(8)$ there is still an extra source but four targets and zero rank. At $SO(9)$ the source multiplicity is two, both stable. At $d=13$, the $SO(11)$ scalar highest counts are $22+1,11+1$ on $(7,3,3),(5,5,3)$ as in [the full census](../so11_window_20261220/README.md). Their multipliers are $-108,-126$. For the earlier [32-colour result](../orthogonal_first_relation_20261212/README.md) one has $32-33+1=0$. There is no admitted triple below degree nine and no lower-rank point omitted in the registered range. Other Taylor types, smaller dimensions at fixed triple and reflection-odd charges are outside it.

At each fixed rank the comparison is on the weak ray under [the stated spectral, local action and Ward hypotheses](PHYSICAL.md). Taking $j$ large along the transition gives $j=2N+4$ or $2N+2$. In particular $j/N^2$ tends to zero, and the multiplicity outside the stable span per highest type stays one. The weak interval need not be uniform in $N$. Neither a macroscopic black-hole entropy nor a continuation to charges of order $N^2$ follows.

### Counts and independent checks

In [counts.txt](counts.txt) the first four columns are the partition and the dotted pair number $s$. The remaining three are the stable **before specialization** multiplicities at $2J_L=0,1,2$. Each even-length connected trace of length $l\ge2$ at excess $q$ gives [one hook](../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns) $(l,1^q)$. In [counts.cpp](counts.cpp) the hook is computed by the alternating sum of the symmetric power of degree $l+i$ times the exterior power of degree $q-i$, for $0\le i\le q$. The three flavours are even slot labels and the two dots odd. The physical parity of a hook term is its dot count plus $q$ modulo two. Multiply its geometric or exterior factor accordingly. Only excesses zero through two can enter these three rows. Subtract adjacent dotted magnetic weights and apply the flavour Weyl denominator to recover compact multiplicities. [verify.py](verify.py) applies the full identity dimensions and the proved rank. No free cochain population is counted as a physical state.

[alternate.cpp](alternate.cpp) builds semistandard hooks by the entries of their first column. It multiplies using the logarithmic derivative of the generating series by total degree, with a sign $(-1)^{l+1}$ on repetitions $l$ of an odd species. Signed 128-bit products and sums are sufficient. Each previously computed coefficient is below $2^{75}$ by check. There are fewer than $2^{20}$ positions per excess, at most 15 column choices per hook, and every logarithmic coefficient is a sum over at most 47 repetitions with degree at most 47. This bounds each new sum below $2^{127}$. The Weyl subtraction uses the three positive roots separately. The 90 results agree. The check on the actual contact in [review.py](review.py) uses the literal pair rule and a separate factorial pairing, with no use of the root sum. Both calculations use the same physical conventions and identity proof.

Run from this directory with a full checkout, C++17 with 128-bit integers, and standard Python 3 with assertions enabled.

```sh
set -e
tmp=$(mktemp -d)
c++ -std=c++17 -O3 counts.cpp -o "$tmp/counts"
c++ -std=c++17 -O3 alternate.cpp -o "$tmp/alternate"
"$tmp/counts" > "$tmp/table"
cmp "$tmp/table" counts.txt
"$tmp/alternate" < counts.txt
python3 -B -S verify.py
python3 -B -S review.py
```
