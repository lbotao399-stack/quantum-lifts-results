# Orthogonal rank change and physical eigenvector statistics

The [registered experiment](REGISTRATION.md) with the [corrected ordered control](CONTROL.md) rejects random orientation relative to the specified physical descendants in **54 of 54** tests. The orientation signal persists when the fortuitous multiplet disappears. Its population-weighted contribution falls by a strictly positive, exactly predicted amount. This is a result about physical three-point tensors at the weak cusp, under the [operator and spectral hypotheses](BLOCKS.md#ward-test-for-actual-survivors).

For odd $p$ put $d=3p$ as in the registration. The smaller defining dimension is $N=d-1$ and the larger one is $N=d+1$. Use reflection-even $SO(N)$ at each endpoint. The dotted spin is $k/2$, the left spin is $1/2$ and the level is $6p+k$. The [first two selection sizes](selection.txt), $p=9,11$, miss the required minimum. The next three qualify. Thus the gauge ranks are 19 and 20, 22 and 23, 25 and 26. At the smaller dimension let $m$ count the full physical multiplicity in length $d-1$, $h$ the rectangular preparation and $t$ the translated one. At the larger dimension the three counts are $m-1,h-1,t$. [All lengths and compact replications](data.json) are included.

| $p$ | $k$ | $m$ | $h$ | $t$ | Energy and internal contrasts | Additional rotation contrast |
|---:|---:|---:|---:|---:|---:|---:|
|13|1|1783038|73714|20038|37/78|37/130|
|13|2|5212567|73714|126350|37/78|829/2730|
|13|3|3067472|73714|107023|123/260|2907/9100|
|15|1|20997367|811361|204488|43/90|43/150|
|15|2|66977815|811361|1345536|43/90|91/300|
|15|3|43420799|811361|1279056|329/690|2191/6900|
|17|1|236491906|8614799|1999915|49/102|49/170|
|17|2|816390442|8614799|13965190|49/102|1391/4590|
|17|3|576667563|8614799|14573131|106/221|3142/9945|

The two original normalized probes coincide here by a one-letter identity. The third is independent up to affine changes for $k=2,3$. The contrasts coincide between the two ranks at each $p,k$. For any entry in the last two columns its change after weighting by the prepared population, smaller dimension minus larger, equals that entry times
$$
 \frac hm-\frac{h-1}{m-1}=\frac{m-h}{m(m-1)} .
$$
For example the energy drop at level 79 is $15811247/61994843164917$.

* [Physical blocks](BLOCKS.md) and [the current theorem](../orthogonal_current_20261220/README.md) fix the rank change. At $d-2$ the scalar-weight parent has a first-order hit with native coefficient $-p(p+1)(p+2)$. It survives at $d-1$ and is absent by $d$. The current calculation is the prior input. The test measures the surviving descendants and compares with $d+1$. The gauge theory changes too.
* [Full correlator calculation](RESPONSE.md) gives the contrasts by the content of a removable box and the norm of a physical translation. A second calculation uses tableaux, Wick placements and the magnetic trace. It includes every allowed overlap with the extra state, without assuming any fortuity selection rule.
* [Finite controls and growing sizes](TEST.md) give simultaneous false-positive probability less than $1/10^7$ by the second bound, power one, and contrast limits $1/2,1/2,3/10$ for fixed $k$ as $p$ grows through odd integers. The weighted change tends to zero. The physical weak limit is taken separately at every rank, with cohomology at positive coupling taken first. The test distinguishes the stated orientation models. It does not infer spacing statistics or identify fortuity as the cause of chaos. The [earlier mixed spacing result](../physical_probes_20261220/README.md) is unchanged.

## Reproduction

The [receipt](receipt.txt) includes the pre-measurement correction, a development arithmetic correction, hashes, commands and independent tests. Use a C++17 compiler with signed 128-bit integers and Python 3.10 or later, assertions enabled. From this directory, with an empty scratch directory denoted by `tmp` in the shell,

```sh
set -e
c++ -std=c++17 -O3 selection.cpp -o "$tmp/selection"
c++ -std=c++17 -O3 branches.cpp -o "$tmp/branches"
"$tmp/selection" > "$tmp/count"
cmp "$tmp/count" selection.txt
"$tmp/branches" < "$tmp/count" > "$tmp/checked"
cmp "$tmp/checked" branches.txt
python3 -B -S measure.py
python3 -B -S review.py
```
