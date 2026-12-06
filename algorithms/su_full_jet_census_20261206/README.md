# Full-jet census through level 30 for SU(3) and level 28 for SU(4)

The two files enumerate every ordinary native charge, length and charge-conjugation parity in the domain of [L-B06](../../research-roadmap/unified/MILESTONES.md#l-b06). The five degrees count the two dotted Taylor orders followed by the three theta multiplicities. A dotted degree contributes three units and a theta degree two units to the physical level $j=2(E+J_L)$. The relative alphabet omits the undifferentiated ghost. Each remaining letter consumes at least one native degree, so the sum of all five degrees bounds the cochain length $Y$. Both parities $C=-1,+1$ occur in the manifest, including empty sectors. The length-zero unit is included. All translations are retained. [Native letters and conjugation](../charge_fibre_discovery_20261205/README.md) · [Scope](../../research-roadmap/SCOPE.md)

The manifest fixes the calculation before the cohomology calculation on this domain. Its row counts include empty cochain spaces. The five geometric series count ordinary charges independently at each level. Recording the total degree as well gives the number of allowed lengths. Each level count equals the number of distinct admissible rows in the corresponding file. [Three colours](data/su3-blocks.csv.gz) · [Four colours](data/su4-blocks.csv.gz) · [Level counts and SHA-256 hashes of both expanded files](data/domain.json)

~~~sh
python3 -B frontier.py --verify data
~~~
