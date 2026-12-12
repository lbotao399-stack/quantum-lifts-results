# Orthogonal Wick reduction and pure-power bounds
 

Use Python 3.10 or newer with its standard library. From this directory run

~~~sh
python3 -B direct.py
python3 -B ward.py
python3 -B transfer.py
python3 -B fifth.py
~~~

* [WICK.md](WICK.md) derives the terminal quotient and gives a primitive
  algorithm. The stable dimension parameter is specialized **after**
  reduction. It is essential to keep the full ordered target at this step.
* [TRANSFER.md](TRANSFER.md) evaluates the original six-marker
  orthogonal Pfaffian family at every contraction order and gives
  explicit matching series.
* [UNIVERSAL.md](UNIVERSAL.md) proves a uniform upper bound for $p>N-p\ge5$ by a positive path determinant.
* [FIFTH.md](FIFTH.md) constructs a separate exact dual excluding
  every pure endpoint through order five for $SO(19)$, $S^{10}$.

The following bounds refer to the first hit in the relative holomorphic
jet model under its native applicability assumptions.

| Target | Excluded here | Explicit hit by |
|---|---|---:|
| $SO(19)$, $S^{10}$ | orders 1 through 5 | 7 |
| $SO(25)$, $S^{13}$ | no additional exclusion claimed here | 9 |
| $SO(26)$, $S^{14}$ | no additional exclusion claimed here | 9 |

A nonzero intermediate differential and a pure-power hit are different
statements. In particular the first grade-four correction to the
specific order-five Pfaffian at $SO(19)$ can be cancelled and the
grade-two component then has coefficient $-385560000$ on the
corresponding ordered Pfaffian. This calculation by itself does not
exclude a different leading source or a different correction.

## Checks

[direct.py](direct.py) expands skew matrices on two and three planes
by literal perfect-match recursion. It checks the classical, two-plane,
and three-plane formulas with signed root orientations, diagonal scalar
entries, two external odd markers and the mixed path. It includes the
top possible contraction order on each plane set, which cancels. The
three-plane check uses 12 single roots, 60 independent pairs and 128
independent triples. These are local checks of the component calculation.

[ward.py](ward.py) performs a separate colour-walk expansion for all
three second-jet equations with five spectator words apiece. The
ordinary trace and the quantum pair term are constructed separately
and their sum is tested coefficient by coefficient in the exterior
variables. Nonzero tests occur at each of contraction orders one,
two and three. Neither local script decides a new finite-rank
cohomology case.

[transfer.py](transfer.py) compares direct sums of the pure-family
component multiplicities to the binomial formula and verifies each
full rational matching series. Its displayed pure-power coefficient
is the Wick image of the relation series. Subtracting the relation
series reverses that sign for the corresponding primitive.

[fifth.py](fifth.py) is an exhaustive rational check in the reduced
source coordinates of the separate fifth-order proof. It uses neither
stored matrices nor sampled directions. The local checks corroborate
the symbolic derivations, which are what permit use at arbitrary
defining dimension.

