# The physical SU(3) R-007 channel

For undeformed four-dimensional $\mathcal N=4$ Yang–Mills, use the [registered](REGISTRATION.md) normalization of $Q=Q^4_-$ and its radial adjoint. At $j=2(E+J_L)=30$, charge conjugation $-1$, flavour $(3,0)$ and dotted spin zero, the complete perturbative survivor and centralizer-primary counts are

| $2J_L$ | Compact cochains | Perturbative survivors | Lowest weights | Stable lowest weights |
|---:|---:|---:|---:|---:|
| 6 | 42725 | 268 | 1 | 1 |
| 5 | 100623 | 560 | 14 | 13 |
| 4 | 130080 | 644 | 8 | 8 |

These are multiplicities, with ten flavour components per copy. For each of the two adjacent steps the full channel of possible primary matrix elements is respectively $14$ by $1$ and $8$ by $14$. The charge leaves the flavour index unchanged. R-007 supplies the fourteenth source. The length-seven quotient has **no** additional outgoing primary. Its parent is the $j=24$ singlet. The lowering and return give $1920$ times the original generator modulo boundaries and proper products.

* [CHANNEL.md](CHANNEL.md) gives the physical letter and current dictionary, the complete derivative and length counts, the centralizer calculation and the actual superconformal parents $S_4^+v$. [census.json](census.json) includes every lower level needed by the proof.
* [RADIAL.md](RADIAL.md) constructs all the rational tree representatives with the full boundary and descendant mixing. [radial.json](radial.json) gives the positive inner products and the complete column prescriptions. For the 14 sources take the thirteen `FCCB9` columns followed by `GDD10`. The incoming and outgoing bases are `EBBBB7` and `EBBBB9`. In this order the source form is the direct sum of the two supplied matrices. [The literal dotted partner](comparison/result.json) is located in the outgoing frame.
* [WARD.md](WARD.md) proves perturbative survival on the entire face through 30 by a separated physical Ward identity, gives the renormalized representatives by an order recursion and fixes their forms by metric-compatible transport. The proof uses the ordinary perturbative unitary SCFT and Ward hypotheses stated there. Its additional continuous weak-cusp version is explicitly conditional. No nonrenormalization of bare nonscalar two-point functions is assumed.

## Comparison with the completed relative complex

Use the original parameter $u$ and ordered kernels $Q_r$ of the [all-order relative calculation](../su3_coupled_rank_20261205/README.md). In a fixed input order take the first independent columns $J$ of a classical matrix $D$ at the required correction weight, and the first independent rows $I$ of those columns. Let $R_D$ return the column supported on $J$ whose entries there are $(D_{I,J})^{-1}b_I$ for a right-hand side $b$. This specifies rational vectors also when the displayed polynomial is large.

Start with the exact [R-007 input](../../nonperturbative-lift/contributions/dot-r007-exact-input/README.md) or any of the other columns in the table. For each allowed order $m$ take the full source compact cochains with dotted weight $(s+m,s+m)$, each flavour lowered by $m$ and length $Y-m$. In this space the completed columns obey
$$
O_m=-R_D\left(\sum_{\substack{1\le r\le m\\\rm supercharge\ orders}}Q_r O_{m-r}\right)+h_m,\qquad
D=Q_0,\qquad h_m\in\ker D .
$$
Keep all terms including $Q_mO_0$. At R-007 the four successive systems have

| $m$ | Correction cochains | Rank | Free coordinates |
|---:|---:|---:|---:|
| 1 | 28311 | 18003 | 10308 |
| 2 | 49328 | 32144 | 17184 |
| 3 | 18919 | 13063 | 5856 |
| 4 | 1169 | 825 | 344 |

The [coupled proof](../su3_coupled_rank_20261205/README.md) establishes solvability at every choice of all 33692 free coordinates. For the other inputs the [complete formal page test](../frontier_20261220/SU3.md#perturbative-cutoff) applies. In detail, after any partial solution its obstruction is closed, by nilpotence. All lower incoming page images vanish throughout this window. Thus zero in the tested page means zero in classical cohomology. Adding any homogeneous solution at order $m$ adds a classical class with its own continuation starting at $m$, plus an exact correction which extends by applying the full differential to its primitive. This justifies the same recursion without fixing any kernels. The bound is $m\le4-s$ by the two spectator flavours. For the length-seven parent with shifted charges it is $m\le2$. For the length-seven outgoing quotient it is zero.

For the physical identification take the leading classical classes, remove the actual boundary and descendant columns by [the radial equations](RADIAL.md#the-complete-boundary-and-descendant-equations), and use the full normal-product continuation in [WARD.md](WARD.md#construction-of-the-physical-operators). A change by a leading boundary is killed by these equations. For an actual descendant use the corresponding physical raising generators on its parent, retaining the coefficient found by the return. At positive relative orders the same map on a new homogeneous leading class fixes its independent physical continuation. This is a basis comparison through the common weak limit and the two solved deformations. It does not set $u=g_{\rm YM}$ or equate the individual subtraction-dependent local kernels. In particular there is no inference from a twisted polynomial alone to a current residue.

## Reproduction

Use a full checkout. The only Python dependencies are NumPy and python-flint. The replay here uses Python 3.13, NumPy 2.3.2, python-flint 0.9.0, C++20 with assertions, GMP with its C++ bindings, and CBLAS. On macOS the driver uses Accelerate. Elsewhere it links OpenBLAS. `GMP_PREFIX` and `CXX` select a nondefault installation.

From this directory, with a new directory name for each replay, run

```sh
python3 -B -u run.py --scratch /tmp/su3-primary-cold
python3 -B checks/sector.py
python3 -B checks/review.py /tmp/su3-primary-cold
```

The driver verifies the input hashes, two census routes, the literal parent, 24 odd orderings, normalization controls, both dense modular reductions, the five exact systems and the historical primary comparison. It leaves the full numerator arrays under `rational/` in the scratch directory. [receipt.txt](receipt.txt) records the executed commands, arithmetic checks, resource observations and exact hashes. The [integer review](checks/review.cpp) reads each serialized column and applies the unpartitioned Gram directly, checking 72584 zero entries and all 236 physical form entries without the FLINT solver or Schur complement. The independent tests share the native conventions. The two literal Wick computations do not use the path metric.

The scope here is [L-E03](../../research-roadmap/unified/MILESTONES.md#l-e03). In particular the separated Ward tests do not evaluate all current-connected graphs, current contact terms and instanton boundaries in a common microscopic regulator. That calculation has its own [L-E04 test](../../research-roadmap/unified/MILESTONES.md#l-e04).
