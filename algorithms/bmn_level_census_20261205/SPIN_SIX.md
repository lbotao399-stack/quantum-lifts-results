# Native highest-weight equations at $2J=6$

For the flavour singlet at level 30, the incoming rank is fixed by the complete spin-seven, eight and nine characters. Applying the native differential to integral singlet sources gives the following rational cohomology dimensions.

| Group | Singlet cochains | Incoming | Outgoing | Determinant modulo 251 |
|---|---:|---:|---:|---:|
| $G_2$ | 1387 | 321 | 1066 | 72 |
| $Sp(3)$ | 3577 | 720 | 2857 | 8 |

$$
1387-321-1066=0,\qquad 3577-720-2857=0 .
$$

The singlet sources contract scalar and matter-fermion flavour slots with the invariant evaluation and alternating tensors. For the other highest weights, adjoining one scalar or one matter fermion at a time constructs integral highest-weight tensors. The field strength contributes the determinant character. The verifier applies both raising operators to every selected source over the integers. It also applies both lowering operators in the singlet. It expands the native differential on each source, checks its square, evaluates the resulting multitraces and recomputes the determinant. [Singlet tensors](singlet_contractions.py) · [Highest-weight tensors](highest_tensors.py) · [Independent symbolic variation](singlet_images.py)

The archive stores one nonzero outgoing minor and its independent check for each listed weight. For each weight, the outgoing rank plus the incoming rank equals the full unsigned highest-weight multiplicity. The two singlet reviews evaluate 520662870 and 2923130016 literal trace values respectively. [Certificates by group and weight](data/spin-six.zip) · [Coverage with overlaps counted once](data/level-coverage.json)

For $G_2$ the last open highest weight at this spin is $(6,5,4)$. Its unsigned cochain dimension is $5038$ and the incoming rank from spin seven is $1109$. A native minor of order $3929$ has determinant $76$ modulo $251$. Independent variations verify $7858$ raising equations, $3929$ nilpotence equations and $2779259044$ literal trace values. Thus

$$
5038-1109-3929=0 .
$$

Among the 27 dominant flavour triples at level 30, twelve have no spin-six cochains. Each of the fifteen nonempty highest-weight blocks now has zero cohomology. Complete reducibility gives vanishing for the entire exceptional spin-six flavour representation. [Block inventory](data/level-coverage.json)

For the symplectic highest weights $(6,6,3)$, $(7,4,4)$ and $(7,5,3)$, the independent minors have determinants $91$, $178$ and $231$ modulo $251$. They give $6446-1164-5282=0$, $7220-1236-5984=0$ and $9753-1421-8332=0$. The last calculation checks $16664$ raising equations and $3692283231$ literal trace values.

At the final symplectic weight $(6,5,4)$ the incoming rank is $2485$. The outgoing native minor has order $10380$ and determinant $53$ modulo $251$. Literal expansion verifies all $20760$ raising equations, $10380$ nilpotence equations and $135199500$ joint evaluation coordinates. Thus

$$
12865-2485-10380=0 .
$$

Each group has fifteen nonempty highest weights and twelve zero cochain spaces at $2J=6$. All fifteen cohomology multiplicities vanish in each group. [Complete two-group inventory](data/level-coverage.json) · [Integral sources and literal checks](data/spin-six.zip)

Use the prime-251 libraries from [the spin-seven calculation](SPIN_SEVEN.md#reproduction). To regenerate a certificate, give its group and highest weight. For example,

~~~sh
python -B spin_six.py --repository "$production" --libraries "$scratch/lib" \
    --group Sp3 --weight 5 5 5 --scratch "$scratch/spin-six-Sp3-555"
~~~
