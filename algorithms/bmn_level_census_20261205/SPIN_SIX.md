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

Use the prime-251 libraries from [the spin-seven calculation](SPIN_SEVEN.md#reproduction). To regenerate a certificate, give its group and highest weight. For example,

~~~sh
python -B spin_six.py --repository "$production" --libraries "$scratch/lib" \
    --group Sp3 --weight 5 5 5 --scratch "$scratch/spin-six-Sp3-555"
~~~
