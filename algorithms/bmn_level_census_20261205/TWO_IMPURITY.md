# Two-flavour cohomology with at most two marked slots

For the native flavour degree $j/2$ and ordinary weight $(j/2-b,b,0)$, the spin label $s=2J$ counts copies of $\psi_3$. A spin-$s$ cochain contains $j/2-b-s$ copies of $X$, $b-s$ copies of $Y$ and $s$ copies of $\psi_3$. At $b=2$ the following are the complete cochain dimensions in spins zero, one and two, the rank of $Q_0$ from spin two, and the dimension of the spin-one cohomology.

| Group | $j$ | Cochains | Rank | Cohomology |
|---|---:|---:|---:|---:|
| $G_2$ | 18 | $(0,9,4)$ | 4 | 5 |
| $G_2$ | 22 | $(0,12,6)$ | 6 | 6 |
| $G_2$ | 26 | $(0,15,8)$ | 8 | 7 |
| $G_2$ | 30 | $(0,19,10)$ | 10 | 9 |
| $Sp(3)$ | 18 | $(0,19,7)$ | 7 | 12 |
| $Sp(3)$ | 22 | $(0,31,12)$ | 12 | 19 |
| $Sp(3)$ | 26 | $(0,46,19)$ | 19 | 27 |
| $Sp(3)$ | 30 | $(0,64,27)$ | 27 | 37 |

## Top differential

Fix $X$. A spin-two invariant at $b=2$ is an alternating bilinear form in the two copies of $\psi_3$. The equation $Q_0\psi_3=[X,Y]$ says that this form annihilates $[X,Y]$ in either slot for every $Y$. For regular semisimple $X$, the Lie algebra is the direct sum of its Cartan subalgebra and $[X,\mathfrak g]$. A cycle is therefore determined by its restriction to the Cartan at this $X$. Weyl inversion changes the sign of all $j/2-4$ scalar factors and both fermion factors. Since $j/2$ is odd, the restriction is zero. The regular semisimple locus is dense, so the polynomial cycle vanishes identically. Every spin-two cochain has independent image on a source basis.

Native source witnesses consist of a trace $\operatorname{Tr}(\psi_3X^a\psi_3X^b)$ times scalar traces, with $a,b$ counting powers inside that trace. Their variations replace the first and second fermion by $[X,Y]$ with opposite signs. The resulting nonzero minors attain every indicated rank. The proper products are coefficients of products of $\operatorname{Tr}((X+uY)^d)$ and $\operatorname{Tr}((X+uY)^{d-1}\psi_3)$, with $u$ the polarization variable. Graded cyclicity gives closure. On the Cartan every boundary vanishes. Independent minors on the Cartan attain every cohomology dimension.

## Colour character

Let $\chi$ be the character of the marked $Y$ and $\psi_3$ factors, using their symmetric and exterior powers respectively. In the following generating function $t$ counts the remaining copies of $X$, $\alpha$ runs through positive roots, and $\operatorname{CT}$ extracts the zero lattice weight. The invariant degrees are $2,6$ for $G_2$ and $2,4,6$ for $Sp(3)$. The cochain multiplicity series is

$$
\frac{1}{\prod_{d\,\mathrm{invariant\ degrees}}(1-t^d)}
\operatorname{CT}\!\left[
\chi\prod_{\alpha>0}\frac{1-e^\alpha}{1-te^\alpha}
\right].
$$

To verify the reduction from the ordinary Weyl integral, average $\prod_{\alpha>0}(1-te^{-\alpha})/(1-e^{-\alpha})$ under the Weyl group. Pairing summands by each root reflection cancels the residues on its fixed divisor. The resulting Laurent polynomial stays bounded along every regular torus direction, so it is constant. Along a strictly dominant direction its value before division by the group order is the Weyl length polynomial. The dihedral group gives $(1+t)(1+t+\cdots+t^5)$. Signed permutations of three coordinates give $(1+t)(1+t+t^2+t^3)(1+t+\cdots+t^5)$. Multiplying the full Weyl integrand by this average cancels the negative-root factors. The zero-weight Cartan factors $(1-t)^{-\mathrm{rank}}$ then give the displayed invariant degrees. Only root combinations present in $\chi$ can enter the constant term. [Bounded colour calculation and native matrices](two_impurity_native.cpp) · [Independent rational colour basis and matrix arithmetic](two_impurity.py)

## Frozen comparison

The workloads and scientific contract were registered at [7fedd82](https://github.com/lbotao399-stack/quantum-lifts-results/blob/7fedd82bf641a777ef03d26c585f242dc50cb5e2/algorithms/bmn_level_census_20261205/TWO_IMPURITY_TRIAL.md). The reference constructs complete native source words and checks the graded image by expanding the commutator. Its charge-specific Weyl coefficient implementation also eliminates the cost of computing unrequested flavour characters. Compared on the same complete inputs it returns byte-identical answers and certificates to the published cycle-character method. The strengthened reference took 248860 versus 706881 CPU microseconds for $G_2$, and 305365 versus 1218098 for $Sp(3)$ in the implementation pilot. The direct-character reference is frozen for all five pairs. A second five-pair comparison uses the faster Python/FLINT implementation of the new character and trace construction as a control. Both comparisons require the registered tenfold CPU bound and the registered memory bound. Each runs in both alternating orders. [Reference and independent trace checks](two_impurity_reference.py) · [Pilot receipts](data/two-impurity-pilot.json)

The canonical answer hashes are `9f9a9a6823ca754f550bcd347924bd4e461520059fcbbd39a04ddf618a1201c6` for $G_2$ and `3ce23783b27329268dd222519b6dbabdd746f61c4e4e17732990065a426a1450` for $Sp(3)$. They cover all twelve columns per group. Each new certificate also matches the independent Python construction byte for byte. The following commands use the production checkout and the prime-1000003 native libraries from the [level census](README.md#reproduction). Supply a fresh output directory per run.

~~~sh
c++ -O3 -std=c++17 -Wall -Wextra -pedantic two_impurity_native.cpp -o "$scratch/two_impurity_native"
python -B two_impurity_reference.py --characters direct --repository "$production" \
    --libraries "$scratch/lib" --group G2 --out "$scratch/reference-G2"
"$scratch/two_impurity_native" G2 "$scratch/native-G2" 18 22 26 30
python -B two_impurity.py --group G2 --out "$scratch/python-G2"
cmp "$scratch/reference-G2/answer.json" "$scratch/native-G2/answer.json"
cmp "$scratch/python-G2/certificate.json" "$scratch/native-G2/certificate.json"
~~~

## Five paired trials

The frozen solver revision is `ae346eb4a24fba9eb35ad193c67580d78b3f87b7`. Each charge calculation ran in a fresh process. The CPU columns give medians of five user-plus-system times in microseconds. The memory columns give the smallest reference peak and the largest native peak in bytes.

| Group | Comparison | Reference CPU | Native CPU | Reference memory | Native memory |
|---|---|---:|---:|---:|---:|
| $G_2$ | Native trace reference | 251755 | 3993 | 63520768 | 2359296 |
| $Sp(3)$ | Native trace reference | 274232 | 6074 | 70664192 | 2703360 |
| $G_2$ | Python/FLINT control | 74716 | 4079 | 30457856 | 2310144 |
| $Sp(3)$ | Python/FLINT control | 103512 | 6010 | 30523392 | 2686976 |

Each native run constructs its colour basis and its characters, evaluates the boundary and product matrices, selects full minors, reevaluates the selected coefficients by literal multiplication and writes both output files. Stage totals include the residual process time for startup, assembly and exit. The independent replay recomputes the published cycle characters and multitrace variations, the rational colour basis and integer Cartan coefficients, and compares both complete certificate encodings with the archive. All 24 charge columns and all 40 timed outputs passed. [Raw paired receipts](data/two-impurity-trials.json) · [All answers and minors](data/two-impurity-certificates.zip) · [Independent replay](review_two_impurity.py)

~~~sh
python -B two_impurity_trials.py --repository "$production" --libraries "$scratch/lib" \
    --binary "$scratch/two_impurity_native" --out "$scratch/pairs" \
    --source-pin ae346eb4a24fba9eb35ad193c67580d78b3f87b7
python -B review_two_impurity.py --repository "$production" --libraries "$scratch/lib" \
    --out "$scratch/review.json"
cmp "$scratch/review.json" data/two-impurity-review.json
~~~
