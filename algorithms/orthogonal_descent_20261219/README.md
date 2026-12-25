# Orthogonal pure powers and higher incoming maps

For every $N\ge9$ the first Cartan-invisible power of $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ is hit in the relative perturbative complex. This proves the existence statement of D014. At $p=\lfloor N/2\rfloor+1$ the incoming order is bounded above by $2\lceil(N-p-2)/2\rceil-1$. The proof uses complete trace identities and actual finite-colour relations. The three first incoming orders required by L-D05 are 7, 9 and 9. Their Taylor cutoffs are 7, 10 and 11, respectively.

* [All-order trace identity](RESOLVENT.md) derives the Jacobian from the orthogonal reversal term. [Elimination proof](FIRST_INVISIBLE.md) removes entire trace coefficients.
* [Three prospective predictions](PREDICTIONS.md) and [exact rational row certificates through defining dimension 34](upper.json). The latter include the native weights in the order of the displayed grades, before any rescaling of the leading row.
* Run `python3 -B verify_upper.py` with SymPy 1.14 in addition to the dependencies below. The replay compares the native action on 3864 internal examples and 128 joins. It checks the Pauli contractions and rational Jacobian, reconstructs all row combinations independently and matches the nine third-order controls. Exit status 0.

## Later powers and a fourth differential

The [two reciprocal determinants](ALL_POWERS.md) prove the bound $2\lceil(N-p-2)/2\rceil-1$ at **every** $N/2<p<N-2$. [Exact integer and rational replay](power_bounds.txt) checks 576 matrices and [the three registered upper bounds](power_bounds.json). Run `python3 -B -S check_all_powers.py` from this directory.

Equality is false. The [first incoming order is four](../so_d4_20261220/README.md) throughout $N\ge17$, $p=N-7$. At $SO(17)$ the native coefficient is $-14400$. The prediction of five is retained in [the original record](PREDICTIONS.md). A uniform theorem for the first order remains open.

## First incoming orders at SO(25) and SO(26)

In the same defining trace and odd-trace primitive convention,
$$
\begin{aligned}
 SO(25)\qquad d_9[h(R_9)]&=-\frac{2628159921192960000}{31}[S^{13}],\\
 SO(26)\qquad d_9[h(R_9)]&=-15768959527157760000[S^{14}].
\end{aligned}
$$

* [Ninth-order chains and earlier relations](NINTH.md) include the extra possible grade-eight kernel at SO(26). [Trace calculation](AXIAL.md) gives the two rational annihilators and the bounds used to truncate the moment calculation. [Exact matrices and hashes](ninth.json).
* Run `python3 -B verify_ninth.py` with Python 3.13, SymPy 1.14 and a C++17 compiler supporting signed 128-bit integers and the signed-overflow sanitizer. This independently tests two cut orders, the determinant projections and the polarization ranks. Exit status 0.
* All three first-hit calculations are formal incoming differentials under the [pagewise comparison hypotheses](RELATIONS.md). Their one-second-jet chains have zero bare kernels from $Q_2$ onward. The [nonzero native two-loop term in a different chain](../n4_d2_20261219/README.md) is a separate result.

## First incoming order for $S^{10}$ at SO(19)

The earlier relations leave a nonzero pure class through page seven. In the original trace and odd-primitive convention,
$$
d_7[h(R_7)]=\frac{73741860864000}{17}[S^{10}] .
$$

* [Full finite relation space](RELATIONS.md) uses the six Taylor shifts, congruences on the open paths and an independent count of ordered coefficients. In particular the 27 grade-six directions have independent ordered images.
* [Earlier-image dual and native chain](LOWER.md) and [exact packet](first_hit.json). Ten tests in positive scalar grades have rank ten on eleven remaining directions. Their joint kernel has zero pure value.
* Run `python3 -B verify_first_hit.py` with SymPy 1.14. It checks both dimension bounds, 80506 scalar word coefficients, the rational pairing, the independent determinant tests and the seventh-order coefficient. Exit status 0. This is a formal result with the same pagewise Cartan and product hypotheses.

## The proposed SO(19) fifth-order source is removed at order three

For the original determinant-fifth candidate with $p=10$, the first equation has an exact correction. The second equation has an odd-trace primitive. The third differential is **nonzero**, with coefficient $38556000$ on $S^8$ times the three distinct scalar bilinears in the original defining trace. This excludes the specified leading class as a fifth-order source for $S^{10}$. The preceding first-hit calculation retains the other source directions.

* [Full first image](FIRST.md) proves the previously conjectured multiplier uniformly. At $SO(19)$ it gives $-840R_{54}$ in all 59169 ordered coordinates.
* [Correction freedom](FREEDOM.md) shows that all 53 homogeneous relation dependencies lift to the needed classical identities, retaining every lower correction.
* [Third-order calculation](THIRD.md) constructs the detecting functional and computes the corrected pairing. The order counts supercharge obstructions in the same relative complex. The bare kernels above order one vanish on these terminal chains by an active-slot bound.
* [Registration](REGISTRATION.md), [full image coordinates in the original frame](first_image.json), [rational coefficients and eight controls](moments.json), [input hashes and native replay](verification.json).

Run the following in this directory of a full checkout with Python 3.13, python-flint, NumPy and SciPy.

~~~sh
python3 -B verify_descent.py
~~~

The replay exits with status 0. It reads the earlier frame and relation table, checks the nine earlier native first-image coordinates and recomputes the third pairing twice. The second calculation uses the original native first action on a merged jet and a direct trace-log expansion. The two calculations share the defining trace convention, the scalar singlet extraction and the proof of completeness. No untwisted anomalous dimension or nonperturbative comparison is claimed.

## Independent review of the three results

Run `python3 -B review_hits.py` with the Python standard library. It starts from the saved coefficient arrays and checks their proof and code hashes. It multiplies the elementary residue factors from scratch, reconstructs both grade-six subtractions and the two final matrices from the raw columns, and verifies all three duals and the ranks of their positive tests. Four copies with individual entries altered in memory must fail. Exit status 0. This check shares the raw evaluations and the completeness proof. The separate native, cut-order, polarization and determinant calculations above check their inputs.
