# Orthogonal pure powers and higher incoming maps

For every $N\ge9$ the first Cartan-invisible power of $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ is hit in the relative perturbative complex. This proves the existence statement of D014. At $p=\lfloor N/2\rfloor+1$ the incoming order is bounded above by $2\lceil(N-p-2)/2\rceil-1$. The proof uses complete trace identities and actual finite-colour relations. It gives upper bounds $7,9,9$ for the three targets of L-D05. Earlier incoming maps must be checked separately.

* [All-order trace identity](RESOLVENT.md) derives the Jacobian from the orthogonal reversal term. [Elimination proof](FIRST_INVISIBLE.md) removes entire trace coefficients.
* [Three prospective predictions](PREDICTIONS.md) and [exact rational row certificates through defining dimension 34](upper.json). The latter include the native weights in the order of the displayed grades, before any rescaling of the leading row.
* Run `python3 -B verify_upper.py` with SymPy 1.14 in addition to the dependencies below. The replay compares the native action on 3864 internal examples and 128 joins. It checks the Pauli contractions and rational Jacobian, reconstructs all row combinations independently and matches the nine third-order controls. Exit status 0.

## The proposed SO(19) fifth-order source is removed at order three

For the original determinant-fifth candidate with $p=10$, the first equation has an exact correction. The second equation has an odd-trace primitive. The third differential is **nonzero**, with coefficient $38556000$ on $S^8$ times the three distinct scalar bilinears in the original defining trace. This excludes the specified leading class as a fifth-order source for $S^{10}$. The first incoming order of the latter still requires the remaining source directions.

* [Full first image](FIRST.md) proves the previously conjectured multiplier uniformly. At $SO(19)$ it gives $-840R_{54}$ in all 59169 ordered coordinates.
* [Correction freedom](FREEDOM.md) shows that all 53 homogeneous relation dependencies lift to the needed classical identities, retaining every lower correction.
* [Third-order calculation](THIRD.md) constructs the detecting functional and computes the corrected pairing. The order counts supercharge obstructions in the same relative complex. The bare kernels above order one vanish on these terminal chains by an active-slot bound.
* [Registration](REGISTRATION.md), [full image coordinates in the original frame](first_image.json), [rational coefficients and eight controls](moments.json), [input hashes and native replay](verification.json).

Run the following in this directory of a full checkout with Python 3.13, python-flint, NumPy and SciPy.

~~~sh
python3 -B verify_descent.py
~~~

The replay exits with status 0. It reads the earlier frame and relation table, checks the nine earlier native first-image coordinates and recomputes the third pairing twice. The second calculation uses the original native first action on a merged jet and a direct trace-log expansion. The two calculations share the defining trace convention, the scalar singlet extraction and the proof of completeness. No untwisted anomalous dimension or nonperturbative comparison is claimed. L-D05 remains open.
