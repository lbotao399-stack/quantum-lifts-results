# The proposed SO(19) fifth-order source is removed at order three

For the original determinant-fifth candidate with $p=10$, the first equation has an exact correction. The second equation has an odd-trace primitive. The third differential is **nonzero**, with coefficient $38556000$ on $S^8$ times the three distinct scalar bilinears in the original defining trace. This excludes the specified leading class as a fifth-order source for $S^{10}$. The fate of the latter requires the remaining source directions.

* [Full first image](FIRST.md) proves the previously conjectured multiplier uniformly. At $SO(19)$ it gives $-840R_{54}$ in all 59169 ordered coordinates.
* [Correction freedom](FREEDOM.md) shows that all 53 homogeneous relation dependencies lift to the needed classical identities, retaining every lower correction.
* [Third-order calculation](THIRD.md) constructs the detecting functional and computes the corrected pairing. The order counts supercharge obstructions in the same relative complex. The bare kernels above order one vanish on these terminal chains by an active-slot bound.
* [Registration](REGISTRATION.md), [full image coordinates in the original frame](first_image.json), [rational coefficients and eight controls](moments.json), [input hashes and native replay](verification.json).

Run the following in this directory of a full checkout with Python 3.13, python-flint, NumPy and SciPy.

~~~sh
python3 -B verify_descent.py
~~~

The replay exits with status 0. It reads the earlier frame and relation table, checks the nine earlier native first-image coordinates and recomputes the third pairing twice. The second calculation uses the original native first action on a merged jet and a direct trace-log expansion. The two calculations share the defining trace convention, the scalar singlet extraction and the proof of completeness. No untwisted anomalous dimension or nonperturbative comparison is claimed. L-D05 remains open.
