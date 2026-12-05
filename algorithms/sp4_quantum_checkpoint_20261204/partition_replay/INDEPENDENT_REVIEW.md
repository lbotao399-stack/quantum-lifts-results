# Independent review of the partitioned native replay

Date: 2026-12-04. This is a prospective method review, not a completed rank certificate.

The reviewer read the worker diff against the frozen normalized verifier, all of
`join.py`, `PLAN.json`, and the resource launcher. The final plan SHA-256 is
`aa45d47967e2d05b383eb73f31d8e0f7de090c66e0f21765769342506622602a`.
The worker, joiner, launcher, original normalized verifier, normalized verification
plan, and adopted prefix hashes were independently checked against that plan.

The worker retains complete native source reconstruction, the native differential,
all 384 full-image functionals, all 16 signed-colour Cartan evaluations, the exact
Cartan normal form, and the existing row integrity checks. The changes schedule
disjoint global indices and identify a partition as a partial certificate. CPU
affinity is selected before importing the verifier. No source coefficient, colour
space, recipe, or functional has been changed.

The adopted 49-row prefix is explicitly attributed to the old single-worker run.
The join requires exactly `[0,49)`, `[49,122)`, and `[122,195)`, in that order,
with no omission or overlap. It authenticates source and method dependencies,
checks every completed row's recipe, term counts, polynomial hashes and receipt
checksum, and checks both workers' completed status and registered CPU affinity.
It then recomputes the selected 195-by-195 determinant using only the Python
standard library and requires the value **919103 modulo 1000003**.

Acceptance of the method does not assert that the remaining workers have run.
Only a successful final join can certify the lower bound 195. Even then the
original construction goal 196 remains unmet; an incoming-cohomology decision
requires its separate dimension argument and additional differential evidence.
No exact upper bound on the full differential follows from a sampled feature
rank. Resource reporting correctly sums CPU while reporting overlapping wall
times separately and distinguishing an individual-process RSS peak from a
simultaneous aggregate peak.
