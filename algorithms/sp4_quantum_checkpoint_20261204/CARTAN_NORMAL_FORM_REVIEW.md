# Independent Cartan normal-form review

I reviewed `cartan_normal_form.py`, its termwise proof, and the change of
call path in `verify_lower_bound_normalized.py`. The normal form is valid
for the Cartan functionals only. It is not a relation imposed on a general
native noncommuting source or its classical image.

The native parity is `(len(theta)+1) mod 2`. Sorting a trace therefore
contributes precisely the inversions of its odd-letter subsequence.
Repeated occurrences of one odd letter give an odd square and vanish in
characteristic zero and modulo 1000003. The same argument applied to the
homogeneous scalar trace factors gives the second sorting sign and the
second odd-square rule. Even three-index letters remain even. The helper
constructs a new coefficient dictionary and sums every original term with
its exact sign; it does not mutate or filter the native source dictionary.

The verifier computes the complete native classical image and all 384
image functionals before applying this helper to the source for its
sixteen Cartan evaluations. It retains the independent dictionary exterior
product and every one of the twelve signed diagonal entries. Thus the
full 400-coordinate comparison is unchanged. The native Pfaffian source,
projection, differential and all full-image coefficients retain the
previously reviewed independent reconstruction path.

Accepted as a prospective exact acceleration of those Cartan evaluations,
subject to the separately pinned controls and successful complete replay.
The old seven-row interrupted verifier must remain attributed to its own
source hash; the new verifier starts fresh. This review alone does not
accept an order-195 minor, close the original order-196 goal, prove finite
incoming vanishing, or award score points.
