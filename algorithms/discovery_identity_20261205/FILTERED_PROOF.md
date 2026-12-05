# Complete quotient from a trace-count projection

This is an additional exact coordinate choice. It does not assume that leading
trace terms determine every finite identity. The published leading attempt on
the known Sp3 positive control found rank four where the exact raw identity
dimension was seven, and correctly returned unknown. The adaptive method
retains additional trace counts until completeness is certified.

## Fixed common projection

Choose an integer trace-count cutoff. Retain every native trace monomial with
at least that many trace factors. Use **the same cutoff** on source and target.
The two complete raw identity characters are computed independently. Construct
exact Pfaffian recipes and retain projected coordinates until a nonzero native
minor reaches each complete raw identity dimension. Thus projection is
injective on the entire corresponding rational identity space, and the
selected recipe rows span its localized integer lattice.

Raising preserves trace count. A projected raising minor reaching the known
full raising rank proves that the projected and full rational raising kernels
coincide. The projected modular kernel lifts to the full rational highest
identity space. When rational coefficients are required, an exact nullspace
of the projected integer raising map is verified on every projected equation;
the independently established rank equality proves that those same recipe
combinations are actual full highest identities. Their full expansion is not
needed for that inference.

The generator computes arbitrary cutoff projections directly from the
Pfaffian cycle diagrams, so discarded coefficients are not first expanded.
At a positive cutoff, exhaustion of the structured recipes triggers a lower
cutoff. At cutoff zero the full port generator budget is also permitted. Every
unsaturated attempt is preserved. No failed projection is promoted to a
cohomology answer.

## Projected differential ranks

Literal `Q0` preserves the number of traces. Universal Cartan replaces each
trace by one formal power-sum factor or zero, so it also preserves this count.
Applying either map to a projected identity gives the corresponding exact
coordinate projection of its full image. Modular image minors are therefore
valid rational lower bounds.

There is a stronger statement for source boundaries. Their full `Q0` images
lie in the target identity space, and the chosen projection is injective on
that entire space. Consequently the full source-identity image rank equals
its projected rank. This fact requires both complete target character
saturation and the common cutoff; the implementation checks both.

If the source-image and target joint-map rank lower bounds sum to the complete
target identity dimension, the quotient is exactly zero. Each rank is then
also exact, because their rational sum cannot exceed that dimension. This
case expands no full highest identities at a genuinely truncated cutoff.

## Expand only the projected quotient candidates

Otherwise compute the exact projected source-image rank and exact projected
target joint kernel. Each selected integer-equation nullspace is checked
against every projected equation. Quotient that projected joint kernel by
the projected source boundaries, retaining a complete rational candidate
basis. Its dimension is bounded above by the preceding modular upper bound.

Each candidate is a specified combination of complete target highest identity
recipes. Expand only those combinations into full native trace polynomials.
Verify their full raising equations and verify that projecting them recovers
their certified candidate coordinates exactly. Apply full literal `Q0` and
full universal Cartan to these few expanded candidates.

The resulting residual map is well-defined on the projected quotient:
source identity boundaries have both full `Q0` and universal Cartan zero.
Projection is injective on the target identity space, so a decomposition
into a projected source boundary and projected candidates lifts to the same
decomposition of full identities. Thus **every** full joint cycle is a source
identity boundary plus a combination of the expanded candidates whose full
residual vanishes. The exact kernel of this small residual map is therefore
the complete fortuitous quotient.

Equivalently, the full target joint-map rank is its exact projected rank plus
the full candidate-residual rank. Subtracting that sum and the exact source
image rank from the complete target identity dimension gives exactly the
dimension of the residual kernel. The implementation checks this equality.

Finally, exact rational functionals in retained native coordinates annihilate
every projected source boundary and pair as the identity matrix with the
closed quotient representatives. These same functionals annihilate all full
source boundaries, because their coordinates are retained and `Q0` commutes
with projection. Their pairings are also replayed on the full representatives.
This proves nontriviality using the complete source space, without expanding
that entire highest identity basis.

## Claims and artifacts

`filtered_quotient.py` stores the projected source and target identity packets,
raw Pfaffian recipes, character/unit-minor certificates, rational highest
combinations, complete projected kernel equations, candidate combinations,
full candidate polynomials, full residual kernel, and exact separating
functionals. The ordinary `identity_quotient.py` explicitly rejects projected
packets so that a residue/projection cannot be confused with a literal row.

The output is an exact fortuitous relation quotient. An explicit native
finite cochain still requires a full literal primitive, constructed and
checked separately by `exact_preimage.py` / `highest_preimage.py`.

For odd source length, every trace monomial has an odd-length trace factor;
its universal Cartan image is zero. In that case the exact source joint rank
equals the source differential rank, and the receipt records this additional
deduction. No finite-rank Cartan injectivity is inferred from the universal
stable theorem.
