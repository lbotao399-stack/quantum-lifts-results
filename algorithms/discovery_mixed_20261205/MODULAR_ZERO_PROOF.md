# Exact zero certificates without rational identity reconstruction

Keep the complete source, target and native differential of `PROOF.md`.
The established quotient dimension is the rational stable-image rank minus
the finite-image rank minus the rank of the image of all source identities.

The complete finite source character fixes the dimension of the finite
cochain space. A native integer evaluation frame having a nonzero minor
of exactly this size modulo the chosen prime has the same rank over the
rationals. Consequently its rational kernel is precisely the complete
finite-rank identity kernel, not merely identities of a sampled ansatz.

Choose that unit minor separately in every complete skeleton block. In
the localization of the integers at the prime, its inverse exists. For
each remaining source row, subtract its uniquely determined combination
of the selected rows. These are a basis of the rational identity kernel
over the localization; their reductions form every modular kernel row.
Thus applying the literal integral differential and reducing modulo the
prime can only lower its rational image rank. Projecting to any literal
target-word columns can only lower it further. No modular zero is used
as a rational upper-rank proof.

The evaluated complete stable-image rows likewise give a lower bound on
the rational finite-image rank. Subtract these two certified lower bounds
from the independently completed exact rational stable-image rank. The
result bounds the fortuitous quotient from above. If it is zero, the
nonnegative quotient dimension is exactly zero. If it is positive, this
method reports **unresolved**, even when the actual quotient is zero.

The implementation computes the complete modular identity basis implicitly:
for each skeleton, solve the transposed unit-minor system for all free rows
and apply those coefficients directly to the projected differential. It
does not reconstruct rational coefficients, evaluate CRT identity zeros,
or build a candidate representative in this negative-only branch.

All integer input bases, native matrix/exterior frame entries, character
dimensions, complete source coverage and exact stable rank remain proof
obligations. A modular frame rank alone cannot certify the character bound.
The independent reviewer reconstructs these inputs and all modular solves.
The full rational quotient constructor remains the fallback whenever this
upper bound is positive. This change preserves the complete mathematical
output; no performance ratio or new scientific gate follows without its
separate registered measurement and acceptance protocol.
