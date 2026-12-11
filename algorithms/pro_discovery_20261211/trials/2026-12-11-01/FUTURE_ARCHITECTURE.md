# Future exact sparse or block implementation: proposal only

**No proposed change below has been implemented or tested.** No target
character, rank, cohomology, representative or differential has been
computed for this proposal. The original source and failed trial remain
unchanged. No speed, memory or score improvement is claimed.

## Check unavoidable allocations before constructing a basis

A future engine should compute its allocation lower bounds immediately
after each complete character result. The preflight must account for the
actual runtime representations: Python object-reference arrays, native
integer arrays, rational entries, simultaneous copies, and retained basis
expressions. It should reject an impossible planned representation before
generating its basis.

Such a preflight is a resource decision, not a mathematical result. A
cleanly recorded resource stop must leave `mathematical_success: false`;
it must not be reported as an empty cohomology space.

## Stream complete native coefficient equations

The current eager rectangular list should be replaced by a sequence of
exact coefficient rows or bounded batches. Native words and letter data
can be interned, while their integral coefficients remain exact. Every
declared row and column must still be recoverable from the certificate.

Letter-content groups are useful evaluation batches because native
polynomial coefficients have definite letter multiplicities. They are
**not automatically independent symmetry or differential blocks**:
highest-weight combinations and differentiated columns can link several
content groups. A complete elimination must retain those cross-group
relations. A genuine direct-sum decomposition may be used only after
proving that the native differential, finite-colour identities and
required symmetries preserve every proposed block and that all blocks
have been included.

No random hash or selected-component map may replace the native
equations. The future representation must keep the complete charge and
derivative spaces and every finite-colour relation.

## Separate an integral rank certificate from a rational solution

For an integer matrix, a nonzero complete-size determinant modulo a
declared prime proves the corresponding rational determinant is nonzero.
If its size equals the independently proved full finite dimension, this
already certifies an injective coordinate frame. Computing the enormous
rational value of that determinant is not required for this implication.

A future sparse modular factorization could therefore certify the full
frame, with a complete recorded elimination or factorization certificate
and independent replay of the decisive native entries. A second prime is
a useful independent check; neither modular zeroes nor agreement between
two primes prove an exact rational identity by themselves.

Rational candidate reconstruction must remain separate. Every proposed
relation must be substituted into **every** native coefficient equation
and checked exactly. Any reconstruction method must keep coefficient
growth and overflow explicit. The candidate's full literal differential,
symmetry equations and nonzero detector still require independent checks.

Sparse elimination can become dense. This proposal therefore requires
measured fill and simultaneous-memory accounting before any feasibility
claim. Merely changing the matrix container to a sparse type does not
establish that the fixed resource budget can be met.

## Keep full kernel and product obligations

The complete conjugation-kernel construction must remain an exact solve
on the whole declared native space. Incremental storage or a structural
factorization is acceptable only with a proof of complete dimension and
full residual verification.

The lower-factor test may retain its exact row-factorization criterion:
the Cartan map factors through the complete outgoing map precisely when
it vanishes on the full outgoing cycle kernel. A future certificate should
permit bounded-memory verification of every original column, rather than
materializing every kernel vector. This is a storage change, not a
replacement of the complete factor domain by selected examples.

Every admissible proper product, both complete translation-parent spaces,
the stable image and the full accepted-family registry must still be
annihilated jointly by the same nonzero detector. If a previously used
vanishing shortcut fails, the unresolved block must be retained. No
primitive claim may be inferred from a character screen alone.

## Budget every retained object and every verification pass

A block implementation must bound simultaneous active matrices, basis
expressions, pivot data, caches and reviewer workspaces. Independent
reviewers may stream certificates, but must still reproduce all decisive
integer coefficients and exact relations. Regenerating omitted data also
consumes the same permanent wall and processor budget.

Out-of-core storage is subject to the unchanged aggregate disk budget.
It is not an unlimited substitute for memory. A future certificate format
should therefore state its complete file inventory and worst retained
size before a fresh trial begins.

## Add an explicit cancellation path

A future, separately frozen controller should provide a registered cancel
command that records the reason, terminates only its mathematical worker,
reaps that worker and finalizes actual processor and memory accounting.
It should preserve partial outputs and use a distinct cancellation status.
It must continue to retain parent-death termination as a fallback.

The current failed trial is not repaired by this proposal. Its stage stays
`reserved` in the original receipt, and its discovery worker measurements
remain unavailable.

## Freeze dependencies and subsequent experiments explicitly

The proposed dependency controls are described in
[DEPENDENCY_PROVENANCE.md](DEPENDENCY_PROVENANCE.md). Any implemented
architecture would need new generic controls, independent review, an
immutable source and dependency publication, and its own prospective
registration before selecting a genuinely fresh task.

The already disclosed task can be used as exposed development work with
that provenance stated. It cannot receive a silently restarted discovery
clock or retroactive held-out status. The unchanged scientific tests and
resource requirements remain controlling.
