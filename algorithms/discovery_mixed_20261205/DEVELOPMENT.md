# Retained development history

The 29 native tasks were registered before new task-dependent computation
at commit `e3624bf25419cba5b96a8ada305ac5ca98da3c99`. The zero-certificate
clarification was separately published before these runs at
`20e58c657a84072c7e8c8682467f6a30908abd41`. The original registration is
immutable; the addendum changes neither its task list nor its resources.

Before any native task, the first two-dimensional synthetic call to
`modular_zero.certify` stopped because python-flint 0.9.0's `nmod_mat`
has no `is_zero` method. The assertion was corrected to inspect every
entry of the exact modular residual. The repeated toy call then certified
the bound `2-1-1=0`. This was an interface failure in a generic control,
not a completed native computation or a discarded physical result.

The two initial mixed native tasks ran with exact start/end source pins.
Their executed 27-file source closure is retained in
`source_snapshots/executed_initial_sources.tar.gz`, with its complete
manifest alongside. Both constructors receive an integral literal
differential from the existing native generator.

Independent API review then requested an explicit integer-dtype check
inside the modular helper itself: a direct caller supplying floating-point
entries could otherwise reach an integer conversion. This was added only
after both initial tasks had finished. It does not change their integral
calculation. The initial archive is used to authenticate their original
producer bytes; the source pins have not been rewritten. The remaining
registered tasks use a separately archived guarded source closure. New
direct non-integral inputs are rejected, not rounded or truncated.

All task failures, if any, remain unknown and are retained with their
actual logs, exit status and source pins. A positive modular upper bound
is unresolved and goes to the complete rational constructor. None of
these development steps changes the scoring rubric or earns a point.
