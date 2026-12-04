# Generic reviewer-control development

The first generic control invocation completed its mathematical assertions,
then failed while serializing FLINT integer objects in the illustrative
matrix to JSON (`TypeError: Object of type fmpz is not JSON serializable`).
No scientific task or accepted certificate resulted from that invocation.
The control now explicitly converts those display entries to Python
integers. The subsequent receipt records the complete corrected run.
