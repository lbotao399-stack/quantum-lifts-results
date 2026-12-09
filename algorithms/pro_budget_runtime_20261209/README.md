# Resource controls before a fresh discovery

This is a task-independent environment check. It selects no scientific
search window, imports no answer packet, and earns no research point.

The inherited `discovery_identity_20261205/trial_runtime.py` permits one
heavy worker with threads. Its Linux filter forbids new worker processes,
execution of other programs, changes to resource limits and changes to CPU
affinity. The controller and worker receive hard address-space limits whose
sum is the declared aggregate memory bound. CPU accounting includes both.

The synthetic check exercises the installed filter, an allowed shared-memory
thread, and an allocation exceeding a 512-MiB hard address-space limit:

```sh
python -B algorithms/pro_budget_runtime_20261209/review_runtime.py \
  --out algorithms/pro_budget_runtime_20261209/environment-review.json
```

The original runtime's disk observer samples every 50 milliseconds and its
file-size limit applies separately to each file. These controls alone do not
prove a strict aggregate peak for transient files between samples. A future
trial must also bound total simultaneous artifacts from its actual write
schedule, retain failures, and include all task-dependent preparation and
verification in the original elapsed-time and CPU budget. No resource
compliance or scientific acceptance is inferred for a future trial from this
environment check.

The first checker stopped because CPython reports the denied `setrlimit`
call as `ValueError`, whereas its exception handler admitted only
`OSError`. The initial source and failure receipt are retained in
`development/`. The corrected check accepts that documented exception path
only for the valid request to lower the CPU limit and additionally requires
the original hard and soft limits to remain unchanged.
