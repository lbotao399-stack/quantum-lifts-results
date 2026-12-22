"""Insert one exterior pair in the two-endpoint calculation."""

import sys
import local

local.P = int(sys.argv[1])
for k in range(1, 14):
    for s in local.gens(k):
        if s == "L":
            continue
        for (a, b), h in local.rules((k, s), "ins"):
            print(
                local.idx(k, s),
                local.idx(*a),
                local.idx(*b),
                local.mod(-h * a[0] * b[0]),
            )
print(-1)
