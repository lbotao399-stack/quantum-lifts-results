import local as l
import sys

l.P = int(sys.argv[1])
for k in range(1, 7):
    for s in l.gens(k):
        if s == "L":
            continue
        for v, f in l.rules((k, s), "ins"):
            a, b = v
            print(l.idx(k, s), l.idx(*a), l.idx(*b), l.mod(-a[0] * b[0] * f))
print(-1)
