import local as l, sys

l.P = int(sys.argv[1])
idx = l.idx


def gens(k):
    return "ABL" if k % 2 == 0 else ("BC" if l.P == 251 else "CB")


n = int(sys.argv[2])
print(l.P, sum(len(gens(k)) for k in range(1, n + 1)))
for k in range(1, n + 1):
    for a in gens(k):
        print(idx(k, a), k, a, 0, "ABC".index(a) if a != "L" else 0)
for k in range(1, n + 1):
    i = lambda s: idx(k, s)
    if k % 2 == 0:
        print(0, i("L"), i("B"), 0, 2 * k)
        print(1, i("B"), i("A"), 0, 1)
        print(3, i("A"), i("B"), 0, 2)
    else:
        print(1, i("C"), i("B"), 0, 2)
        print(3, i("B"), i("C"), 0, 1)
    for j in range(2, k, 2):
        if k % 2:
            print(0, i("B"), idx(j, "A"), idx(k - j, "C"), 1)
            print(0, i("C"), idx(j, "B"), idx(k - j, "C"), -2)
        else:
            print(0, i("A"), idx(j, "A"), idx(k - j, "B"), 2)
print(-1)
for k in range(2):
    print(k, 0, 0, 0, 0, 0, 0, 1)
print(-1)
