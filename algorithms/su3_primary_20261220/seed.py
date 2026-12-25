from fractions import Fraction as F
from math import factorial as fac
from collections import Counter


def encode(row, unpack, tot):
    cases = Counter()
    words = set()
    patterns = set()
    with open("seed-rational", "w") as file:
        for w, r in row.items():
            letters = [unpack(i) for t in w for i in t]
            lengths = "".join(str(len(t)) for t in w)
            assert len(letters) == 7
            s = [p + q + m.bit_count() for p, q, m in letters]
            indices = sorted(range(7), key=lambda i: s[i])
            y = "".join(str(k) for k in s)
            a = [1 + (m.bit_count() % 2) for p, q, m in letters]
            k = sum(a[j] * a[i] for j in range(7) for i in range(j) if s[i] > s[j])
            x = ""
            d = tot
            previous = 0
            for j in indices:
                p, q, m = letters[j]
                h = m.bit_count()
                n = p + q
                x += (
                    "3" * p
                    + "4" * q
                    + "".join(str(i) for i in range(3) if m & (1 << i))
                )
                k += n * (n - 1) // 2 + n * (h + previous)
                previous += 1 + h
                d *= fac(p) * fac(q)
            k += sum(x[i] == "4" and x[j] == "3" for j in range(10) for i in range(j))
            assert sorted(x) == list("0011223344")
            z = F((-1) ** k * r, d)
            print(z, x, y, lengths, file=file)
            words.add(x)
            patterns.add((y, lengths))
            cases["".join(sorted(y))] += 1
    print(cases, len(patterns), len(words))


def lower():
    import parent as m

    row = m.read()
    for op in [(1, 0), (2, 1), (2, 2), (4, 1), (4, 2)]:
        row = m.op(row, *op)
    assert (
        m.digest(row)
        == "852602d8c43fd503a13e2cb27038e6eb75883fb885887b3d5c83751e81a798b6"
    )
    encode(row, m.unpack, m.tot)


def reduce(prime):
    with open("../seed-rational") as src, open("seed", "w") as out:
        for line in src:
            a, *rest = line.split()
            z = F(a)
            if prime:
                z = (z.numerator * pow(z.denominator, -1, prime)) % prime
            print(z, *rest, file=out)


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 1:
        lower()
    else:
        reduce(int(sys.argv[1]))
