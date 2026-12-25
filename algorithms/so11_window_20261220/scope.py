"""Exact positive-jet universe and zero blocks for the SO(11) track."""

from collections import Counter
import gzip
import hashlib
from pathlib import Path
import sys


def blocks():
    # For odd defining dimension conjugation by any reflection equals
    # conjugation by its negative in the group. Only the plus space occurs.
    yield "j,n_plus,n_minus,theta_1,theta_2,theta_3,length,reflection\n"
    for j in range(37):
        for a in range(j // 3 + 1):
            for b in range((j - 3 * a) // 3 + 1):
                r = j - 3 * (a + b)
                if r % 2:
                    continue
                for i in range(r // 2 + 1):
                    for k in range(r // 2 - i + 1):
                        h = r // 2 - i - k
                        for y in range(a + b + i + k + h + 1):
                            yield f"{j},{a},{b},{i},{k},{h},{y},1\n"


def main():
    raw = "".join(blocks()).encode()
    name = Path(__file__).resolve().with_name("scope.csv.gz")
    if sys.argv[1:] == ["--record"]:
        name.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(name.read_bytes()) == raw
    rows = Counter()
    charges = Counter()
    for line in raw.splitlines()[1:]:
        j, a, b, i, k, h, y, sign = map(int, line.split(b","))
        assert j == 3 * (a + b) + 2 * (i + k + h) and sign == 1
        rows[j] += 1
        charges[j] += y == 0
    for j in range(37):
        n = m = 0
        for r in range(j // 3 + 1):
            for s in range(j // 2 + 1):
                if 3 * r + 2 * s == j:
                    u = (r + 1) * (s + 1) * (s + 2) // 2
                    n += u
                    m += u * (r + s + 1)
        assert (charges[j], rows[j]) == (n, m)
    print(sum(charges.values()), sum(rows.values()), hashlib.sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
