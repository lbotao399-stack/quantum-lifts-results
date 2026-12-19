"""Independent scalar cuts for the two linear tests in the SO(19) calculation.

The only inputs are the native cut table, S=1, and the specified symmetric
traces. The coefficient of i^h is stored at order h after removing the
Pauli scalar determinant. There is no finite-field arithmetic.
"""

from fractions import Fraction as F
from moments import words


def phase(w):
    """Return k mod 4 with <sigma_word>=i^k, or None if it vanishes."""
    k = 0
    x = 0
    for j in w:
        y = j + 1
        if x and x != y:
            k += 1 if (y - x) % 3 == 1 else -1
        x ^= y
    return k % 4 if not x else None


class Test:
    def __init__(self):
        self.count = 0
        self.logs = {}

    def run(self):
        # T denotes the scalar-independent unmarked trace. K alone has
        # a symmetric quadratic moment of rank one or two. Missing terms
        # in the lower products are zero by degree or by pair count.
        K = {(0, ()): 1}
        T = {(0, ()): 19}
        for j in range(2):
            K[0, (j, j)] = 1

        def swap(table, h, w):
            x, y = w[0:2]
            if x == y:
                return 0
            ans = 0
            for j, z in enumerate(w[2:], 2):
                if x + y + z != 3:
                    continue
                a, b = w[2:j], w[j + 1 :]
                for k in range(h):
                    ans += K.get((k, a), 0) * table.get((h - 1 - k, b), 0)
                    if table is T:
                        ans += T.get((k, a), 0) * K.get((h - 1 - k, b), 0)
                if table is T:
                    ans -= 4 * (-1) ** len(a) * K.get((h - 1, a[::-1] + b), 0)
            return ans if (y - x) % 3 == 1 else -ans

        for order in range(1, 5):
            for degree in range(3 if order <= 2 else 1):
                for j in range(degree + 1):
                    indices = order + 2 * (degree - j), order + 2 * j, order
                    n = sum(indices)
                    for table, label in ((K, "K"), (T, "T")):
                        if degree > 1 and table is T:
                            continue
                        fresh = {}
                        for w in words(*indices):
                            fresh[w] = 0
                            for i in range(n - 1):
                                if w[i] > w[i + 1]:
                                    v = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
                                    fresh[w] = fresh[v] + swap(
                                        table, order, w[i:] + w[:i]
                                    )
                                    break
                        mean = F(sum(fresh.values()), len(fresh))
                        ans = 0
                        for w, value in fresh.items():
                            sign = phase(w)
                            assert sign is not None and not (order + sign) % 2
                            x = value - mean
                            assert value == fresh[w[1:] + w[:1]]
                            assert x == (-1) ** n * (fresh[w[::-1]] - mean)
                            assert value - fresh[(w[1], w[0]) + w[2:]] == swap(
                                table, order, w
                            )
                            table[order, w] = x
                            ans += (-1) ** ((order + sign) // 2) * x
                        self.count += len(fresh)
                        self.logs[label, order, degree, j] = F((-1) ** (n + 1) * ans, n)
        return self.logs


if __name__ == "__main__":
    test = Test()
    print(test.run(), test.count)
