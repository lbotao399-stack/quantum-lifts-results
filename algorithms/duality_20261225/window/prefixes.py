"""Pass the list of all packet sizes to the existing signed prefix calculation."""

from charges import code  # also selects the audited prefix package
import prefix
import sys


def start(r, t):
    d = sum(t)
    return max(2 * r + 2, d - (4 if d == 2 * r + 7 else 3))


if __name__ == "__main__":
    r = int(sys.argv[1])
    letter = sys.argv[2]
    prefix.setup(r, letter)
    seq = []
    for name in sys.argv[3:]:
        t = prefix.ids.code(name)
        assert code(t) == name and (sum(t) < 2 * r + 7 or len(t) <= 3)
        seq.extend((name, y) for y in range(start(r, t), sum(t) + 1))
    prefix.make(letter, seq)
