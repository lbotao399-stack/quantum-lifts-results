"""Reconstruct every signed space, product, partner and physical quotient."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
for path in (HERE.parent, HERE.parent / "level35", HERE):
    sys.path.insert(0, str(path))
import window
import physical
import fates
import images
import lowering
import partners
from level35.census import compare

if not __debug__:
    raise RuntimeError("enable assertions")


def run(work, write):
    old = HERE.parent / "level35/data/su3-35.json.gz"
    rows, new = compare(work, 36, old, 118)
    cart = work / "cart/routes"
    c = window.cartan(cart, rows)
    lowering.verify(rows, new, c)
    images.supplement(rows, work, c)
    images.classify(rows, new, c)
    window.DATA = physical.DATA = window.unitary.DATA = HERE / "data"
    physical.store("su3-36-cartan.jsonl.gz", cart.read_bytes(), write)
    partners.match(rows, new, c, write)
    seq = [rows[t] for t in sorted(rows, key=lambda t: (sum(t), t))]
    window.unitary.write("SU3", 36, seq, write)
    window.audit(36)
    fates.verify(rows, write)


if __name__ == "__main__":
    run(Path(sys.argv[1]), "--write" in sys.argv)
