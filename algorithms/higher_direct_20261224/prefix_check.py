"""Check symmetric prefixes against two independent adjacent-word reductions."""

from fractions import Fraction as F
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from prefix import ORTHOGONAL, compile_source, raw


def words():
    # Instrument only the auxiliary contractions of the upstream program.
    # Sorting, symmetric means, shear and all the cut tables stay unchanged.
    src = (ORTHOGONAL / "axial_moments.cpp").read_text()

    def extend(before, after):
        nonlocal src
        assert src.count(before) == 1
        src = src.replace(before, after)

    extend('k == "L" || k == "D"', 'k == "V" || k == "DD" || k == "L" || k == "D"')
    # A cyclic block of three or five consecutive H matrices has the
    # same product as H. Ordered disjoint triples count the second derivative.
    extend(
        "struct Output {",
        r"""
    int marked(const W &w, int n, bool twice){
      auto block=[&](int a,int b){
          if(n < b) return false;
          for (int i=0;i<b;i++)if(w[(i+a)%n])return false;
          return true;
      };
      int s=0;
      if(!twice){
          for(int a=0;a<n;a++)s+=block(a,5);
      }else{
          for(int a=0;a<n;a++)if(block(a,3))
              for(int b=a+3;b<=a+n-3;b++)s+=block(b,3);
      }
      return s;
    }
    struct Output {""",
    )
    extend(
        'out.add("D", -sign * A.trip, v);',
        r"""out.add("D", -sign * A.trip, v);
    out.add("DD", -sign*A.sgn*marked(w,n,true),v);
    out.add("V", -sign*A.sgn*marked(w,n,false),v);""",
    )
    extend(
        'out.add("b" + to_string(i), sign * A.trip, x);',
        r"""out.add("b" + to_string(i), sign * A.trip, x);
    out.add("c"+to_string(i), sign*A.sgn*marked(u,n+1,true),x);
    out.add("v"+to_string(i), sign*A.sgn*marked(u,n+1,false),x);""",
    )
    extend(
        'out.add("D" + k, sign * A.trip, v);',
        r"""out.add("D" + k, sign * A.trip, v);
    out.add("DD"+k, sign*A.sgn*marked(u,n+2,true),v);
    out.add("V"+k, sign*A.sgn*marked(u,n+2,false),v);""",
    )
    with TemporaryDirectory() as tmp:
        cpp = Path(tmp) / "audit.cpp"
        cpp.write_text(src)
        exe = Path(tmp) / "words"
        compile_source(cpp, exe)
        result = []
        for mode in ("low", "top"):
            a, b = [
                subprocess.check_output([str(exe), mode, *args], text=True)
                for args in ([], ["audit"])
            ]
            assert a == b
            result.append(a)
        return "".join(result)


def terms(data):
    table = {}
    for line in data.splitlines():
        cut, m, t, k, w = line.split()
        m = (
            tuple(sorted([m[j : j + 3] for j in range(0, len(m), 3)]))
            if m != "-"
            else ()
        )
        key = int(cut), m, t
        val = (F(k), F(w))
        assert key not in table or table[key][0] == val[0]
        table[key] = val
    return table


def check(data, original):
    # Use all common moment lists with complete shift coverage.
    a, b = terms(data), terms(original)
    done = extra = 0
    for key in sorted(a.keys() | b.keys()):
        h, m, t = key
        deg = tuple(sorted(sum(map(int, v)) for v in m))
        allowed = {
            (): 7,
            (2,): 5,
            (4,): 3,
            (3,): 2,
            (2, 2): 3,
            (2, 2, 2): 3,
            (2, 4): 2,
            (3, 3): 2,
        }
        if h > allowed.get(deg, -1):
            continue
        balance = sum(int(v[1]) - int(v[2]) for v in m)
        if h == 3 and deg in ((4,), (2, 2, 2)) and balance:
            continue
        if h == 5 and deg == (2,) and balance:
            continue
        if deg in ((2, 4), (3, 3)) and (t not in ("L", "D", "DD", "V") or balance):
            continue
        if deg == (3,) and t[0] not in "abcv":
            continue
        if h == 7 and t not in ("L", "D", "V", "DD", "44", "00", "03"):
            continue
        k, w = a.get(key, (0, 0))
        old, rev = b.get(key, (0, 0))
        assert k == old, (key, k, old)
        done += 1
        if h <= 3 or not deg:
            if (
                t in ("L", "D", "DD", "V")
                and all(n % 2 == 0 for n in deg)
                and len(m) <= 3
                and sum(deg) <= 6
                and deg != (2, 4)
            ):
                assert w == rev, (key, w, rev)
                extra += 1
    assert (done, extra) == (771, 102)
    print(
        "Both word reductions",
        done,
        "split moments and",
        extra,
        "orthogonal corrections",
    )
    for t in ("L", "D", "DD", "V"):
        assert a[7, (), t] == b[7, (), t]
        print("Order seven", t, *a[7, (), t])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(raw(), words())
