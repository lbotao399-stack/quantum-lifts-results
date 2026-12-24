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

    extend(
        'k == "L" || k == "D"',
        'k == "V" || k == "DD" || k == "L" || k == "D" || k=="a4" || k=="b3" || k=="34" || k=="D33"',
    )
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
    // Pick ordered, disjoint cyclic strings of H's, replace each by
    // a single H and take the two-dimensional trace literally.
    int direct(const W &w, int n, vector<int> order) {
      if(n>15 || n<accumulate(order.begin(),order.end(),0))return 0;
      auto trace=[&](unsigned skip){
        int v=0;
        for(int a=0;a<2;++a){
          int j=a,x=1;
          for(int k=0;k<n;k++)if(!(skip>>k&1)){
            if(!w[k])x*=1-2*j;
            else if(j==w[k]-1)j^=1;
            else { x=0; break; }
          }
          if(j==a)v+=x;
        }
        return v;
      };
      auto visit=[&](auto& self, int i, unsigned used, unsigned skip)->int{
        if(i==(int)order.size())return trace(skip);
        int v=0;
        for(int k=0;k<n;k++) {
          unsigned mask=0;
          for(int j=0;j<order[i];j++){
            int q=(k+j)%n;
            if(w[q] || (used>>q&1)){mask=0;break;}
            mask|=1U<<q;
          }
          if(mask)v+=self(self,i+1,used|mask, skip|(mask^(1U<<k)));
        }
        return v;
      };
      return visit(visit,0,0,0);
    }
    struct Output {""",
    )
    extend(
        'out.add("D", -sign * A.trip, v);',
        r"""out.add("D", -sign * A.trip, v);
    out.add("DD", -sign*A.sgn*marked(w,n,true),v);
    out.add("V", -sign*A.sgn*marked(w,n,false),v);
    out.add("a4",sign*direct(w,n,{4}),v);
    out.add("b3",sign*direct(w,n,{2,3}),v);
    out.add("34",sign*direct(w,n,{2,4}),v);
    out.add("D33",sign*direct(w,n,{2,2,3}),v);""",
    )
    extend(
        'out.add("b" + to_string(i), sign * A.trip, x);',
        r"""out.add("b" + to_string(i), sign * A.trip, x);
    out.add("c"+to_string(i), sign*A.sgn*marked(u,n+1,true),x);
    out.add("v"+to_string(i), sign*A.sgn*marked(u,n+1,false),x);
    out.add(to_string(i)+"4",sign*direct(u,n+1,{4}),x);
    out.add("D"+to_string(i)+"3",sign*direct(u,n+1,{2,3}),x);""",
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
    done = extra = extended = 0
    new = {"a4", "b3", "34", "D33", "04", "14", "24", "D03", "D13", "D23"}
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
        if t in new:
            if 3 * h + sum(deg) + int(t not in ("a4", "b3", "34", "D33")) <= 15:
                assert k == old, (key, k, old)
                extended += 1
            continue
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
    print("Additional quartic and cubic combinations", extended)
    assert (done, extra, extended) == (771, 102, 93)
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
