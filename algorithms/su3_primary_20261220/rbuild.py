"""Instantiate the existing path and product operations in rational arithmetic."""

from pathlib import Path

base = Path(__file__).resolve().parent
shared = base.parent / "frontier_20261220"


def source(f):
    return (shared / f if (shared / f).exists() else base / f).read_text()


def replace(s, pairs):
    for k, v in pairs.items():
        assert k in s, k
        s = s.replace(k, v)
    return s


def write(f, s):
    Path(f).write_text(s)


def adapt():
    Path("pivot").mkdir(exist_ok=True)
    for f in ("field.cpp", "field.hpp"):
        write("pivot/" + f, source(f))
    write("field.hpp", "#define OVER_RATIONALS\n" + source("rational.hpp"))
    s = source("field.hpp")
    u = source("field.cpp")
    s = (
        s[s.index("struct View {") : s.index("// Pivot rows")]
        + u[u.index("bool View::any") : u.index("static inline float")]
    )
    write(
        "small.hpp",
        replace(
            s,
            {
                "int factor": "const Q &factor",
                "int q) const": "const Q &q) const",
                "int f) {": "const Q &f) {",
                "  f = mod(f);": "",
                "  q = mod(q);": "",
            },
        ),
    )
    write(
        "paths.hpp",
        replace(
            source("paths.hpp"),
            {
                "map<Shape, Pair> &split": "map<Shape, ScalarPair> &split",
                "int exchange(": "Q exchange(",
                "int transport(": "Q transport(",
            },
        ),
    )
    s = source("slots.cpp")
    s = (
        s[: s.index("  FILE *f =")]
        + """  ifstream f(name);
  auto read=[&](){int x;assert(f>>x);return x;};
  auto scalar=[&](){Q x;assert(f>>x);return x;};
"""
        + s[s.index("  cap = read();") :]
    )
    s = (
        s[: s.index("  int v;\n  assert(fscanf")]
        + """  int v;assert(!(f>>v));
"""
        + s[s.index("}\nint ntab") :]
    )
    s = replace(
        s,
        {
            "  P = read();": "  assert(read()==0);",
            "  assert(P == 251 || P == 239);": "",
            "centre(read())": "scalar()",
            "q = mod(q + ntab(drop(t, i)))": "q += ntab(drop(t, i))",
            "map<Shape, Pair>": "map<Shape, ScalarPair>",
            "Pair f =": "ScalarPair f =",
            "int z = 0;": "Q z = 0;",
            "int e = 0, d = 0;": "Q e = 0, d = 0;",
            "map<Shape, int>": "map<Shape, Q>",
            "int b = inv(d);": "Q b = inv(d);",
            "static int coeff": "static Q coeff",
            "int h = 0;": "Q h = 0;",
            "map<ExchangeKey, int>": "map<ExchangeKey, Q>",
            "int exchange(": "Q exchange(",
            "int transport(": "Q transport(",
        },
    )
    write("slots.cpp", s.replace("map<Shape, Q> memo;", "map<Shape, int> memo;"))
    s = source("prefix.cpp")
    s = (
        s[: s.index("static size_t bytes")]
        + """size_t frame_cap = 0;
void trim_frames(size_t){}
static void save_frame(const Shape &t,int b,int j,Handle f){
  Label z(t,b,j);
  assert(!frames.count(z));
  frames[z].item=f;
}
"""
        + s[s.index("static void prepare(") :]
    )
    s = (
        s[: s.index("  auto &e = frames.at(z);")]
        + """  return frames.at(z).item;
"""
        + s[s.index("}\nMat single2") :]
    )
    write(
        "prefix.cpp",
        replace(
            s,
            {
                "int f = t.T": "Q f = t.T",
                "int f = lab.B": "Q f = lab.B",
                "int x = inv(": "Q x = inv(",
            },
        ),
    )
    write(
        "tail.hpp", replace(source("tail.hpp"), {"int f, View A": "const Q &f, View A"})
    )
    write(
        "tail.cpp",
        replace(
            source("tail.cpp"),
            {
                "int t = 0;": "::Q t = 0;",
                "int swap_entry": "Q swap_entry",
                "int f = L.T": "Q f = L.T",
                "int r = inv(": "Q r = inv(",
                "int f = swap_entry": "Q f = swap_entry",
                "int r = swap_entry": "Q r = swap_entry",
            },
        ),
    )
    s = source("differential.cpp")
    s = s[: s.index("void Splits::insert(")] + s[s.index("void tensor_add(") :]
    write(
        "differential.cpp",
        replace(
            s, {"int z = centre": "Q z = centre", "int f, View A": "const Q &f, View A"}
        ),
    )
    write(
        "products.cpp",
        replace(
            source("products.cpp"),
            {
                "int twist(": "Q twist(",
                "int x = twist": "Q x = twist",
                "int z = x * transport": "Q z = x * transport",
                "int f = transport": "Q f = transport",
                "int z = f * twist": "Q z = f * twist",
                "int z, View U": "const Q &z, View U",
                "int weight = mod": "Q weight = mod",
                "int m = split": "Q m = split",
                "int f = split": "Q f = split",
            },
        ),
    )
    s = source("rank.cpp")
    write(
        "rank.hpp",
        '#include "tail.hpp"\n' + s[s.index("Mat gather(") : s.index("Mat evaluate(")],
    )
    for f in ("form.hpp", "ingest.hpp", "recipes.hpp", "batch.hpp", "qpanel.cpp"):
        write(f, source(f))


if __name__ == "__main__":
    adapt()
