"""Use the same divided letters, defining traces and signed path routines as at rank four."""

from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
FOUR = ALG / "sp4_product_20261221"
TRANSFER = ALG / "transfer_20261212"
sys.path[:0] = [str(FOUR), str(TRANSFER)]
W5 = tuple((s, s, 10 - s, 3 - s, 3 - s) for s in range(4))


def compile_source(src, out, *flags):
    subprocess.run(
        [os.environ.get("CXX", "c++"), "-std=c++17", "-O3", *flags, src, "-o", out],
        check=True,
    )


def build(work):
    # Use standard headers on both clang and GCC. Expose the raw incoming coefficients too.
    p = (TRANSFER / "paths.cpp").read_text()
    old = "if(!in&&e==2)for(auto&[k,v]:polys[i])"
    assert p.count(old) == 1
    names = "cstdint array cassert iostream map vector algorithm string sstream unordered_map numeric climits ctime"
    p = p.replace(
        "#include <bits/stdc++.h>", "\n".join(f"#include <{k}>" for k in names.split())
    )
    p = (
        p.replace(old, old.replace("!in&&", ""))
        .replace("move(v)", "std::move(v)")
        .replace("move(a)", "std::move(a)")
        .replace("move(t)", "std::move(t)")
    )
    (work / "paths.cpp").write_text(p)
    compile_source(work / "paths.cpp", work / "paths.so", "-fPIC", "-shared")
    compile_source(HERE / "forward.cpp", work / "verify", "-I", work)
