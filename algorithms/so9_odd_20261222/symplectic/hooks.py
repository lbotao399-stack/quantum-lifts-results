"""Reuse the single-circle action and the seminormal exchange on three slots."""

from pathlib import Path
from prepare import ROOT


def prepare_hooks(source):
    ordinary = Path("ordinary.hpp").read_text()
    for a, b in (
        ("d - p - 10", "d - p - 14"),
        ("G[j].name == 'B'", "G[j].name == 'D'"),
        ("{p, 0}", "{p, J(a)}"),
    ):
        assert ordinary.count(a) == (2 if a == "{p, 0}" else 1)
        ordinary = ordinary.replace(a, b)
    Path("paired.hpp").write_text(ordinary)
    s = (ROOT.parent / "so9_window_20261221/mixed.cpp").read_text()
    # Replace the input by actual restrictions from the first substitution.
    s = s[: s.index("// The two leading")] + s[s.index("int length0;") :]
    s = (
        s[: s.index("Lifted &one")]
        + (source / "input.hpp").read_text()
        + s[s.index("// The removed") :]
    )
    s = (
        s.replace("length0 == 13", "length0 == 12")
        .replace("readloop();", "")
        .replace('#include "deform.hpp"', '#include "ordinary.hpp"')
    )
    s = (
        s[: s.index("        for (int size")]
        + "        C=changeSlot(t,a,u,b.x).closed;\n"
        + s[s.index("        for (auto &[key, X] : b.closed)") :]
    )
    s = (
        s[: s.index('  if (length0 == 12) {\n    cout << "mixed "')]
        + s[s.index("  int j = Factor(Mat(R.row") :]
    )
    Path("mixed.cpp").write_text(s)
