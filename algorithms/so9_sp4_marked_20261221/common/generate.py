"""Test common relations on the full set of inputs above the diagonal."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = HERE.parent / "planes"
sys.path.insert(0, str(BASE))
import replay

EXPECT = {
    "HCC-12": 10, "HCCA-12": 21, "HDC-12": 12, "ICC-12": 9,
    "HDCA-12": 23, "HDD-12": 3, "ICCA-12": 16, "IDC-12": 5,
    "EEEA-14": 17, "FEE-14": 29, "FFCA-14": 83, "GECA-14": 191,
    "GFC-14": 90, "HDCA-14": 190, "HEC-14": 138, "ICCA-14": 92,
    "IDC-14": 108, "JCC-14": 60,
}


def generate(work):
    for f in [
        Path(__file__), *sorted(BASE.glob("*.cpp")), *sorted(BASE.glob("*.py")),
        *replay.SOURCES, replay.FRONT / "slots.cpp",
        *(replay.FRONT / (t + ".hpp") for t in ("field", "paths", "tail", "rank")),
        HERE.parent / "ideal/identities.py",
        ROOT / "su_windows_20261220/characters.py",
        ROOT / "so9_sp4_window_20261221/weyl.py",
        ROOT / "sp4_33_20261221/data/sp4.json.gz",
        ROOT / "sp4_33_20261221/data/cartan.txt",
        ROOT / "so9_sp4_33_20261221/data/comparison.csv",
        ROOT / "so9_sp4_33_20261221/data/marked-shifts.csv",
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    src = (BASE / "assembly.py").read_text()
    tags = sorted({"HDAA"} | {k.split("-")[0] for k in EXPECT})
    src = src[:src.index("tags = ")] + f"tags = {tags!r}\n" + src[src.index("seq = {p for"):]
    src = src.replace("Path(__file__).resolve().parents[2]", "Path(sys.argv.pop(1))")
    (work / "assembly.py").write_text(src)
    source = (BASE / "planes.cpp").read_text()
    assert source.count("n - y <= 2") == 1
    (work / "planes.cpp").write_text(source.replace("n - y <= 2", "n - y <= (y <= 12 ? 4 : 2)"))
    subprocess.run(
        [replay.CXX, "-std=c++20", "-O3", "-I", replay.FRONT, "-I", BASE,
         "planes.cpp", *replay.SOURCES, *replay.LIB, "-o", "planes"],
        cwd=work, check=True
    )
    for p in ("251", "239"):
        print("prime", p)
        with TemporaryDirectory(dir=work) as folder:
            d = Path(folder)
            for s in ("r4", "r7", "source", "pick"):
                (d / s).mkdir()
            for w in ("7", "4"):
                with (d / ("w" + w)).open("w") as out:
                    subprocess.run([sys.executable, "-B", work / "assembly.py", ROOT, w, p],
                                   stdout=out, check=True, cwd=d)
                with (d / ("l" + w)).open("w") as out:
                    subprocess.run([work / "planes", "../w" + w],
                                   stdout=out, check=True, cwd=d / ("r" + w))
                print("planes", w, sha256((d / ("w" + w)).read_bytes()).hexdigest())
            source = (BASE / "span.py").read_text().split('if __name__')[0]
            source = source.replace("Path(__file__).resolve().parents[2]", "Path(sys.argv.pop(1))")
            source += f"\nresult = build()\nfor t,n in {EXPECT!r}.items():\n    assert result[t].ncols() == n\n"
            (d / "test.py").write_text(source)
            subprocess.run([sys.executable, "-B", "test.py", ROOT, p], cwd=d, check=True)
    print("ALL 18 INPUTS CHECKED")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as folder:
        generate(Path(folder).resolve())
