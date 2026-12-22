"""Compare the full forward and transposed arrays for one quartic channel."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import os
from run import ROOT, stage, nine


def test():
    stage()
    s = Path("products.cpp").read_text()
    s = s[: s.index("int rankOf(")]
    assert s.count("    Mat Z(p.h(), width * nj);") == 1
    s = s.replace(
        "    Mat Z(p.h(), width * nj);",
        """    if(u!=part("DDBA")){ start+=ni*nj;continue; }
    Mat Z(p.h(), width * nj);""",
    )
    s = (
        s[: s.index("      ReverseProduct(")]
        + """      if(getenv("FORWARD")) {
        auto V=Loop(u,l,1,m,X).get(t);
        for(int j=0;j<nj;j++)
          T.col(j*width,width).assign(mm(p.L,pack(p.w,V[j],width)));
      } else {
        ReverseProduct(u,l,1,m,X).all(proj,T);
      }
      cout << "mark " << m <<" "<< T.m<<" "<<T.n<<" "<<now()<<endl;
      string tag=getenv("FORWARD")?"forward":"backward";
      File out(tag+to_string(m),true);
      out.write(T);
      out.close();
      Z.view().plus(T);
    }
    assert(Z.any());
    return Z;
  }
  abort();
}
int main(int argc,char **argv) {
  input(argv[1]); directory=argv[2]; readins(); readloop();
  flowcap=14;
  auto s=part("DB");
  auto M=direct(s,part("FECB"),4,4,scalar(s,2));
  cout<<"projected "<<M.m<<" "<<M.n<<" "<<now()<<" "<<resident()<<endl;
}
"""
    )
    Path("speed.cpp").write_text(s)
    print(sha256(Path(__file__).read_bytes()).hexdigest(), "time_paths.py")
    print(sha256(s.encode()).hexdigest(), "speed.cpp")
    nine.call(
        [
            nine.CXX,
            "-O3",
            "-std=c++20",
            "-I",
            nine.FRONT,
            "speed.cpp",
            "field.o",
            "-lz",
            *nine.BLAS,
            "-o",
            "speed",
        ]
    )
    for a, b in (("local", "rules"), ("loop", "loop"), ("insert", "in")):
        nine.py(a + ".py", "251", log=b + "251")
    nine.call(["./base", "rules251", "b251", "FECB"], log="basis.log", NOSECTION="1")
    nine.ENV.pop("FORWARD", None)
    for tag, opts in [("backward", {}), ("forward", {"FORWARD": "1"})]:
        nine.call(["./speed", "rules251", "b251"], log=tag, **opts)
        print(tag, Path(tag).read_text().strip())
    import gzip

    for m in range(1, 5):
        a, b = [
            gzip.decompress(Path(k + str(m)).read_bytes())
            for k in ["forward", "backward"]
        ]
        assert a == b
        print("identical", m, len(a), sha256(a).hexdigest())


if __name__ == "__main__":
    with TemporaryDirectory(suffix=".nosync") as d:
        os.chdir(d)
        test()
