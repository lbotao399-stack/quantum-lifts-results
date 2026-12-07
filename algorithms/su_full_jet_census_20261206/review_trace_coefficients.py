"""Compare three complete rational finite-colour quotients with identical ordered multitraces."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from low_levels import finite_sector, native


def review(repository):
    native(repository)
    from fortuity.full.words import multitraces_with_letters
    cases = []
    for n in (3,4):
        for shape in (((False,4),), ((False,6),), ((False,3),(True,2)), ((True,3),(False,2)),
                      ((False,2),(True,2),(False,1)), ((True,2),(False,2),(True,2))):
            letters = [(i+1,0,() if odd else (0,)) for i,(odd,_) in enumerate(shape)]
            content = tuple(l for l,(_,m) in zip(letters,shape,strict=True) for _ in range(m))
            labels = {l:i for i,l in enumerate(letters)}
            words = tuple(tuple(tuple(labels[l] for l in tr) for tr in w)
                          for w in sorted(multitraces_with_letters(content,len(content))))
            natural = None
            for method in ("polynomial","antisymmetrizer","coefficients"):
                basis, coordinates = finite_sector(n,shape,words,method)
                encoded = json.dumps([list(basis),coordinates],separators=(",",":")).encode()
                if natural is None:
                    natural = encoded
                elif encoded != natural:
                    raise ArithmeticError((n,shape,method,"Different finite-colour trace relations"))
            cases.append(dict(colours=n,shape=shape,stable=len(words),finite=len(basis),
                              rational_coordinates_sha256=sha256(natural).hexdigest()))
    return cases


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = review(args.repository.resolve())
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The independent finite trace control differs")
    print(len(result),sum(r["stable"] for r in result),sum(r["finite"] for r in result))
