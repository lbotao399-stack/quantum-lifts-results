"""Compute the stable cyclic trace complex and its free products up to a selected dotted weight."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from degree_ten_census import digest, read
from low_levels import native
from pure_dotted_index_scan import positive_letters
from sparse_minor import minor


def canonical(word):
    length = len(word)
    first = min(word)
    representatives = [(word[k:] + word[:k], (-1)**(k*(length-1)))
                       for k in range(length) if word[k] == first]
    best = min(w for w, _ in representatives)
    signs = {s for w, s in representatives if w == best}
    return (best, signs.pop()) if len(signs) == 1 else (best, 0)


def necklaces(a, b, length, stride):
    words = []

    def extend(word, i, j, remaining):
        if remaining == 1:
            last = i*stride+j
            if last and last >= word[0]:
                trial = (*word, last)
                rep, sign = canonical(trial)
                if sign and rep == trial:
                    words.append(trial)
            return
        for u in range(i+1):
            for v in range(j+1):
                letter = u*stride+v
                if letter and (not word or letter >= word[0]) and i+j-u-v >= remaining-1:
                    extend((*word, letter), i-u, j-v, remaining-1)

    extend((), a, b, length)
    count = sum((-1)**(k*(length-1)) * positive_letters(
        (length//gcd(k,length),)*gcd(k,length), a, b) for k in range(length))
    if count != length*len(words):
        raise ArithmeticError("Signed cyclic orbits disagree with the rotation character")
    return words


def differential(word, stride, canon):
    image = Counter()
    for k, letter in enumerate(word):
        a, b = divmod(letter, stride)
        for u in range(a+1):
            for v in range(b+1):
                left = u*stride+v
                if left and left != letter:
                    key, sign = canon((*word[:k], left, letter-left, *word[k+1:]))
                    image[key] += (-1)**k * sign
    return {key:c for key,c in image.items() if c}


def connected(a, b, stride, check_native):
    previous = []
    ranks = {1:0}
    records = []
    for y in range(2,a+b+2):
        words = necklaces(a,b,y,stride) if y <= a+b else []
        indices = {w:i for i,w in enumerate(words)}
        canon = lru_cache(maxsize=16384)(canonical)

        def columns():
            for w in previous:
                values = differential(w,stride,canon)
                if check_native is not None:
                    letters = tuple((*divmod(x,stride),()) for x in w)
                    original = check_native(letters)
                    comparison = {tuple(i*stride+j for i,j,_ in dest):c for c,dest in original}
                    if values != comparison:
                        raise ArithmeticError("The literal splitting differs from the native trace")
                yield {indices[dest]:c % 1000003 for dest,c in values.items() if c % 1000003}

        witness = minor(len(words),columns())
        ranks[y-1] = len(witness["rows"])
        if y > 2:
            length = y-1
            upper = len(previous)-ranks[length-1]-ranks[length]
            expected = int(length == 2 and a*b != 0)
            if upper != expected:
                raise ArithmeticError((a,b,length,"cyclic rank bounds",upper,expected))
            records.append(dict(length=length,dimension=len(previous),outgoing=ranks[length],
                                determinant=witness["determinant"],cohomology=expected,
                                minor_sha256=sha256(json.dumps(witness,separators=(",",":")).encode()).hexdigest()))
        if check_native is not None:
            check_native.cache_clear()
        previous = words
    return records


def product_character(max_a, max_b):
    h = Counter({(0,0,0):1})
    for a in range(1,max_a+1):
        for b in range(1,max_b+1):
            for i in range(a,max_a+1):
                for j in range(b,max_b+1):
                    for y in range(2,2*min(i,j)+1,2):
                        h[i,j,y] += h[i-a,j-b,y-2]
    return h


def calculate(scan, repository=None):
    screen = read(scan)
    a,b = screen["selected"]
    check = native(repository).fw.Q_word if repository else None
    connected_rows = []
    for i in range(a+1):
        for j in range(min(i,b)+1):
            if i+j >= 2:
                rows = connected(i,j,b+1,check)
                connected_rows.append(dict(dotted=[i,j],lengths=rows))
    character = product_character(a,b)
    stable = [character[a,b,y] for y in range(a+b+1)]
    selected, = (r for r in screen["charges"] if r["dotted"] == [a,b])
    if selected["euler_characteristics"][2:] != [0,sum(stable)]:
        raise ArithmeticError("The stable cohomology differs from the registered character")
    return dict(scan_sha256=digest(scan),weight=[a,b],prime=1000003,
                connected=connected_rows,stable_positive_by_length=stable,
                stable_negative_by_length=[0]*len(stable))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scan",type=Path,required=True)
    p.add_argument("--native-replay",type=Path,metavar="REPOSITORY")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = p.parse_args()
    result = calculate(args.scan,args.native_replay)
    raw = (json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The stable trace proof differs")
    print(result["stable_positive_by_length"],flush=True)
