"""Substitute the saved trace polynomials into the independent classical and Fierz implementations."""
import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"charge_fibre_discovery_20261205"))
from cochains import as_word
from pipeline import frame
from review import classical


def read_terms(path):
    text=gzip.decompress(path.read_bytes()).decode().strip()
    decoder=json.JSONDecoder()
    if not text.startswith("[") or not text.endswith("]"):
        raise ValueError("Expected a polynomial array")
    i=1
    while i<len(text)-1:
        (word,value),i=decoder.raw_decode(text,i)
        yield as_word(word),Fraction(value)
        if text[i]=="]":
            if i!=len(text)-1:
                raise ValueError("Unparsed polynomial coefficients")
            break
        if text[i]!=",":
            raise ValueError("Invalid coefficient delimiter")
        i+=1


def polynomial_image(path,colours,grade,operation):
    from su_trace_adapter_v1 import canonical_multi
    from q1d_exact import Q1d_multi
    result=defaultdict(Fraction)
    inputs=contributions=0
    earlier=None
    max_slots={r:0 for r in range(2,min(grade[2:])+1)}
    for word,coeff in read_terms(path):
        if not coeff or (earlier is not None and word<=earlier) or canonical_multi(word)!=(1,word):
            raise ValueError("Repeated, unsorted or unoriented native trace word")
        earlier=word
        letters=[letter for tr in word for letter in tr]
        degrees=sorted((len(t) for a,b,t in letters),reverse=True)
        mu=[sum(l[0] for l in letters),sum(l[1] for l in letters),
            *(sum(i in l[2] for l in letters) for i in range(3))]
        if mu!=grade or len(letters)!=sum(grade)-1:
            raise ValueError("Wrong native charges or length")
        for r in max_slots:
            if r+1<=len(letters):
                max_slots[r]=max(max_slots[r],sum(degrees[:r+1]))
        images=classical(word) if operation==0 else Q1d_multi(word,colours,"SU")
        for target,v in images.items():
            s,t=canonical_multi(target)
            if s:
                result[t]+=s*coeff*v
                contributions+=1
        inputs+=1
    if any(v>=3*r for r,v in max_slots.items()):
        raise ValueError("A higher native fan has enough flavour slots")
    return {w:c for w,c in result.items() if c},inputs,contributions,max_slots


def check(directory,colours,weight,r):
    cutoff=min(weight[2:])
    if not (0<=r<=cutoff+1):
        raise ValueError("Equation outside the native interval")
    def grade(s):
        return [weight[0]+s,weight[1]+s,*(m-s for m in weight[2:])]
    action={}
    receipt={"colours":colours,"weight":weight,"order":r,"maximum_order":cutoff}
    for operation in (0,1):
        s=r-operation
        if not 0<=s<=cutoff:
            action[operation]={}
            continue
        path=directory/f"O{s}.json.gz"
        image,count,products,fan=polynomial_image(path,colours,grade(s),operation)
        action[operation]=image
        receipt[f"Q{operation}"]={"source_terms":count,"literal_contributions":products,
            "collected_terms":len(image),"higher_fan_maximum_flavour_slots":fan,
            "polynomial_sha256":sha256(gzip.decompress(path.read_bytes())).hexdigest()}
    if len(action[0])!=len(action[1]) or any(action[1].get(w)!=-v for w,v in action[0].items()):
        raise ArithmeticError("The full native correction equation has a nonzero coefficient")
    receipt["cancelled_trace_coordinates"]=len(action[0])
    return receipt


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--colours",type=int,required=True)
    parser.add_argument("--weight",type=int,nargs=5,required=True)
    parser.add_argument("--directory",type=Path,required=True)
    parser.add_argument("--order",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    frame(args.repository)
    result=check(args.directory,args.colours,args.weight,args.order)
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(args.order,result["cancelled_trace_coordinates"],flush=True)
