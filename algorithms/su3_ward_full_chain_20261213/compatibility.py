"""Authenticate the inherited degree-12 first Ward identity against degree 9.
No new solve is needed: the complete lower-degree coefficient restriction
is exactly identical, including all absent/zero keys.
"""
import json
from pathlib import Path
from hashlib import sha256
from fractions import Fraction

ROOT=Path(__file__).resolve().parents[1]/"su_full_jet_census_20261206/data"
def digest(p):return sha256(p.read_bytes()).hexdigest()
def key(row):
    return (row[0],*((a,b,tuple(s)) for a,b,s in row[1:-1]))
def degree(k):
    return sum(a+b+len(s) for a,b,s in k[1:])
def table(packet):
    out={key(x):Fraction(x[-1]) for x in packet["coefficients"]}
    assert len(out)==len(packet["coefficients"])
    assert all(out.values())
    return out

if __name__=="__main__":
    nine=ROOT/"reverse-ward-nine.json"
    twelve=ROOT/"ward-separation-degree12.json"
    review=ROOT/"ward-separation-degree12-review.json"
    a,b,c=[json.loads(x.read_bytes()) for x in (nine,twelve,review)]
    x,y=table(a),table(b)
    assert all(a["input_sha256"][k]==b["input_sha256"][k] for k in a["input_sha256"])
    assert c["input_sha256"]==b["input_sha256"]
    assert c["packet_sha256"]==digest(twelve)
    assert c["coefficient_sha256"]==sha256(json.dumps(b["coefficients"],separators=(",",":")).encode()).hexdigest()
    assert (a["degree"],b["degree"],b["equations"],c["equations"])==(9,12,1418446,2349916)
    assert (a["spin"],a["flavour"])==(b["spin"],b["flavour"])==(c["spin"],c["flavour"])==(0,1)
    assert x=={k:v for k,v in y.items() if degree(k)<=9}
    result={"old":len(x),"new":len(y),"restriction_discrepancies":0,
      "additional_nonzero_coefficients":{i:sum(degree(k)==i for k in y) for i in (10,11,12)},
      "sha256":{p.name:digest(p) for p in (nine,twelve,review)}}
    assert result["additional_nonzero_coefficients"]=={10:1486,11:2054,12:2757}
    print(json.dumps(result,indent=2))
