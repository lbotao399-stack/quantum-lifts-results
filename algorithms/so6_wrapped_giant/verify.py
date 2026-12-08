"""Reproduce the locally frozen oscillator prediction and the independent native Wick test."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from bulk import prediction
from native import calculate


def verify(production, data):
    frozen = (data/"prediction.json").read_bytes()
    if sha256(frozen).hexdigest()!="fd28fc47db1a42dbbd56934aa453aca8d5095e18abe76f21cdbeda5d0bf6c52c":
        raise ArithmeticError("The held-out prediction has changed")
    bulk = json.loads(frozen)
    if json.loads(json.dumps(prediction()))!=bulk:
        raise ArithmeticError("The oscillator does not reproduce its registered result")
    native = json.loads(json.dumps(calculate(production)))
    if native!=json.loads((data/"native.json").read_bytes()):
        raise ArithmeticError("The independent noncommuting colour calculation differs")
    if (bulk["trace_powers"]!=native["trace_powers"] or bulk["gram"]!=native["gram"]
            or native["relations"]!=[bulk["integer_relation"]]
            or (native["rank"],native["cartan"]["scalar_rank"],native["cartan"]["descendant_rank"])
               !=(bulk["dimension"],)*3 or native["cartan"]["multiplier"]!=bulk["descendant_cartan_multiplier"]):
        raise ArithmeticError("A held-out operator pairing, colour relation or descendant failed")
    return dict(symmetric_pairings=sum(range(1,len(native["gram"])+1)),colour_monomials=native["distinct_monomials"],
                complete_scalar_dimension=native["rank"],protected_descendant_rank=native["cartan"]["descendant_rank"],
                descendant_multiplier=native["cartan"]["multiplier"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--production",type=Path,required=True)
    args=p.parse_args()
    print(json.dumps(verify(args.production.resolve(),Path(__file__).resolve().parent),sort_keys=True))
