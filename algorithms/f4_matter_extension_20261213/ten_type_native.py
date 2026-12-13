"""Independent tuple exterior arithmetic for the complete ten-type checks.

This file reads the pinned native Lie bracket and metric. It does not import
the C++ scalar producer, its recurrences, or any generated scalar basis.
"""
import base64
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

from flint import fmpq_mat

from scalar_pilot_review import add, clean, mask_word, nullspace, wedge

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FIRST_LABELS=((0,0,0,0),(0,0,0,2),(0,1,0,0),(2,0,0,0),(0,0,2,0))
TYPES={(0,0,0,6):(37,2),(0,0,0,8):(2,1),(0,0,1,5):(44,1),
       (0,0,2,4):(39,3),(0,1,0,4):(118,1),(1,0,1,4):(100,3),
       (1,0,1,5):(16,1),(1,1,0,4):(51,2),(2,0,0,4):(113,3),(2,0,0,6):(5,1)}
OUTPUT=(1,0,0,6)


class Native:
    def __init__(self):
        raw=base64.b64decode((ROOT/"algorithms/f4_seventh_extension_20261212/native.b64").read_bytes())
        self.native_sha256=sha256(raw).hexdigest()
        assert self.native_sha256=="2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b"
        self.data=json.loads(gzip.decompress(raw))
        self.brackets=[[{} for _ in range(52)] for _ in range(52)]
        for i,j,values in self.data["brackets"]:
            self.brackets[i][j]=dict(values)
            self.brackets[j][i]={k:-value for k,value in values}
        self.metric={(i,j):int(value) for i,j,value in self.data["metric"]}
        self.inverse={(i,j):Fraction(value) for i,j,value in self.data["inverse"]}
        self.weights=[tuple(self.brackets[h][i].get(i,0) for h in range(4)) for i in range(52)]
        self.positive=[i for i in range(4,52) if self.weights[i]>(0,0,0,0)]
        by_weight={value:i for i,value in enumerate(self.weights) if i>=4}
        self.opposite={i:by_weight[tuple(-value for value in self.weights[i])] for i in range(4,52)}
        self.rho2=tuple(sum(self.weights[i][j] for i in self.positive) for j in range(4))
        self.coroots=[]
        for raising,lowering in zip(self.data["raising"],self.data["lowering"]):
            h=self.brackets[raising][lowering]
            denominator=sum(value*self.weights[raising][j] for j,value in h.items())
            self.coroots.append([Fraction(2*h.get(j,0),denominator) for j in range(4)])
        self.inverse_coroots=fmpq_mat([[str(value) for value in row] for row in self.coroots]).inv()
        self.theta=[(j,-int(sign)) for j,sign in self.data["longest_weyl"]]

    @cache
    def labels(self,word):
        raw=tuple(sum(self.weights[i][j] for i in word) for j in range(4))
        value=tuple(sum(x*y for x,y in zip(raw,root)) for root in self.coroots)
        assert all(x.denominator==1 for x in value)
        return tuple(map(int,value))

    @cache
    def casimir(self,value):
        raw=tuple(sum(Fraction(str(self.inverse_coroots[i,j]))*value[j] for j in range(4)) for i in range(4))
        output=sum(x*(raw[j]+self.rho2[j])*self.inverse.get((i,j),0)
                   for i,x in enumerate(raw) for j in range(4))
        assert output.denominator==1
        return int(output)

    def height(self,value):
        return self.casimir(value)-self.casimir(tuple(-x for x in value))

    @cache
    def action(self,root,word):
        out=Counter()
        for slot,a in enumerate(word):
            for b,value in self.brackets[root][a].items():
                changed,sign=wedge(word[:slot]+(b,)+word[slot+1:])
                if sign:
                    out[changed]+=sign*value
        return tuple((word,value) for word,value in out.items() if value)

    def act_word(self,root,polynomial):
        out={}
        for word,row in polynomial.items():
            for changed,value in self.action(root,word):
                add(out,changed,row,value)
        return clean(out)

    def act_pair(self,root,polynomial):
        out={}
        for (first,second),row in polynomial.items():
            for changed,value in self.action(root,first):
                add(out,(changed,second),row,value)
            for changed,value in self.action(root,second):
                add(out,(first,changed),row,value)
        return clean(out)

    @cache
    def adjoint_seeds(self,highest,output):
        difference=tuple(x-y for x,y in zip(output,highest))
        colours=tuple(i for i in range(52) if self.labels((i,))==difference)
        if not colours:
            return (),()
        equations={}
        for column,colour in enumerate(colours):
            for simple,root in enumerate(self.data["raising"]):
                value={(colour,):[1]}
                for _ in range(highest[simple]+1):
                    value=self.act_word(root,value)
                for (changed,),row in value.items():
                    equations.setdefault((simple,changed),[0]*len(colours))[column]+=row[0]
        result=nullspace(list(equations.values()),len(colours))
        if result:
            for column in range(len(result[0])):
                denominator=lcm(*(row[column].denominator for row in result))
                for row in result:
                    row[column]*=denominator
        return colours,tuple(tuple(row) for row in result)

    def outputs(self,highest):
        possible={tuple(x+y for x,y in zip(highest,self.labels((a,)))) for a in range(52)}
        return {value for value in possible if min(value)>=0 and
                self.adjoint_seeds(highest,value)[1] and
                len(self.adjoint_seeds(highest,value)[1][0])}

