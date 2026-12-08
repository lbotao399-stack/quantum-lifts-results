"""Solve every native correction equation of a supplied finite filtered block over the rationals."""
import argparse
import json
from pathlib import Path
import sys

from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"charge_fibre_discovery_20261205"))
from cochains import pivots
from filtered import columns,dual,join,kernel,packed,sub,unpacked
from pipeline import grade_chain


def vertical(top,bottom):
    return join(top.transpose(),bottom.transpose()).transpose()


def is_zero(matrix):
    return matrix==fmpq_mat(matrix.nrows(),matrix.ncols())


def native_matrix(data):
    shape=data["shape"]
    if len(shape)!=2 or any(type(n) is not int or n<0 for n in shape):
        raise ValueError("Invalid native matrix dimensions")
    seen=set()
    for i,j,value in data["entries"]:
        if not (type(i) is int and type(j) is int and 0<=i<shape[0] and 0<=j<shape[1]) or (i,j) in seen:
            raise ValueError("Duplicate or out-of-range matrix entry")
        seen.add((i,j))
    return unpacked(data)


def native_interval(weight,length):
    if len(weight)!=5 or any(type(n) is not int or n<0 for n in weight):
        raise ValueError("Supply five nonnegative native degrees")
    if type(length) is not int or not 0<=length<=sum(weight):
        raise ValueError("Invalid native target length")
    degrees=grade_chain(weight)
    target=degrees.index(list(weight))
    return [{"weight":mu,"source_length":length+target-j-1,"target_length":length+target-j}
            for j,mu in enumerate(degrees)]


class CorrectionSystem:
    def __init__(self,source_dimensions,target_dimensions,blocks):
        self.sources=list(source_dimensions)
        self.targets=list(target_dimensions)
        self.blocks=blocks
        if (len(self.sources)!=len(self.targets) or not self.sources or
                any(type(n) is not int or n<0 for n in self.sources+self.targets)):
            raise ValueError("Inconsistent grade inventories")
        expected={(i,j) for i in range(len(self.sources)) for j in range(i+1)
                  if self.sources[j] and self.targets[i]}
        if set(blocks)!=expected:
            raise ValueError("Each nonempty native block, including zero actions, must be supplied")
        if any((b.nrows(),b.ncols())!=(self.targets[i],self.sources[j]) for (i,j),b in blocks.items()):
            raise ValueError("A native block disagrees with its source or target")

    def block(self,i,j):
        if (i,j) in self.blocks:
            return self.blocks[i,j]
        return fmpq_mat(self.targets[i],self.sources[j])

    def solve(self,rhs):
        if len(rhs)!=len(self.sources) or any((v.nrows(),v.ncols())!=(n,1)
                                              for v,n in zip(rhs,self.targets)):
            raise ValueError("The right-hand side differs from the complete grade inventory")
        particular=fmpq_mat(0,1)
        homogeneous=fmpq_mat(0,0)
        records=[]
        for i,dimension in enumerate(self.targets):
            # Substitute the previously constructed affine chart into every lower action.
            block_free=fmpq_mat(dimension,homogeneous.ncols())
            residual=rhs[i]
            offset=0
            for j,width in enumerate(self.sources[:i]):
                action=self.block(i,j)
                rows=range(offset,offset+width)
                residual=residual-action*sub(particular,rows,[0])
                block_free=block_free+action*sub(homogeneous,rows,range(homogeneous.ncols()))
                offset+=width
            restricted=join(block_free,self.block(i,i))
            pivot=pivots(restricted)
            image=columns(restricted,pivot)
            inverse=dual(image)
            coefficients=inverse*residual
            test=residual-image*coefficients
            if not is_zero(test):
                row=next(k for k in range(dimension) if test[k,0])
                separator=fmpq_mat(1,dimension)
                separator[0,row]=1
                separator=separator-sub(image,[row],range(image.ncols()))*inverse
                if not is_zero(separator*restricted) or not (separator*residual)[0,0]:
                    raise ArithmeticError("The projected obstruction fails direct substitution")
                records.append({"grade":i,"projected_rank":len(pivot),
                                "previous_freedom":homogeneous.ncols(),
                                "affine_evaluation":str((separator*residual)[0,0]),
                                "separator":packed(separator)})
                return records,particular,homogeneous,False
            chosen=fmpq_mat(restricted.ncols(),1)
            for k,j in enumerate(pivot):
                chosen[j,0]=coefficients[k,0]
            free=kernel(restricted)
            old=range(homogeneous.ncols())
            new=range(homogeneous.ncols(),restricted.ncols())
            particular=vertical(particular+homogeneous*sub(chosen,old,[0]),sub(chosen,new,[0]))
            homogeneous=vertical(homogeneous*sub(free,old,range(free.ncols())),
                                 sub(free,new,range(free.ncols())))
            records.append({"grade":i,"coefficient_count":particular.nrows(),
                            "new_equations":dimension,"projected_rank":len(pivot),
                            "free":homogeneous.ncols()})
        return records,particular,homogeneous,True

    def substitute(self,vector):
        if vector.nrows()!=sum(self.sources):
            raise ValueError("Wrong number of original coefficients")
        rows=[]
        for i,height in enumerate(self.targets):
            result=fmpq_mat(height,vector.ncols())
            offset=0
            for j,width in enumerate(self.sources[:i+1]):
                result=result+self.block(i,j)*sub(vector,range(offset,offset+width),range(vector.ncols()))
                offset+=width
            rows.append(result)
        return rows


def run(packet):
    interval=native_interval(packet["target_weight"],packet["target_length"])
    spaces=packet["finite_dimensions"]
    if len(spaces)!=len(interval):
        raise ValueError("The packet truncates the charge interval")
    for pair,grade in zip(spaces,interval,strict=True):
        if len(pair)!=2 or any(type(n) is not int or n<0 for n in pair):
            raise ValueError("Invalid finite cochain dimension")
        for dimension,length in zip(pair,(grade["source_length"],grade["target_length"])):
            if dimension and (not 0<=length<=sum(grade["weight"]) or
                              (length==0 and any(grade["weight"]))):
                raise ValueError("A nonempty cochain space violates the native length bound")
    blocks={}
    for row in packet["actions"]:
        key=(row["output_grade"],row["input_grade"])
        if key in blocks:
            raise ValueError("Duplicate native action")
        blocks[key]=native_matrix(row["matrix"])
    system=CorrectionSystem([s for s,t in spaces],[t for s,t in spaces],blocks)
    rhs=[native_matrix(r) for r in packet["rhs"]]
    stages,p,h,complete=system.solve(rhs)
    if complete:
        if system.substitute(p)!=rhs or any(not is_zero(r) for r in system.substitute(h)):
            raise ArithmeticError("A returned chart fails on an original action")
    return {"native_interval":interval,"consistent":complete,"stages":stages,
            "particular":packed(p),"homogeneous":packed(h)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    result=run(json.loads(args.input.read_bytes()))
    args.output.write_text(json.dumps(result,separators=(",",":"))+"\n")
