"""Compare recursive solution spaces with the complete three- and four-colour native page charts."""
import argparse
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat

from correction_system import CorrectionSystem,columns,join,packed,pivots,run,sub,unpacked


def review(path):
    with ZipFile(path) as archive:
        names=set(archive.namelist())
        stored=json.loads(archive.read("result.json"))
        dimensions={(x["grade"],x["grade"]+x["length"]):x["finite"] for x in stored["cochains"]}
        def dim(g,n):
            return dimensions.get((g,n),0)
        actions={}
        for name in sorted(names):
            if name.startswith("Q") and name.endswith(".json.gz"):
                s,g,length=map(int,name[1:-8].split("-"))
                data=json.loads(gzip.decompress(archive.read(name)))["body"]["data"]
                actions[g+s,g,length+g]=unpacked(data["finite"])
    def problem(n,begin,end):
        grades=range(begin,end)
        blocks={(i-begin,j-begin):actions[i,j,n] for i in grades for j in range(begin,i+1)
                if dim(i,n+1) and dim(j,n)}
        return CorrectionSystem([dim(g,n) for g in grades],[dim(g,n+1) for g in grades],blocks)
    charts={}
    def solve(n,begin,end):
        key=n,begin,end
        if key not in charts:
            system=problem(n,begin,end)
            rhs=[fmpq_mat(t,1) for t in system.targets]
            stages,_,h,ok=system.solve(rhs)
            if not ok or any(row.rank() for row in system.substitute(h)) or h.rank()!=h.ncols():
                raise ArithmeticError("A complete homogeneous chart fails original substitution")
            vector=fmpq_mat([[j+1] for j in range(sum(system.sources))]) if sum(system.sources) else fmpq_mat(0,1)
            source=system.substitute(vector)
            _,particular,h2,ok=system.solve(source)
            if not ok or system.substitute(particular)!=source or join(h,vector-particular).rank()!=h.ncols() or h!=h2:
                raise ArithmeticError("A full-support affine solution family disagrees")
            charts[key]=stages,h
        return charts[key]
    grades=len(stored["grades"])
    packets=0
    rejected_inputs=set()
    for n in sorted({n for g,n in dimensions}):
        physical=next(((g,mu) for g,mu in enumerate(stored["grades"])
                       if 0<=n+1-g<=sum(mu) and dim(g,n+1)),None)
        if physical is None:
            continue
        g,mu=physical
        original=problem(n,0,grades)
        size=sum(original.sources)
        vector=fmpq_mat([[i+1] for i in range(size)]) if size else fmpq_mat(0,1)
        rhs=original.substitute(vector)
        packet={"target_weight":mu,"target_length":n+1-g,
                "finite_dimensions":list(zip(original.sources,original.targets,strict=True)),
                "actions":[{"output_grade":i,"input_grade":j,"matrix":packed(block)}
                           for (i,j),block in original.blocks.items()],
                "rhs":[packed(v) for v in rhs]}
        answer=run(packet)
        if not answer["consistent"] or original.substitute(unpacked(answer["particular"]))!=rhs:
            raise ArithmeticError("The complete public packet did not reproduce the native rows")
        packets+=1
        bad={"shortened interval":{**packet,"finite_dimensions":packet["finite_dimensions"][:-1]}}
        if packet["actions"]:
            supplied=packet["actions"]
            bad["missing action"]={**packet,"actions":supplied[:-1]}
            bad["duplicate action"]={**packet,"actions":supplied+[supplied[0]]}
        for label,invalid in bad.items():
            try:
                run(invalid)
            except ValueError:
                rejected_inputs.add(label)
            else:
                raise ArithmeticError("Accepted an invalid original packet: "+label)
    page_counts=[]
    entries=0
    for page in stored["pages"]:
        r=page["page"]
        total=0
        for row in page["spaces"]:
            n,g=row["degree"],row["grade"]
            _,h=solve(n,g,min(grades,g+r))
            leading=sub(h,range(dim(g,n)),range(h.ncols()))
            parents,_=solve(n-1,max(0,g-r+1),g+1)
            boundary=parents[-1]["projected_rank"]
            if (leading.rank(),boundary)!=(row["cycles"],row["boundaries"]):
                raise ArithmeticError("A native leading cycle or boundary dimension changed")
            old=unpacked(row["coupled_homogeneous"])
            if h.ncols()!=old.ncols() or join(old,h).rank()!=h.ncols():
                raise ArithmeticError("The two constructions recover different correction spaces")
            reps=join(unpacked(row["boundary_basis"]),unpacked(row["class_representatives"]))
            if join(reps,columns(leading,pivots(leading))).rank()!=leading.rank():
                raise ArithmeticError("An original leading class is lost")
            entries+=1
            total+=leading.rank()-boundary
        page_counts.append(total)
    return {"group":stored["group"],"native_degrees":stored["grades"],"page_dimensions":page_counts,
            "verified_page_spaces":entries,"distinct_prefixes":len(charts),
            "full_support_affine_substitutions":len(charts),"complete_public_packets":packets,
            "rejected_altered_native_inputs":sorted(rejected_inputs)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,nargs="+",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=[review(path) for path in args.archive]
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(result)
