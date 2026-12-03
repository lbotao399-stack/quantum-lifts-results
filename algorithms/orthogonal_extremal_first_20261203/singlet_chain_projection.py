"""Concrete finite singlet projection of the entire native SO11 chain.

The Casimir factors are generated from all permitted partitions.  Letter
actions reuse the existing full_extremal.word_action, including divided
Taylor-jet coefficients.  Only diagonal actions are added from literal
charge counts.  The output may be a finite operator DAG; no large chain
expansion is required and no physical normalization changes.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json
import sys
import time


def partitions(total,slots,maximum=None):
    if slots==0:
        if total==0:yield ()
        return
    maximum=total if maximum is None else min(total,maximum)
    for head in range(maximum,-1,-1):
        for tail in partitions(total-head,slots-1,head):yield(head,)+tail


def spectral_inventory():
    output={}
    for kind,size,degrees in [('flavour',3,(0,3,6,9)),('dotted',2,(6,8,10,12))]:
        rows=[]
        for degree in degrees:
            for shape in partitions(degree,size):
                value=size*sum(n*(n+size-1-2*i)for i,n in enumerate(shape))-degree*degree
                assert value>=0
                rows.append({'degree':degree,'partition':shape,'casimir_eigenvalue':value})
        positive=sorted({row['casimir_eigenvalue']for row in rows if row['casimir_eigenvalue']})
        for row in rows:
            value=Fraction(1)
            for eigenvalue in positive:value*=1-Fraction(row['casimir_eigenvalue'],eigenvalue)
            assert value==int(row['casimir_eigenvalue']==0)
            row['projector_eigenvalue']=str(value)
        output[kind]={'all_partitions':rows,'nonzero_eigenvalues':positive,
                      'factor_recipe':[['identity_minus_casimir_divided_by',n]for n in positive]}
    return output


def generator(expr,kind,row,column):
    from full_extremal import action
    if row!=column:
        if kind=='flavour':return action(expr,row,column)
        assert kind=='dotted' and {row,column}=={0,1}
        return action(expr,'spin',1 if(row,column)==(0,1)else-1)
    result={}
    for word,c in expr.items():
        degree=sum((int(row in theta)if kind=='flavour'else(a,b)[row])
                   for trace in word for a,b,theta in trace)
        if degree:result[word]=c*degree
    return result


def casimir(expr,kind):
    size=3 if kind=='flavour' else 2
    result=Counter()
    for row in range(size):
        for column in range(size):
            for word,c in generator(generator(expr,kind,column,row),kind,row,column).items():
                result[word]+=size*c
    for word,c in expr.items():
        degree=sum((len(theta)if kind=='flavour'else a+b)for trace in word for a,b,theta in trace)
        result[word]-=degree*degree*c
    return {word:c for word,c in result.items()if c}


def project(expr,inventory=None,kinds=('flavour','dotted')):
    inventory=spectral_inventory()if inventory is None else inventory
    result={word:Fraction(c)for word,c in expr.items()if c}
    for kind in kinds:
        for eigenvalue in inventory[kind]['nonzero_eigenvalues']:
            transformed=casimir(result,kind)
            following=Counter(result)
            for word,c in transformed.items():following[word]-=c/eigenvalue
            result={word:c for word,c in following.items()if c}
    return result


def run(drivers,out):
    started=time.monotonic()
    sys.path.insert(0,str(Path(drivers).resolve()))
    import mixed_incoming as traces
    import full_extremal
    from orthogonal_glueball_first_pair import PHI,GHOSTS
    from rank_four_lowered_replay import Q1d_multi
    inventory=spectral_inventory()
    sign,target=traces.so_canon((GHOSTS,)*6)
    assert sign==1
    assert project({target:1},inventory)=={target:1}
    assert not casimir({target:1},'flavour') and not casimir({target:1},'dotted')

    def quantum(expr):
        result=Counter()
        for word,c in expr.items():
            for raw,n in Q1d_multi(word,11,'SO_odd').items():
                sign,canonical=traces.so_canon(raw)
                if sign:result[canonical]+=c*n*sign
        return {word:c for word,c in result.items()if c}

    controls=[]
    for a,b in ((0,1),(0,2),(1,2)):
        for k in range(3):
            sign,word=traces.so_canon((((0,0,(a,b)),PHI[k]),))
            assert sign
            initial={word:Fraction(sign)}
            projected=project(initial,inventory)
            assert project(projected,inventory)==projected
            for i,j in ((0,1),(1,2)):
                assert not generator(projected,'flavour',i,j)
                assert not generator(projected,'flavour',j,i)
            assert traces.q(projected)==project(traces.q(initial),inventory)
            assert quantum(projected)==project(quantum(initial),inventory)
            for i,j in ((0,1),(0,2),(1,2)):
                lhs=Counter(generator(generator(initial,'flavour',j,i),'flavour',i,j))
                lhs.subtract(generator(generator(initial,'flavour',i,j),'flavour',j,i))
                rhs=Counter(generator(initial,'flavour',i,i));rhs.subtract(generator(initial,'flavour',j,j))
                assert {w:c for w,c in lhs.items()if c}=={w:c for w,c in rhs.items()if c}
            controls.append({'input_word':word,'projected_expression':[[w,str(c)]for w,c in sorted(projected.items())],
                             'Q0_intertwining':True,'Q1_intertwining':True,'idempotent':True})
    sign,spin_word=traces.so_canon(((GHOSTS[0],PHI[0]),(GHOSTS[0],PHI[1])))
    assert sign
    spin={spin_word:Fraction(sign)}
    assert casimir(spin,'dotted')=={w:8*c for w,c in spin.items()}
    assert not project(spin,inventory,kinds=('dotted',))
    lhs=Counter(generator(generator(spin,'dotted',1,0),'dotted',0,1))
    lhs.subtract(generator(generator(spin,'dotted',0,1),'dotted',1,0))
    rhs=Counter(generator(spin,'dotted',0,0));rhs.subtract(generator(spin,'dotted',1,1))
    assert {w:c for w,c in lhs.items()if c}=={w:c for w,c in rhs.items()if c}

    module_path=Path(full_extremal.__file__).resolve()
    result={'passed':True,'kind':'Explicit finite whole-chain singlet projector',
            'complete_partition_inventory':inventory,
            'generator_implementation':{'module':'full_extremal.word_action','sha256':sha256(module_path.read_bytes()).hexdigest(),
                                        'diagonal_flavour':'Count occurrences of the selected theta index.',
                                        'diagonal_dotted':'Count the selected dotted Taylor degree.'},
            'operator_definition':{'flavour':'3*sum_i,j E_ij E_ji - (sum_i E_ii)^2',
                                   'dotted':'2*sum_a,b E_ab E_ba - (sum_a E_aa)^2'},
            'chain_operator_DAG':[{'coefficient_order':k,'native_charges':[3+k,3+k,3-k,3-k,3-k],
                                   'length':14-k,'flavour_degree':9-3*k,'dotted_degree':6+2*k,
                                   'input':'Generated unprojected O'+str(k),
                                   'output':'Apply every flavour factor, then every dotted factor, using the generated spectral inventory.'}for k in range(4)],
            'target_fixed':True,'target_word':target,
            'native_small_module_controls':controls,'dotted_nonsinglet_annihilated':True,
            'commutation_reason':'Both Casimirs use only the traceless flavour/dotted Lie algebra action. The native Q is equivariant for these actions; therefore the same finite polynomial commutes with every Q_k on all four chain spaces.',
            'representation_change':'The concrete output chain is the singlet projection of the generated canonical-word chain. Equality to the unprojected leading cohomology class is not asserted.',
            'preserved':'The singlet derivative R, defining trace, Q kernels and target coefficient8640 are unchanged; this is no physical rescaling.',
            'source_script_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'wall_seconds':time.monotonic()-started}
    Path(out).write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drivers',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();result=run(args.drivers,args.out)
    print('Partition-complete finite projector and native controls passed.',flush=True)
