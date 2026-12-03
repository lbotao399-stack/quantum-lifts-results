"""One exact verifier for every adapted finite complex, without a gauge branch."""
from fractions import Fraction
import argparse
import copy
import json
from pathlib import Path
import resource
import time

from flint import fmpq_mat, nmod_mat
from format import combine, decode, file_digest, frame_id, read, write


def require(condition, message):
    if not condition:
        raise ValueError(message)


def structure(p):
    require(p['schema_version']==1 and p['field']=='Q','incompatible coefficient field')
    require(bool(p['group']) and bool(p['conventions']),'native conventions absent')
    require(p['reconstruction'] is not None,'native reconstruction absent')
    spaces={x['id']:x for x in p['spaces']}
    require(len(spaces)==len(p['spaces']),'duplicate spaces')
    for s in p['spaces']:
        require(s['dimension']==len(s['basis'])==s['complete_dimension'],'incomplete ordered basis')
        require(s['complete_dimension']==p['character_dimensions'][s['id']],'independent native character mismatch')
        require(len(s['grade'])==len(p['grading_axes'])==len(p['differential_degree']),'incompatible grading')
        require(s['frame']==frame_id(p,s),'coordinate frame digest mismatch')
    maps={x['id']:x for x in p['maps']}
    require(len(maps)==len(p['maps']),'duplicate differential')
    for d in p['maps']:
        a,b=spaces[d['source']],spaces[d['target']]
        require(d['source_frame']==a['frame'] and d['target_frame']==b['frame'],'incompatible differential frames')
        require(d['source']!=d['target'],'differential grading not separated')
        require([y-x for x,y in zip(a['grade'],b['grade'])]==p['differential_degree'],'wrong differential degree')
        require(len(d['rows'])==a['dimension'],'incomplete differential row coverage')
        for row in d['rows']:
            decode(row,b['dimension'])
    for r in p['cycles']+p['duals']:
        s=spaces[r['space']]
        require(r['frame']==s['frame'],'incompatible cycle/dual frame')
        decode(r['coefficients'],s['dimension'])
    return spaces,maps


def rational_matrix(rows,ncols):
    matrix=fmpq_mat(len(rows),ncols)
    for i,row in enumerate(rows):
        for j,value in row.items():
            matrix[i,j]=str(value)
    return matrix


def minor(record):
    size=record['rank']
    require(len(record['matrix'])==size,'missing minor rows')
    require(all(len(row)==size for row in record['matrix']),'missing minor columns')
    require(len(record['columns'])==len(set(map(str,record['columns'])))==size,'duplicate or missing frame columns')
    require(len(record['row_recipes'])==size,'missing minor row recipes')
    prime=record['prime']
    require(prime>2 and all(prime%d for d in range(2,int(prime**0.5)+1)),'minor modulus is not prime')
    require(record['field'] in ('Q','Fp'),'incompatible minor field')
    if record['field']=='Q':
        values=[[Fraction(x) for x in row] for row in record['matrix']]
        modular=[[x.numerator*pow(x.denominator,-1,prime)%prime for x in row] for row in values]
    else:
        require(all(type(x) is int for row in record['matrix'] for x in row),'noninteger modular entry')
        modular=record['matrix']
    determinant=int(nmod_mat(modular,prime).det())
    require(determinant==int(record['determinant'])%prime!=0,'singular or incorrect rank minor')
    return size*size


def verify(p, verbose=True):
    start=time.monotonic()
    spaces,maps=structure(p)
    decoded={name:[decode(row,spaces[d['target']]['dimension']) for row in d['rows']]
             for name,d in maps.items()}
    minors={r['id']:r for r in p['minors']}
    require(len(minors)==len(p['minors']),'duplicate minor IDs')
    entries=0
    for r in p['minors']:
        entries+=minor(r)
        if verbose:print(json.dumps({'verified_minor':r['id'],'entries':r['rank']**2}),flush=True)

    quotients={q['space']:q for q in p['quotients']}
    require(len(quotients)==len(p['quotients']),'duplicate quotient space')
    coordinates={}
    for sid,q in quotients.items():
        require(len(q['ambient_basis'])==len(q['coordinates'])==q['ambient_dimension'],'incomplete finite-colour quotient')
        require(len(q['basis_indices'])==spaces[sid]['dimension'],'finite-colour basis mismatch')
        require(len(set(q['basis_indices']))==len(q['basis_indices']),'duplicate quotient basis index')
        c=[decode(row,spaces[sid]['dimension']) for row in q['coordinates']]
        require(all(c[j]=={i:Fraction(1)} for i,j in enumerate(q['basis_indices'])),'quotient lacks complete identity frame')
        coordinates[sid]=c

    proof_spaces=[]
    proofs={proof['space']:proof for proof in p['basis_proofs']}
    require(len(proofs)==len(p['basis_proofs']),'duplicate basis proof')
    for proof in p['basis_proofs']:
        sid=proof['space']; s=spaces[sid]
        proof_spaces.append(sid)
        require(proof['character_dimension']==s['dimension'],'character completeness mismatch')
        if proof['kind']=='evaluation_frame':
            require(minors[proof['minor']]['rank']==s['dimension'],'incomplete evaluation frame')
        elif proof['kind']=='partitioned_evaluation_frames':
            q=quotients[sid]
            all_indices=[i for block in proof['formal_blocks'] for i in block]
            require(sorted(all_indices)==list(range(q['ambient_dimension'])),'incomplete formal block coverage')
            require(sum(minors[name]['rank'] for name in proof['minors'])==s['dimension'],'incomplete finite minor coverage')
        elif proof['kind']=='literal_image_decomposition':
            outgoing,incoming,closed=[proof[k] for k in ('outgoing_rank','incoming_rank','closed_representatives')]
            require(outgoing+incoming+closed==s['dimension'],'literal image basis does not saturate character')
            if outgoing:require(minors[proof['outgoing_minor']]['rank']==outgoing,'outgoing independence missing')
            if incoming:require(minors[proof['incoming_minor']]['rank']==incoming,'incoming independence missing')
            if closed:require(minors[proof['augmented_minor']]['rank']==incoming+closed,'complete cohomology independence missing')
            require(all(x['kind']=='rational_projected_recipe' for x in s['basis'][:outgoing]),'outgoing recipe block')
            require(all(x['kind']=='literal_Q0_image' for x in s['basis'][outgoing:outgoing+incoming]),'incoming literal image block')
            require(all(x['kind']=='rational_projected_integer_product_row' for x in s['basis'][outgoing+incoming:]),'closed representative block')
            leaving=[d for d in p['maps'] if d['source']==sid]
            arriving=[d for d in p['maps'] if d['target']==sid]
            require(len(leaving)==int(bool(outgoing)) and len(arriving)<=1,'literal image complex adjacency')
            if leaving:
                d=leaving[0]
                offset=proofs[d['target']]['outgoing_rank']
                expected=[[[offset+i,1,1]] for i in range(outgoing)]+[[] for _ in range(incoming+closed)]
                require(d['rows']==expected,'literal map does not hit its declared incoming block')
            if incoming:
                require(len(arriving)==1,'incoming native recipes absent')
                previous=spaces[arriving[0]['source']]
                require(proofs[previous['id']]['outgoing_rank']==incoming,'incoming source recipe count')
                for native,image in zip(previous['basis'][:incoming],s['basis'][outgoing:outgoing+incoming]):
                    require(native['word']==image['word'] and native['spin']==image['source_spin'],
                            'incoming image is not the declared native source recipe')
            if closed:
                selected=minors[proof['augmented_minor']]['row_recipes']
                expected=list(range(incoming))+[incoming+x['row'] for x in s['basis'][outgoing+incoming:]]
                require(sorted(selected)==sorted(expected),'augmented minor does not certify the declared closed basis')
        else:
            raise ValueError('unsupported completeness proof')
    require(sorted(proof_spaces)==sorted(spaces),'every space needs one complete native basis proof')

    ambient={r['map']:r['rows'] for r in p['ambient_maps']}
    require(len(ambient)==len(p['ambient_maps']),'duplicate ambient differential')
    ambient_decoded={}
    intertwined=0
    for name,rows in ambient.items():
        d=maps[name];a,b=d['source'],d['target']
        require(len(rows)==quotients[a]['ambient_dimension'],'incomplete ambient differential coverage')
        values=[decode(row,quotients[b]['ambient_dimension']) for row in rows]
        ambient_decoded[name]=values
        for index,row in enumerate(values):
            left=combine(row,coordinates[b])
            right=combine(coordinates[a][index],decoded[name])
            require(left==right,'native finite-colour relation is not preserved')
            intertwined+=1

    composition_rows=0
    for first in p['maps']:
        for second in p['maps']:
            if first['target']!=second['source']:continue
            x,y=first['id'],second['id']
            # Exact quotient intertwining has already checked every ambient row.
            # Nilpotence on the complete ambient complex therefore proves it on
            # the complete finite quotient. This avoids a denser redundant product.
            if x in ambient_decoded and y in ambient_decoded:
                first_rows,second_rows=ambient_decoded[x],ambient_decoded[y]
            else:
                first_rows,second_rows=decoded[x],decoded[y]
            for row in first_rows:
                require(not combine(row,second_rows),'nonzero exact consecutive differential')
                composition_rows+=1

    ranks={}
    for d in p['maps']:
        rows=decoded[d['id']]
        if d['rank_method']=='distinct_unit_rows':
            nonzero=[row for row in rows if row]
            require(all(len(row)==1 and next(iter(row.values()))==1 for row in nonzero),'literal-image map has a nonunit entry')
            require(len({next(iter(row)) for row in nonzero})==len(nonzero),'dependent claimed unit rows')
            rank=len(nonzero)
        elif d['rank_method']=='rational_elimination':
            rank=rational_matrix(rows,spaces[d['target']]['dimension']).rank()
        else:raise ValueError('unsupported exact rank method')
        require(rank==d['rank'],'incorrect rational differential rank')
        ranks[d['id']]=rank
        if verbose:print(json.dumps({'verified_rational_rank':d['id'],'rank':rank}),flush=True)

    cycles={r['id']:r for r in p['cycles']}
    require(len(cycles)==len(p['cycles']),'duplicate cycles')
    for r in p['cycles']:
        vector=decode(r['coefficients'],spaces[r['space']]['dimension'])
        outgoing=[d for d in p['maps'] if d['source']==r['space']]
        if r['outgoing'] is not None:
            require(any(d['id']==r['outgoing'] for d in outgoing),'cycle outgoing map absent')
        for d in outgoing:require(not combine(vector,decoded[d['id']]),'cycle not exactly closed')
    pairings=0
    for r in p['duals']:
        functional=decode(r['coefficients'],spaces[r['space']]['dimension'])
        incoming=[d['id'] for d in p['maps'] if d['target']==r['space']]
        require(sorted(r['annihilates'])==sorted(incoming),'dual omits an incoming map')
        for name in incoming:
            for row in decoded[name]:
                require(sum(value*functional.get(j,0) for j,value in row.items())==0,'dual fails on a complete boundary row')
                pairings+=1
        for name,expected in r['pairings'].items():
            require(cycles[name]['space']==r['space'],'dual/cycle coordinate space mismatch')
            row=decode(cycles[name]['coefficients'],spaces[r['space']]['dimension'])
            require(sum(value*functional.get(j,0) for j,value in row.items())==Fraction(expected),'wrong exact dual pairing')
            pairings+=1
    return dict(passed=True,group=p['group'],complete_spaces=len(spaces),
                complete_native_basis_vectors=sum(s['dimension'] for s in spaces.values()),
                complete_native_map_rows=sum(len(d['rows']) for d in p['maps']),
                native_minor_entries_verified=entries,nonzero_minors=len(minors),
                exact_quotient_intertwining_rows=intertwined,
                exact_nilpotence_rows=composition_rows,rational_ranks=ranks,
                full_dual_pairings_checked=pairings,cycles_checked=len(cycles),
                seconds=time.monotonic()-start,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def mutation_tests(p):
    cases=[]
    def reject(label,change):
        altered=copy.deepcopy(p)
        change(altered)
        try:structure(altered)
        except (ValueError,AssertionError,KeyError,IndexError):cases.append(label)
        else:raise AssertionError('accepted invalid package: '+label)
    reject('coefficient field',lambda x:x.update(field='Fp'))
    reject('coordinate frame',lambda x:x['maps'][0].update(source_frame='wrong'))
    reject('grading',lambda x:x['spaces'][0]['grade'].__setitem__(0,999))
    reject('missing source row',lambda x:x['maps'][0]['rows'].pop())
    reject('missing basis row',lambda x:x['spaces'][0]['basis'].pop())
    reject('out-of-frame target entry',lambda x:x['maps'][0]['rows'][0].append([10**9,1,1]))
    reject('different native convention',lambda x:x['conventions'].update(differential='rescaled'))
    reject('dual in different frame',lambda x:x['duals'][0].update(frame='wrong'))
    reject('native recipe dictionary',lambda x:x.update(word_dictionary={'forged':True}))
    reject('native source fingerprint',lambda x:x['inputs'][0].update(sha256='0'*64))
    return cases


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',type=Path)
    parser.add_argument('--receipt',type=Path,required=True)
    parser.add_argument('--mutation-tests',action='store_true')
    args=parser.parse_args()
    p=read(args.certificate)
    result=verify(p)
    result['certificate_sha256']=file_digest(args.certificate)
    result['verifier_sha256']=file_digest(__file__)
    if args.mutation_tests:result['rejected_corruptions']=mutation_tests(p)
    write(args.receipt,result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
