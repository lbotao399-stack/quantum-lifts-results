#!/usr/bin/env python3
"""Continue the same registered omega task with reusable integer-word CRT.

The saved native bases, point seeds, finite frames, trace normalization and
whole-row CRT bounds are unchanged.  The new implementation computes each
bounded native word once over the integers and actually checks its row sum
at every CRT prime.  The separate verifier retains independent modular
reconstruction at every prime.
"""
import argparse
from fractions import Fraction
from pathlib import Path
import traceback
from construct_omega import Run,load,decode,output,native,algebra,ROOT,RANK,PRIME
from integer_word_zero import certify_zero,normalized_frame


class IntegerWordRun(Run):
    certify_zero=staticmethod(certify_zero)

    def relations(self,rows,table,frame,length,label):
        frame=normalized_frame(frame)
        basis=frame['minor_rows']
        if len(rows)==len(basis):return [],[],{'passed':True,'relation_dimension':0,'formal_dimension':len(rows),
            'integer_absolute_bound':0,'crt_modulus':1,'checks':[],'denominators':[],'independent_free_rows':[]}
        residues,free=algebra.relation_residues(table,basis,PRIME)
        accumulated,modulus=residues,PRIME;primes=[PRIME];failures=[]
        for prime in algebra.primes():
            if prime!=PRIME:
                lib=native.library(self.work,2*RANK,prime)
                table=native.evaluate(rows,frame['degree'],frame['alphabet'],frame['samples'],RANK,prime,lib)
                new,_=algebra.relation_residues(table,basis,prime,free)
                accumulated,modulus=algebra.crt_extend(accumulated,modulus,new,prime);primes.append(prime)
            try:coefficients=algebra.reconstruct_rows(accumulated,modulus)
            except ValueError as e:failures.append({'modulus':modulus,'reason':str(e)});continue
            polynomials=[native.combine(rows,row) for row in coefficients]
            proof=certify_zero(polynomials,RANK,length,frame['degree'],frame,self.work,label=label)
            if not proof['passed']:failures.append(proof);continue
            assert all(coefficients[i].get(free[j],0)==int(i==j) for i in range(len(free)) for j in range(len(free)))
            proof.update(reconstruction_primes=primes,failed_reconstructions=failures,formal_dimension=len(rows),
                         relation_dimension=len(free),independent_free_rows=free)
            return coefficients,polynomials,proof
        raise AssertionError('unreachable')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workdir',type=Path,required=True)
    p.add_argument('--formal-workdir',type=Path);p.add_argument('--frames-only',action='store_true');a=p.parse_args()
    run=IntegerWordRun(a.workdir)
    paths=[Path(__file__),Path(__file__).with_name('integer_word_zero.py'),Path(__file__).with_name('integer_word_frame.cpp'),Path(__file__).with_name('finish_omega.py')]
    pins=[{'path':str(x.resolve().relative_to(ROOT)),'sha256':native.sha256(x),'bytes':x.stat().st_size} for x in paths]
    output(a.workdir/'integer_continuation_inputs.json',{'source_pins':pins,'same_mathematical_frames_and_native_normalization':True,
        'independent_verification':'Original modular native reconstruction at every CRT prime remains required.',
        'formal_workdir':str(a.formal_workdir.resolve()) if a.formal_workdir else None})
    try:
        if a.frames_only:
            assert a.formal_workdir
            inputs={str(i):{'path':str((a.formal_workdir/f'formal_length{i}.json.gz').resolve()),
                    'sha256':native.sha256(a.formal_workdir/f'formal_length{i}.json.gz')} for i in (10,11,12)}
            output(a.workdir/'frame_source_inputs_integer_continuation.json',{'fresh_formal_basis_inputs':inputs})
            formal={i:decode(load(a.formal_workdir/f'formal_length{i}.json.gz')['basis']) for i in (10,11,12)}
            run.frames(formal)
            assert all(native.sha256(Path(v['path']))==v['sha256'] for v in inputs.values())
            run.log('all_native_frames_and_rational_identities_complete',input_hashes_unchanged=True)
        else:
            from finish_omega import finish
            result=finish(run)
            result['source_only_inputs']+=pins
            result['exact_word_backend_not_resource_benchmark']=True
            output(run.work/'receipt.json',result)
    except BaseException as e:
        run.log('failure',error=repr(e),traceback=traceback.format_exc());raise

if __name__=='__main__':main()
