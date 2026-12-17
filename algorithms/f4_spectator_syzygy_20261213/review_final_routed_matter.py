"""Independently check a complete native row receipt without a dense allocation."""
import argparse,json,subprocess,tempfile
from fractions import Fraction as F
from pathlib import Path
import review_actual_type_matter as review
import sys
sys.set_int_max_str_digits(0)

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    files=list(a.root.rglob('type-matter-receipt.json'));assert len(files)==1
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'rank'
        subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('sparse_native_rank.cpp')),'-o',str(exe)],check=True)
        rank_receipts=[]
        class Sparse:
            def __init__(self,n,m,p):
                self.n=n;self.m=m;self.p=p;self.rows=[{} for _ in range(n)]
            def __setitem__(self,k,x):
                i,j=k;x=int(x)%self.p
                if x:self.rows[i][j]=x
                else:self.rows[i].pop(j,None)
            def rank(self):
                inp=[f'{self.n} {self.m} {self.p}']
                for row in self.rows:
                    inp.append(str(len(row))+' '+ ' '.join(f'{j} {v}' for j,v in row.items()))
                z=subprocess.run([str(exe)],input='\n'.join(inp)+'\n',text=True,capture_output=True,check=True)
                r,ops=map(int,z.stdout.split())
                rank_receipts.append(dict(rows=self.n,columns=self.m,prime=self.p,rank=r,eliminations=ops))
                return r
        review.nmod_mat=Sparse
        result=review.check(files[0])
    expected={(1,0,1,4):{2},(2,0,0,4):{0,1,2},(0,1,0,4):{0},(0,0,0,6):{0,1}}
    assert result['ghost_column'] in expected[tuple(result['terminal'])]
    rec=json.loads(files[0].read_text())
    out={'scope':'complete literal single ghost-column matter system only','record':result,
         'direct_full_sparse_modular_checks':rank_receipts,'score_credit':0}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
