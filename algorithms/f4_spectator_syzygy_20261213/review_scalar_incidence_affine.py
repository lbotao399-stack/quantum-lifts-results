"""Independent literal full-row review using the distinct integer incidence rank engine."""
import argparse,json,subprocess,tempfile
from pathlib import Path
import review_actual_type_matter as review
import sys
sys.set_int_max_str_digits(0)
def main():
    p=argparse.ArgumentParser();p.add_argument('receipt',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'rank'
        subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('ward_incidence_rank.cpp')),'-o',str(exe)],check=True)
        receipts=[]
        class Sparse:
            def __init__(self,n,m,p):
                self.n=n;self.m=m;self.p=p;self.rows=[{} for _ in range(n)]
            def __setitem__(self,k,x):
                i,j=k;x=int(x)%self.p
                if x:self.rows[i][j]=x
                else:self.rows[i].pop(j,None)
            def rank(self):
                inp=[f'{self.n} {self.m} {self.p}']
                for row in self.rows:inp.append(str(len(row))+' '+' '.join(f'{j} {v}' for j,v in row.items()))
                z=subprocess.run([str(exe)],input='\n'.join(inp)+'\n',text=True,capture_output=True,check=True)
                r,ops,peak=map(int,z.stdout.split())
                receipts.append(dict(rows=self.n,columns=self.m,prime=self.p,rank=r,eliminations=ops,peak=peak))
                return r
        review.nmod_mat=Sparse
        result=review.check(a.receipt)
    out=dict(scope='complete native affine system; independent exact residual and modular rank',record=result,direct_full_sparse_modular_checks=receipts,score_credit=0)
    a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
