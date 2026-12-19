"""Authenticate and independently compare the full 0015 rational scalar cache.

Run: python3 -B audit_0015_scalar_chart.py DIRECTORY
Requires a C++17 compiler on a little-endian machine. No original Ward
row generation or elimination is imported. This is a cache consistency
audit, not a second independent proof that the kernel kills every row.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip,json,shutil,subprocess,sys,zipfile

CPP=r'''
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <array>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <cassert>
#include <cstdint>
using namespace std;
const int N=334168,D=44; const int64_t P[2]={998244353,999999937};
int64_t modpow(int64_t x,int64_t n,int64_t p){int64_t a=1; for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a;}
int main(int argc,char**argv){
    assert(argc==5);
    ifstream f(argv[1]),a(argv[2],ios::binary),b(argv[3],ios::binary),g(argv[4]);
    vector<int> idx(N,-1); int j;
    for(int k=0;k<D;k++){assert(g>>j);assert(j>=0&&j<N&&idx[j]==-1);idx[j]=k;}
    assert(!(g>>j));
    string line;getline(f,line);
    unordered_map<string,array<uint32_t,2>> memo;
    int64_t nz=0,mn=0,md=0;int piv=0;
    for(int i=0;i<N;i++){
        array<uint32_t,D>x{},y{},u{},v{};
        if(idx[i]>=0)x[idx[i]]=y[idx[i]]=1,nz++;
        else{
            assert(getline(f,line));
            string prefix="["+to_string(i)+",[[ "+to_string(i)+",\"1\"]";
            prefix.erase(prefix.find(' '),1);
            assert(line.compare(0,prefix.size(),prefix)==0);
            size_t pos=prefix.size();int prev=-1;
            while(line[pos]==','){
                assert(line[++pos]=='[');
                size_t q=line.find(',',++pos);int col=stoi(line.substr(pos,q-pos));
                assert(col>prev&&col<N&&idx[col]>=0);prev=col;
                assert(line[q+1]=='"');size_t e=line.find('"',q+2);
                string s=line.substr(q+2,e-q-2);auto it=memo.find(s);
                array<uint32_t,2> val;
                if(it==memo.end()){
                    auto slash=s.find('/');
                    int64_t num=stoll(s.substr(0,slash)),den=slash==string::npos?1:stoll(s.substr(slash+1));
                    assert(num!=0&&den>0&&gcd(abs(num),den)==1&&to_string(num)+(den==1?"":"/"+to_string(den))==s);
                    mn=max(mn,abs(num));md=max(md,den);
                    for(int k=0;k<2;k++){auto p=P[k];assert(den%p);val[k]=(((-num%p+p)%p)*modpow(den%p,p-2,p))%p;}
                    memo.emplace(s,val);
                }else val=it->second;
                x[idx[col]]=val[0];y[idx[col]]=val[1];nz++;
                assert(line[e+1]==']');pos=e+2;
            }
            assert(line.substr(pos)=="]]");piv++;
        }
        assert(a.read((char*)u.data(),4*D)&&b.read((char*)v.data(),4*D));
        assert(u==x&&v==y);
    }
    assert(!getline(f,line));char c;assert(!a.get(c)&&!b.get(c));assert(piv==N-D);
    cout<<"pivots "<<piv<<" free "<<D<<" comparisons "<<2LL*N*D<<" nonzero "<<nz<<" maxnum "<<mn<<" maxden "<<md<<" distinct "<<memo.size()<<endl;
}
'''
PINS={17264810761:'81eb61152bc200a92da8859f3e7cbe37ed2a323743f655aa669e9bef15883a46',
      17263863296:'36f9193a274a69aad5bdaa33013f8f18fabead72f898e2170689ff302a7113fb'}
DIGEST='02c586a24076165e7d054b5673cca5aeca37a81331c5952eaa72115b265affeb'
def main(root):
    assert __debug__ and sys.byteorder=='little'
    with TemporaryDirectory() as tmp:
        p=Path(tmp)
        for i,h in PINS.items():
            f=root/f'github-actions-artifact-{i}.zip'
            assert sha256(f.read_bytes()).hexdigest()==h
            with zipfile.ZipFile(f) as z:
                if i==17263863296:
                    m=json.loads(z.read('manifest.json'))
                    assert (m['N'],m['rank'],m['rows'],m['byteorder'])==(334168,334124,815031,'little')
                    assert m['digest']==DIGEST and [a['p'] for a in m['accepted']]==[998244353,999999937]
                    assert m['free']==sorted(set(m['free'])) and len(m['free'])==44
                    (p/'free.txt').write_text(' '.join(map(str,m['free'])))
                    for a in m['accepted']:
                        b=z.read(a['file'])
                        assert a['original_free']==m['free'] and sha256(b).hexdigest()==a['sha256'] and len(b)==334168*44*4
                        (p/a['file']).write_bytes(b)
                else:
                    with gzip.GzipFile(fileobj=z.open('scalar-ward.gz')) as f,(p/'cache.jsonl').open('wb') as out:
                        l=f.readline()
                        assert json.loads(l)=={'rows':815031,'rows_sha256':DIGEST,'rank':334124}
                        out.write(l);shutil.copyfileobj(f,out)
        (p/'audit.cpp').write_text(CPP)
        subprocess.run(['c++','-O3','-std=c++17',str(p/'audit.cpp'),'-o',str(p/'audit')],check=True)
        result=subprocess.check_output([str(p/'audit'),str(p/'cache.jsonl'),str(p/'kernel-998244353.bin'),str(p/'kernel-999999937.bin'),str(p/'free.txt')],text=True).strip()
        assert result=='pivots 334124 free 44 comparisons 29406784 nonzero 11913525 maxnum 77075003 maxden 57240 distinct 1021372'
        assert 2*77075003*57240<998244353*999999937
        print(result)
if __name__=='__main__':main(Path(sys.argv[1]))
