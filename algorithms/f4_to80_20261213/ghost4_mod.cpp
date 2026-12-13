// Full literal four-ghost constraint kernels, modulo a declared prime.
// A modular kernel is only an upper bound until rational reconstruction passes.
#include "../f4_seventh_extension_20261212/core.h"
#include <filesystem>

using Mat = vector<Row>;
using Tensor = Dict<Row>;
int columns;
array<Tensor,52> tower;
bool seen[52];

void ax(Row& z,const Row& x,int a) {
    if(z.empty())z.resize(columns);
    assert(int(z.size())==columns&&int(x.size())==columns);
    for(int j=0;j<columns;++j)z[j]=red(z[j]+int64_t(a)*x[j]);
}
int dotrow(const Row& a,const Row& b) {
    int64_t sum=0;
    for(int j=0;j<columns;++j)sum+=int64_t(a[j])*b[j];
    return red(sum);
}

Mat seed(W lambda) {
    auto& mon=weights[lambda+wl[1]];
    int n=mon.size();
    if(!n)return {};
    Dict<sparse> grouped;
    for(int j=0;j<n;++j) {
        contraction(mon[j],[&](M target,int value){grouped[target].push_back({j,value});});
        for(int a=0;a<4;++a) {
            S out;power(mon[j],E[a],1-wl[1][a],1,out);
            for(auto[target,value]:out)if(value)
                grouped[target|(M(1+a)<<60)].push_back({j,value});
        }
    }
    vector<pair<size_t,M>> ordered;
    for(auto& row:grouped)ordered.push_back({row.second.size(),row.first});
    sort(ordered.begin(),ordered.end());
    Sp rows;
    for(auto[size,key]:ordered)rows.push_back(move(grouped[key]));
    Elim elimination(n);elimination.setup(rows);
    for(size_t j=0;j<rows.size();++j)elimination.step(rows[j],ordered[j].second);
    Mat kernel=elimination.kernel();
    for(auto& row:rows)for(int j=0;j<elimination.nullity();++j) {
        int64_t value=0;
        for(auto[i,x]:row)value+=int64_t(x)*kernel[i][j];
        assert(red(value)==0);
    }
    return kernel;
}

void fill(int a) {
    if(seen[a])return;
    seen[a]=true;
    if(den[a]<=0)return;
    for(int r=0;r<24;++r)for(auto[b,value]:Lie[neg[r]][a]) {
        fill(b);
        int coefficient=D[pos[r]][neg[r]]*value;
        for(auto&[mask,row]:tower[b])
            raising(mask,pos[r],[&](M target,int sign){ax(tower[a][target],row,sign*coefficient);});
    }
    int inverse=inv(den[a]);
    for(auto&[mask,row]:tower[a])for(int& x:row)x=red(int64_t(x)*inverse);
}

Mat equations_kernel(const Tensor& equations) {
    vector<M> keys;
    for(auto& x:equations)keys.push_back(x.first);
    sort(keys.begin(),keys.end());
    Mat echelon;vector<int> pivots;
    for(M key:keys) {
        Row row=equations.at(key);
        for(size_t j=0;j<echelon.size();++j) {
            int coefficient=row[pivots[j]];
            if(coefficient)for(int i=0;i<columns;++i)
                row[i]=red(row[i]-int64_t(coefficient)*echelon[j][i]);
        }
        int pivot=0;while(pivot<columns&&!row[pivot])++pivot;
        if(pivot==columns)continue;
        int inverse=inv(row[pivot]);
        for(int& x:row)x=red(int64_t(x)*inverse);
        pivots.push_back(pivot);echelon.push_back(move(row));
        if(int(echelon.size())==columns)break;
    }
    set<int> used(pivots.begin(),pivots.end());Mat result;
    for(int j=0;j<columns;++j)if(!used.count(j)) {
        Row column(columns);column[j]=1;
        for(int k=int(pivots.size())-1;k>=0;--k)
            column[pivots[k]]=red(-dotrow(echelon[k],column));
        result.push_back(move(column));
    }
    for(auto&[key,row]:equations)for(auto& column:result)assert(dotrow(row,column)==0);
    return result;
}

string filename(W label) {
    string result;
    for(int i=0;i<4;++i)result+=(i?"_":"")+to_string(label[i]);
    return result;
}

int calculate(Type type,const string& directory) {
    Mat seeds=seed(type.wt);
    columns=seeds.empty()?0:int(seeds[0].size());
    M difference=low[1]^low[0];assert(pop(difference)==1);
    int initial=__builtin_ctzll(difference);
    assert(den[initial]==0&&initial==18);
    for(int a=0;a<52;++a){tower[a].clear();seen[a]=false;}
    if(columns) {
        auto& mon=weights[type.wt+wl[1]];
        int sign=sg(low[0],initial);
        for(size_t j=0;j<mon.size();++j)
            if(any_of(seeds[j].begin(),seeds[j].end(),[](int x){return x!=0;}))
                ax(tower[initial][mon[j]],seeds[j],sign);
        for(int a=0;a<52;++a)fill(a);
    }
    Tensor equations;
    for(int a=0;a<52;++a)for(auto&[mask,row]:tower[a])for(auto[b,metric]:du[a]) {
        if(!(mask&bit(b)))
            ax(equations[(M(1)<<62)|(mask|bit(b))],row,sg(mask,b)*metric);
        FOR_MASK(mask,c)for(auto[e,bracket]:Lie[b][c])
            ax(equations[(M(e)<<52)|(mask^bit(c))],row,sg(mask,c)*metric*bracket);
    }
    Mat kernel=equations_kernel(equations);
    string path=directory+"/"+filename(type.wt)+".txt";
    ofstream out(path);assert(out);
    out<<kernel.size()<<" "<<columns<<" "<<type.copies<<"\n";
    vector<M> keys;
    for(auto&[mask,row]:tower[initial])keys.push_back(mask);
    sort(keys.begin(),keys.end());
    for(M mask:keys) {
        Row values;bool nonzero=false;
        for(auto& column:kernel){values.push_back(dotrow(tower[initial][mask],column));nonzero|=values.back()!=0;}
        if(nonzero){out<<mask;for(int x:values)out<<" "<<x;out<<"\n";}
    }
    cout<<filename(type.wt)<<" "<<columns<<" "<<kernel.size()<<" "<<type.copies
        <<" "<<kernel.size()*type.copies<<" "<<equations.size()<<endl;
    return kernel.size();
}

int main(int argc,char** argv) {
    assert(argc==5);
    P=stoi(argv[1]);int first=stoi(argv[2]),last=stoi(argv[3]);
    assert(P>1000&&P<(1<<20));
    for(int divisor=2;divisor*divisor<=P;++divisor)assert(P%divisor!=0);
    init();wed(4,0,{},0);
    ifstream input("types.dat");int number;input>>number;
    vector<Type> tasks(number);
    for(auto& task:tasks){for(int& x:task.wt)input>>x;input>>task.copies;}
    assert(input&&first>=0&&first<=last&&last<number);
    string directory=argv[4];filesystem::create_directories(directory);
    int total=0;
    for(int i=first;i<=last;++i)total+=calculate(tasks[i],directory)*tasks[i].copies;
    cerr<<"prime "<<P<<" types "<<last-first+1<<" paired_kernel_upper_bound "<<total<<endl;
}
