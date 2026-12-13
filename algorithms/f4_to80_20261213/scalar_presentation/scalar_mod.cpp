// Complete S222 highest presentation and full native one-box transfer.
// All five first-cube branches are retained in one simultaneous equation.
#include "../../f4_seventh_extension_20261212/core.h"
#include <gmpxx.h>
#include <filesystem>

using Mat=vector<Row>;
using Tensor=Dict<Row>;
struct Node {int branch,parent,root;W weight;};
vector<Node> nodes;
struct Term {int node;mpq_class value;};
vector<Term> coordinate[2][52];
W branch_weights[5]={{0,0,0,0},{0,0,0,2},{0,1,0,0},{2,0,0,0},{0,0,2,0}};
vector<Tensor> value;
vector<bool> done;
Tensor initial[5];
int columns;

void ax(Row& target,const Row& row,int coefficient) {
    if(target.empty())target.resize(columns);
    assert(target.size()==row.size());
    for(int j=0;j<columns;++j)target[j]=red(target[j]+int64_t(coefficient)*row[j]);
}
void clean(Tensor& t) {
    for(auto it=t.begin();it!=t.end();) {
        if(all_of(it->second.begin(),it->second.end(),[](int x){return x==0;}))it=t.erase(it);
        else ++it;
    }
}
int residue(const mpq_class& x) {
    int numerator=mpz_fdiv_ui(x.get_num_mpz_t(),P);
    int denominator=mpz_fdiv_ui(x.get_den_mpz_t(),P);
    assert(denominator);
    return red(int64_t(numerator)*inv(denominator));
}
Mat seed(W lambda,int branch) {
    auto& mon=weights[lambda-branch_weights[branch]];
    int n=mon.size();if(!n)return {};
    map<M,sparse> grouped;
    for(int j=0;j<n;++j)for(int i=0;i<4;++i) {
        S out;power(mon[j],E[i],branch_weights[branch][i]+1,1,out);
        for(auto[target,value]:out)if(value)grouped[target|(M(i)<<56)].push_back({j,value});
    }
    Sp rows;vector<M> keys;
    for(auto&[key,row]:grouped){keys.push_back(key);rows.push_back(move(row));}
    Elim eliminate(n);eliminate.setup(rows);
    for(size_t j=0;j<rows.size();++j)eliminate.step(rows[j],keys[j]);
    auto result=eliminate.kernel();
    for(auto& row:rows)for(int k=0;k<eliminate.nullity();++k) {
        int64_t total=0;
        for(auto[i,x]:row)total+=int64_t(x)*result[i][k];
        assert(red(total)==0);
    }
    return result;
}
void fill(int identifier) {
    if(done[identifier])return;
    done[identifier]=true;
    auto& node=nodes[identifier];
    if(node.parent<0){value[identifier]=initial[node.branch];return;}
    assert(node.parent<identifier);
    fill(node.parent);
    for(auto&[mask,row]:value[node.parent])
        raising(mask,node.root,[&](M target,int coefficient){ax(value[identifier][target],row,coefficient);});
    clean(value[identifier]);
}
Mat kernel(const Tensor& equations) {
    vector<M> keys;for(auto& x:equations)keys.push_back(x.first);
    sort(keys.begin(),keys.end());
    vector<Row> rows;vector<int> pivots;
    for(auto key:keys) {
        Row row=equations.at(key);
        for(size_t k=0;k<rows.size();++k) {
            int coefficient=row[pivots[k]];
            if(coefficient)for(int j=pivots[k];j<columns;++j)
                row[j]=red(row[j]-int64_t(coefficient)*rows[k][j]);
        }
        int p=0;while(p<columns&&!row[p])++p;
        if(p==columns)continue;
        int inverse=inv(row[p]);for(auto& x:row)x=red(int64_t(x)*inverse);
        pivots.push_back(p);rows.push_back(move(row));
    }
    set<int> used(pivots.begin(),pivots.end());Mat result;
    for(int j=0;j<columns;++j)if(!used.count(j)) {
        Row vector(columns);vector[j]=1;
        for(int k=int(rows.size())-1;k>=0;--k) {
            int64_t total=0;for(int a=pivots[k]+1;a<columns;++a)total+=int64_t(rows[k][a])*vector[a];
            vector[pivots[k]]=red(-total);
        }
        result.push_back(move(vector));
    }
    for(auto&[key,row]:equations)for(auto& v:result) {
        int64_t total=0;for(int j=0;j<columns;++j)total+=int64_t(row[j])*v[j];
        assert(red(total)==0);
    }
    return result;
}
string name(W x) {string z;for(int i=0;i<4;++i)z+=(i?"_":"")+to_string(x[i]);return z;}
void compute(Type type,const string& directory) {
    Mat seeds[5];columns=0;int dimensions[5];
    for(int branch=0;branch<5;++branch) {
        seeds[branch]=seed(type.wt,branch);
        dimensions[branch]=seeds[branch].empty()?0:seeds[branch][0].size();
        columns+=dimensions[branch];initial[branch].clear();
    }
    int offset=0;
    for(int branch=0;branch<5;++branch) {
        auto& mon=weights[type.wt-branch_weights[branch]];
        for(size_t j=0;j<mon.size();++j) {
            Row row(columns);
            for(int k=0;k<dimensions[branch];++k)row[offset+k]=seeds[branch][j][k];
            if(any_of(row.begin(),row.end(),[](int x){return x!=0;}))initial[branch][mon[j]]=move(row);
        }
        offset+=dimensions[branch];
    }
    value.clear();value.resize(nodes.size());done.assign(nodes.size(),false);
    Tensor equations;
    for(int branch=0;branch<2;++branch)for(int a=0;a<52;++a) {
        Tensor image;
        for(auto& term:coordinate[branch][a]) {
            fill(term.node);int coefficient=residue(term.value);
            for(auto&[mask,row]:value[term.node])ax(image[mask],row,coefficient);
        }
        clean(image);
        for(auto&[mask,row]:image)for(auto[b,metric]:du[a])if(!(mask&bit(b)))
            ax(equations[(M(branch)<<52)|(mask|bit(b))],row,sg(mask,b)*metric);
    }
    auto solutions=kernel(equations);
    assert(int(solutions.size())==type.copies);
    ofstream out(directory+"/"+name(type.wt)+".txt");assert(out);
    out<<solutions.size()<<" "<<columns<<" "<<type.copies<<"\n";
    for(int branch=0;branch<5;++branch) {
        vector<M> keys;for(auto& x:initial[branch])keys.push_back(x.first);
        sort(keys.begin(),keys.end());
        for(auto mask:keys) {
            Row output;bool nonzero=false;
            for(auto& solution:solutions) {
                int64_t total=0;for(int j=0;j<columns;++j)total+=int64_t(initial[branch][mask][j])*solution[j];
                int x=red(total);output.push_back(x);nonzero|=x!=0;
            }
            if(nonzero){out<<(mask|(M(branch)<<52));for(int x:output)out<<" "<<x;out<<"\n";}
        }
    }
    cout<<name(type.wt)<<" "<<columns<<" "<<solutions.size()<<" "<<equations.size()<<endl;
}
int main(int argc,char** argv) {
    assert(argc==3);P=stoi(argv[1]);assert(P>1000&&P<(1<<20));
    for(int d=2;d*d<=P;++d)assert(P%d);
    init();wed(3,0,{},0);
    ifstream frame("cube-frame.dat");int count;frame>>count;assert(count==22100);
    nodes.resize(count);
    for(auto& node:nodes){frame>>node.branch>>node.parent>>node.root;for(int& x:node.weight)frame>>x;}
    frame>>count;assert(count==104);
    for(int i=0;i<count;++i) {
        int branch,a,n;frame>>branch>>a>>n;assert(0<=branch&&branch<2&&0<=a&&a<52);
        for(int j=0;j<n;++j){Term term;frame>>term.node>>term.value;term.value.canonicalize();coordinate[branch][a].push_back(move(term));}
    }
    string trailing;assert(!(frame>>trailing));
    ifstream input("scalar-types.dat");input>>count;assert(count==53);
    vector<Type> types(count);
    for(auto& type:types){for(int& x:type.wt)input>>x;input>>type.copies;}
    assert(input);string directory=argv[2];filesystem::create_directories(directory);
    int total=0;for(auto type:types){compute(type,directory);total+=type.copies;}
    assert(total==202);cerr<<"complete_scalar_types "<<count<<" columns "<<total<<endl;
}
