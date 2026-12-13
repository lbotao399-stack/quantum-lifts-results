// Full rational scalar presentation and one-box-transfer verification.
#include "../../f4_seventh_extension_20261212/core.h"
#include "../../f4_seventh_extension_20261212/big.h"

struct Node {int branch,parent,root;W weight;};
struct Term {int node;QQ value;};
vector<Node> nodes;
vector<Term> coordinate[2][52];
W branch_weights[5]={{0,0,0,0},{0,0,0,2},{0,1,0,0},{2,0,0,0},{0,0,2,0}};
vector<QT> value;
vector<bool> done;
QT initial[5];
int columns;
uint64_t power_equations=0,transfer_equations=0;

void ax(VQ& target,const VQ& row,const QQ& coefficient) {
    if(target.empty())target.resize(columns);
    assert(target.size()==row.size());
    for(int j=0;j<columns;++j)target[j]+=row[j]*coefficient;
}
void fill(int identifier) {
    if(done[identifier])return;
    done[identifier]=true;
    auto& node=nodes[identifier];
    if(node.parent<0){value[identifier]=initial[node.branch];return;}
    assert(node.parent<identifier);fill(node.parent);
    for(auto&[mask,row]:value[node.parent])
        raising(mask,node.root,[&](M target,int coefficient){ax(value[identifier][target],row,QQ(coefficient));});
    clean(value[identifier]);
}
void compute(W lambda,const QT& seeds,const vector<M>& pivots) {
    assert(int(pivots.size())==columns);
    for(int i=0;i<columns;++i)for(int j=0;j<columns;++j)
        assert(seeds.at(pivots[i])[j]==int(i==j));
    for(auto& branch:initial)branch.clear();
    QT powers;
    for(auto&[key,row]:seeds) {
        int branch=key>>52;M mask=key&((M(1)<<52)-1);
        assert(0<=branch&&branch<5&&pop(mask)==3);
        W weight{};FOR_MASK(mask,i)weight=weight+w[i];
        assert(weight==lambda-branch_weights[branch]);
        initial[branch][mask]=row;
        for(int i=0;i<4;++i) {
            S out;power(mask,E[i],branch_weights[branch][i]+1,1,out);
            for(auto[target,coefficient]:out)if(coefficient)
                ax(powers[target|(M(branch)<<52)|(M(i)<<56)],row,QQ(coefficient));
        }
    }
    power_equations+=powers.size()*columns;clean(powers);assert(powers.empty());
    value.clear();value.resize(nodes.size());done.assign(nodes.size(),false);
    QT equations;
    for(int branch=0;branch<2;++branch)for(int a=0;a<52;++a) {
        QT image;
        for(auto& term:coordinate[branch][a]) {
            fill(term.node);
            for(auto&[mask,row]:value[term.node])ax(image[mask],row,term.value);
        }
        clean(image);
        for(auto&[mask,row]:image)for(auto[b,metric]:du[a])if(!(mask&bit(b)))
            ax(equations[(M(branch)<<52)|(mask|bit(b))],row,QQ(sg(mask,b)*metric));
    }
    transfer_equations+=equations.size()*columns;
    size_t tested=equations.size();clean(equations);assert(equations.empty());
    cout<<str(lambda)<<" "<<columns<<" "<<tested<<" exact_transfer_zero"<<endl;
}
int main() {
    init();
    ifstream frame("cube-frame.dat");int count;frame>>count;assert(count==22100);
    nodes.resize(count);for(auto& node:nodes){frame>>node.branch>>node.parent>>node.root;for(int& x:node.weight)frame>>x;}
    frame>>count;assert(count==104);
    for(int i=0;i<count;++i) {
        int branch,a,n;frame>>branch>>a>>n;
        for(int j=0;j<n;++j){Term term;frame>>term.node>>term.value;term.value.canonicalize();coordinate[branch][a].push_back(move(term));}
    }
    string trailing;assert(!(frame>>trailing));
    ifstream input("scalar-exact.dat");input>>count;assert(count==53);
    int total=0;
    for(int i=0;i<count;++i) {
        W label;for(int& x:label)input>>x;
        int rows;input>>columns>>rows;assert(columns>0&&rows>=columns);
        vector<M> pivots(columns);for(auto& x:pivots)input>>x;
        QT seeds;
        for(int j=0;j<rows;++j) {
            M mask;input>>mask;assert(!seeds.count(mask));
            VQ row(columns);for(auto& x:row){input>>x;x.canonicalize();}
            assert(input);seeds[mask]=move(row);
        }
        compute(label,seeds,pivots);total+=columns;
    }
    assert(!(input>>trailing)&&total==202);
    cerr<<"verified_scalar_types "<<count<<" exact_columns "<<total
        <<" power_equations "<<power_equations<<" transfer_equations "<<transfer_equations<<endl;
}
