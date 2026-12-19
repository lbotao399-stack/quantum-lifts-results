// Exact coordinate identification, not an operator restricting the cochain space.
// Select an invertible set of literal metric coefficient evaluations on the
// entire previously certified 29-column scalar transfer basis.
#include "bridge_1202_inherited.inc"

long long height_key(W a) {
    long long h=0;for(int i=0;i<4;++i)for(int j=0;j<4;++j)h+=(long long)H[i][j]*a[i];
    return h;
}
int main(int argc,char** argv) {
    assert(argc==5);startq();string label=argv[3];assert(label.size()==4);W target{label[0]-'0',label[1]-'0',label[2]-'0',label[3]-'0'};int ns=stoi(argv[4]);assert(ns>0);
    for(auto& [weight,words]:weights)for(M word:words){all_cubes.push_back(word);cube_weights[word]=weight;}
    for(int root:pos)for(int a=0;a<52;++a)for(auto [b,coefficient]:Lie[root][a])
        reverse_lie[root][b].emplace_back(a,coefficient);
    int width;auto plans=scalar_plans(target,width);
    assert(width>=ns&&!plans.empty()&&plans.size()<=53);
    ifstream input(argv[1]);int n,k;input>>n>>k;assert(input&&n==width&&k==ns);
    MQ K(n,VQ(k));for(auto& row:K)for(auto& x:row)input>>x;
    string extra;assert(input&&!(input>>extra));
    ofstream out(argv[2]);assert(out);
    out<<"BRIDGE "<<label<<" "<<ns<<"\n";
    out<<"PLAN "<<plans.size()<<" "<<width<<" "<<k<<"\n";
    for(int i=0;i<int(plans.size());++i){auto& p=plans[i];out<<i<<" "<<str(p.type.wt)<<" "<<p.type.copies<<" "<<p.couplings<<" "<<p.offset<<" "<<p.width<<"\n";}
    for(int b=0;b<5;b++){
        out<<"L "<<b<<" "<<q3[b].lo.size();
        for(auto& [m,v]:q3[b].lo)out<<" "<<m<<" "<<v;
        out<<"\n";
    }
    vector<QPack> pairs; pairs.reserve(plans.size());
    for(auto& p:plans)pairs.push_back(sq(p.type));
    sort(all_cubes.begin(),all_cubes.end(),[](M a,M b){
        long long x=height_key(cube_weights.at(a)),y=height_key(cube_weights.at(b));
        return x!=y?x>y:a<b;
    });
    QS independent(ns);int selected=0,extra_rows=0;
    for(int b=0;b<5;++b) {
        vector<unique_ptr<CompleteThirdCoupling>> factors;
        for(int i=0;i<int(plans.size());i++)
            factors.emplace_back(new CompleteThirdCoupling(target,plans[i],pairs[i][b]));
        for(M third:all_cubes) {
            auto it=weights.find(target-q3[b].wt-cube_weights.at(third));
            if(it==weights.end())continue;
            map<M,VQ> merged;
            for(int i=0;i<int(plans.size());i++){
                if(pairs[i][b].empty())continue;
                for(auto& [second,part]:factors[i]->value(third))
                    plusq(merged[second],part,1,width,plans[i].offset);
            }
            for(auto& [second,row]:merged){
                VQ final(ns);
                for(int j=0;j<width;++j)if(row[j]!=0)plusq(final,K[j],row[j]);
                if(!any_of(final.begin(),final.end(),[](const QQ& x){return x!=0;}))continue;
                int before=independent.free();
                independent.push(final);
                bool pivot=independent.free()<before;
                if(pivot||(!independent.free()&&extra_rows<64)){
                    out<<(pivot?"P":"C")<<" "<<b<<" "<<second<<" "<<third;
                    for(auto& x:final)out<<" "<<x;
                    out<<"\n";out.flush();
                    if(pivot)++selected;else ++extra_rows;
                }
                if(!independent.free()&&extra_rows==64)break;
            }
            if(!independent.free()&&extra_rows==64)break;
        }
        cerr<<"bridge branch "<<b<<" rank "<<selected<<" extra "<<extra_rows<<endl;
        if(!independent.free()&&extra_rows==64)break;
    }
    assert(selected==ns&&independent.free()==0&&out);
    out<<"END "<<selected<<" "<<extra_rows<<"\n";
}
