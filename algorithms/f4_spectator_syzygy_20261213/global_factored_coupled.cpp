// Exact factored global differentiated-scalar operator before transfer elimination.
// Each block acts on all cube seeds and every spectator copy. Ghost rows
// have already been certified as exact generators of the literal equations.
// No scalar kernel is regenerated here; the independently constructed
// transfer kernels can be multiplied into these blocks at assembly time.
#define main inherited_complete_scalar_pilot_main
#include "../f4_matter_extension_20261213/scalar_pilot.cpp"
#undef main

struct RawPlan {
    int type_index, copies, offset, seeds;
    QT cube;
};

int main(int argc,char**argv) {
    assert(argc==2);startq();ifstream in(argv[1]);assert(in);
    int n;in>>n;assert(n==190&&types.size()==53);
    int active=0,ghosts=0,variables=0,total_width=0,total_routes=0,total_couplings=0;
    long long total_rows=0,total_nonzero=0;
    cout<<"F4_FACTORED_V1 "<<n<<'\n';
    for(int i=0;i<n;++i) {
        W lambda;for(int& x:lambda)in>>x;
        int ng,ns,nr;in>>ng>>ns>>nr;assert(in&&ng>=0&&ns>=0);
        if(ng==0)assert(nr==0);
        else {++active;ghosts+=ng;variables+=ng*ns;}
        vector<RawPlan> plans;int width=0;
        if(ng)for(int t=0;t<int(types.size());++t) {
            auto& type=types[t];auto found=weights.find(lambda-type.wt);
            if(found==weights.end())continue;
            auto kernel=kq(found->second,type.wt);
            int seeds=kernel.empty()?0:kernel[0].size();if(!seeds)continue;
            RawPlan plan{t,type.copies,width,seeds,{}};
            for(int j=0;j<int(kernel.size());++j)
                if(any_of(kernel[j].begin(),kernel[j].end(),[](const QQ& x){return x!=0;}))
                    plan.cube[found->second[j]]=move(kernel[j]);
            width+=seeds*type.copies;plans.push_back(move(plan));
        }
        total_width+=width;
        cout<<"I";for(int x:lambda)cout<<' '<<x;
        cout<<' '<<ng<<' '<<ns<<' '<<nr<<' '<<width<<' '<<plans.size()<<'\n';
        for(auto& plan:plans)
            cout<<"P "<<plan.type_index<<' '<<plan.copies<<' '<<plan.offset<<' '<<plan.seeds<<'\n';
        for(int r=0;r<nr;++r) {
            W mu;for(int& x:mu)in>>x;
            int nc,nw;in>>nc>>nw;assert(in&&nc>0&&nw>=0);
            ++total_routes;total_couplings+=nc;
            map<M,VQ> ghost;
            for(int j=0;j<nw;++j) {
                M word;in>>word;assert(pop(word)==4&&!ghost.count(word));
                VQ row(nc*ng);for(auto& x:row){in>>x;x.canonicalize();}
                assert(in&&any_of(row.begin(),row.end(),[](const QQ& x){return x!=0;}));
                ghost.emplace(word,move(row));
            }
            cout<<"R";for(int x:mu)cout<<' '<<x;
            cout<<' '<<nc<<' '<<nw<<'\n';
            for(auto& [word,row]:ghost)cout<<"G "<<word<<'\n';
            if(!nw)continue; // certified zero on every selected original ghost row
            Cq adjoint(lambda,mu);assert(adjoint.nc==nc);
            for(auto& plan:plans) {
                QPack seed(1);seed[0]=plan.cube;
                auto marked=xs(adjoint,seed,plan.seeds);
                // Keep the complete scalar factor rather than repeat it for each ghost word.
                // The authenticated ghost matrix is supplied by the selected-input stream.
                size_t count=0;
                for(auto& [key,row]:marked)
                    if(any_of(row.begin(),row.end(),[](const QQ& x){return x!=0;}))++count;
                cout<<"S "<<plan.type_index<<' '<<count<<'\n';
                for(auto& [key,row]:marked) {
                    assert(int(row.size())==nc*plan.seeds);
                    if(!any_of(row.begin(),row.end(),[](const QQ& x){return x!=0;}))continue;
                    int mark=(key>>52)&63;M pair_word=key&((M(1)<<52)-1);
                    assert(mark<52&&pop(pair_word)==2);
                    cout<<mark<<' '<<pair_word;
                    for(auto& x:row){cout<<' '<<x;if(x!=0)++total_nonzero;}
                    cout<<'\n';
                }
                total_rows+=count;
            }
        }
        cout.flush();assert(cout);
        cerr<<"complete_input ";for(int x:lambda)cerr<<x;
        cerr<<" raw_width "<<width<<" routes "<<nr<<" cumulative_rows "<<total_rows<<endl;
    }
    string extra;assert(!(in>>extra));
    assert(active==97&&ghosts==182&&variables==30112&&total_width==126002);
    assert(total_routes==1897&&total_couplings==2029);
    cerr<<"GLOBAL_FACTORED_COUPLED_COMPLETE "<<active<<' '<<ghosts<<' '<<variables<<' '
        <<total_width<<' '<<total_routes<<' '<<total_couplings<<' '<<total_rows<<' '<<total_nonzero<<endl;
}
