// Complete matter restriction K on the original highest cube seeds.
// Uses the exact existing native scalar coordinate ordering. No projection.
#define main inherited_scalar_pilot_main
#include "../f4_matter_extension_20261213/scalar_pilot.cpp"
#undef main

int main(int argc,char**argv) {
    assert(argc==2); startq(); ifstream in(argv[1]); assert(in);
    int n; in>>n; assert(n==190 && types.size()==53);
    cout<<"F4_MATTER_SEEDS_V1 "<<n<<"\n";
    long long raw_total=0, paired=0, paired_raw=0, positions=0, nonzero=0, literal_pairs=0;
    int active=0, ghosts=0;
    W prev{}; bool first=true;
    for(int j=0;j<n;++j) {
        W lambda; for(int& a:lambda)in>>a;
        int width,ns,ng; in>>width>>ns>>ng; assert(in && (first||prev<lambda));
        prev=lambda; first=false;
        cout<<"I"; for(int a:lambda)cout<<" "<<a;
        cout<<" "<<width<<" "<<ns<<" "<<ng<<"\n";
        if(!ng) continue;
        ++active; ghosts+=ng; raw_total+=width; paired+=ns*ng; paired_raw+=width*ng;
        int offset=0;
        for(int t=0;t<int(types.size());++t) {
            const auto& type=types[t]; W weight=lambda-type.wt;
            auto it=weights.find(weight);
            vector<M> words; MQ K;
            if(it!=weights.end()){words=it->second;K=kq(words,type.wt);}
            int d=K.empty()?0:K[0].size();
            // Record even zero seed blocks and every weight-compatible ordered pair.
            vector<pair<int,int>> keys;
            for(int a=0;a<52;++a)for(int b=0;b<52;++b)
                if(w[a]+w[b]==weight)keys.emplace_back(a,b);
            map<pair<int,int>,VQ> rows;
            for(int i=0;i<int(words.size());++i) if(d) {
                assert(pop(words[i])==3 && K[i].size()==size_t(d));
                contraction(words[i],[&](M key,int v){
                    int a=key>>52; M m=key&(bit(52)-1);
                    assert(pop(m)==1 && a<52); int b=__builtin_ctzll(m);
                    assert(w[a]+w[b]==weight);
                    plusq(rows[{a,b}],K[i],v);
                });
            }
            cout<<"S "<<t<<" "<<type.copies<<" "<<offset<<" "<<d<<" "<<words.size()<<" "<<keys.size()<<"\n";
            offset+=type.copies*d;
            // Save all cube seed coordinates (zero entries included), then every pair row.
            // The independent replay uses the ordered-pair inverse bracket preimages.
            for(int i=0;i<int(words.size());++i) {
                cout<<"C "<<words[i];for(auto& v:K[i])cout<<" "<<v;cout<<"\n";
            }
            for(auto key:keys) {
                auto it=rows.find(key);
                VQ r(d); if(it!=rows.end())r=it->second;
                assert(r.size()==size_t(d));
                cout<<"R "<<key.first<<" "<<key.second;
                for(auto& v:r){cout<<" "<<v;nonzero+=v!=0;}
                cout<<"\n";positions+=d;++literal_pairs;
            }
        }
        assert(offset==width);
        cout.flush();assert(cout);
        cerr<<"matter_seeds "<<str(lambda)<<" "<<width<<" "<<ns<<" "<<ng<<" cumulative_positions "<<positions<<endl;
    }
    string extra;assert(!(in>>extra));
    assert(active==97 && ghosts==182 && raw_total==126002 && paired_raw==294994 && paired==30112);
    cerr<<"MATTER_SEEDS_COMPLETE "<<active<<" "<<raw_total<<" "<<paired_raw<<" "<<paired<<" "<<literal_pairs<<" "<<positions<<" "<<nonzero<<endl;
}
