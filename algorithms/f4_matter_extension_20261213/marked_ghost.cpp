// Literal differentiated-scalar ghost factors, with the native metric.
// The inherited rational ghost verifier supplies the complete input tensors.
#define main inherited_four_ghost_verifier_main
#include "../f4_to80_20261213/ghost4_exact.cpp"
#undef main

// An output key consists of one ordinary adjoint colour and four exterior
// colours. The adjoint mark is even; only the four ghost slots are exterior.
void marked_action(const ZT& input,int root,ZT& output) {
    for(auto& [key,row]:input) {
        int mark=key>>52;
        M word=key&((M(1)<<52)-1);
        for(auto [changed,coefficient]:Lie[root][mark])
            plusrow(output[(M(changed)<<52)|word],row,coefficient);
        raising(word,root,[&](M changed,int coefficient) {
            plusrow(output[(M(mark)<<52)|changed],row,coefficient);
        });
    }
    clean(output);
}

int main(int argc,char** argv) {
    assert(argc==3);
    init();
    assert(pop(low[0])==3&&pop(low[1])==4&&(low[1]^low[0])==bit(18));
    ifstream input(argv[1]);ofstream output(argv[2]);
    int count;input>>count;assert(input&&output&&count==190);
    output<<count<<'\n';
    long long total_rows=0,total_coefficients=0,total_checks=0;
    int total_columns=0,paired=0,nonzero=0;
    for(int index=0;index<count;++index) {
        W lambda;for(int& x:lambda)input>>x;
        int dimension,copies,rows;input>>dimension>>copies>>rows;
        vector<M> pivots(dimension);for(auto& x:pivots)input>>x;
        QT seeds;
        for(int j=0;j<rows;++j) {
            M word;input>>word;VQ row(dimension);
            for(auto& x:row){input>>x;x.canonicalize();}
            assert(input&&!seeds.count(word));seeds.emplace(word,move(row));
        }
        ExactGhost4 checked(lambda,dimension,seeds,pivots);
        ZZ denominator=1;
        for(auto& layer:checked.values)denominator=lcm2(denominator,layer.d);
        ZT marked;
        for(int a=0;a<52;++a) {
            auto& layer=checked.values[a];
            ZZ scale=denominator/layer.d;
            for(auto& [word,row]:layer.num) {
                VR scaled=row;for(auto& x:scaled)x*=scale;
                for(auto [b,twice_inverse]:du[a])
                    plusrow(marked[(M(b)<<52)|word],scaled,twice_inverse);
            }
        }
        // D[a][b]=2 B^{ab}; the explicit denominator preserves B^{ab}.
        denominator*=2;clean(marked);
        for(auto& [key,row]:marked) {
            int mark=key>>52;M word=key&((M(1)<<52)-1);
            assert(mark<52&&pop(word)==4&&int(row.size())==dimension);
            W weight=w[mark];FOR_MASK(word,a)weight=weight+w[a];
            assert(weight==lambda+wl[0]);
            for(auto& x:row)total_coefficients+=(x!=0);
        }
        // Every marked tensor lies in A3 tensor (adjoint tensor A4).
        // The full lowest-weight presentation of A3 has these four powers.
        const int powers[4]={1,1,3,1};
        for(int simple=0;simple<4;++simple) {
            ZT equation=marked;
            for(int exponent=0;exponent<powers[simple];++exponent) {
                ZT next;marked_action(equation,E[simple],next);equation=move(next);
            }
            assert(equation.empty());total_checks+=dimension;
        }
        // Recover every contracted first-leg component, including the seed.
        // This left inverse proves that no input ghost copy was lost.
        ZT recovered[52];
        for(auto& [key,row]:marked) {
            int b=key>>52;M word=key&((M(1)<<52)-1);
            for(int a=0;a<52;++a)if(B[a][b])plusrow(recovered[a][word],row,B[a][b]);
        }
        for(int a=0;a<52;++a) {
            auto& layer=checked.values[a];
            ZZ scale=denominator/layer.d;
            for(auto& [word,row]:layer.num) {
                VR expected=row;for(auto& x:expected)x*=-scale;
                plusrow(recovered[a][word],expected,1);
            }
            clean(recovered[a]);assert(recovered[a].empty());
        }
        ZZ common=denominator;
        for(auto& [key,row]:marked)for(auto& x:row)
            mpz_gcd(common.get_mpz_t(),common.get_mpz_t(),x.get_mpz_t());
        if(common<0)common=-common;
        assert(common>0);denominator/=common;
        for(auto& [key,row]:marked)for(auto& x:row)x/=common;
        output<<lambda[0]<<' '<<lambda[1]<<' '<<lambda[2]<<' '<<lambda[3]
              <<' '<<dimension<<' '<<copies<<' '<<marked.size()<<' '<<denominator<<'\n';
        vector<M> keys;for(auto& [key,row]:marked)keys.push_back(key);
        sort(keys.begin(),keys.end());
        for(M key:keys) {
            output<<(key>>52)<<' '<<(key&((M(1)<<52)-1));
            for(auto& x:marked.at(key))output<<' '<<x;
            output<<'\n';
        }
        total_rows+=marked.size();total_columns+=dimension;
        paired+=dimension*copies;nonzero+=dimension>0;
        cerr<<"marked "<<index<<" "<<str(lambda)<<" "<<dimension
            <<" "<<marked.size()<<" "<<clock()/CLOCKS_PER_SEC<<endl;
    }
    string trailing;assert(!(input>>trailing));assert(output);
    assert(total_columns==182&&paired==30112&&nonzero==97);
    cerr<<"marked_types "<<count<<" marked_columns "<<total_columns
        <<" coordinate_rows "<<total_rows<<" nonzero_coefficients "<<total_coefficients
        <<" highest_equations "<<total_checks<<endl;
}
