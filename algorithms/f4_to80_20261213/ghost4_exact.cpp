// Exact rational verification of every four-ghost seed and literal equation.
#include "../f4_seventh_extension_20261212/core.h"
#include "../f4_seventh_extension_20261212/big.h"

struct ExactGhost4 {
    int dimension;
    Layer values[52];
    bool seen[52]={};

    void descend(int a) {
        if(seen[a])return;
        seen[a]=true;
        if(den[a]<=0)return;
        struct Term {int b,e,coefficient;};
        vector<Term> terms;
        auto& target=values[a];
        for(int r=0;r<24;++r)for(auto[b,value]:Lie[neg[r]][a]) {
            descend(b);
            target.d=lcm2(target.d,values[b].d);
            terms.push_back({b,pos[r],value*D[pos[r]][neg[r]]});
        }
        for(auto term:terms) {
            ZZ scale=target.d/values[term.b].d;
            for(auto&[mask,row]:values[term.b].num) {
                VR scaled=row;
                if(scale!=1)for(auto& x:scaled)x*=scale;
                raising(mask,term.e,[&](M output,int coefficient) {
                    plusrow(target.num[output],scaled,coefficient*term.coefficient);
                });
            }
        }
        target.d*=den[a];shrink(target);
    }

    ExactGhost4(W lambda,int dim,const QT& seeds,const vector<M>& pivots):dimension(dim) {
        assert(int(pivots.size())==dim);
        for(int i=0;i<dim;++i)for(int j=0;j<dim;++j)
            assert(seeds.at(pivots[i])[j]==int(i==j));
        if(!dim){assert(seeds.empty());return;}
        ZZ scale=1;
        for(auto&[mask,row]:seeds)for(auto& x:row)scale=lcm2(scale,x.get_den());
        auto& initial=values[18];initial.d=scale;
        for(auto&[mask,row]:seeds) {
            assert(pop(mask)==4&&(mask>>52)==0);
            W weight{};FOR_MASK(mask,i)weight=weight+w[i];
            assert(weight==lambda+wl[1]);
            for(auto& x:row)initial.num[mask].push_back(x.get_num()*(scale/x.get_den()));
        }
        ZT residual;
        for(auto&[mask,row]:initial.num) {
            contraction(mask,[&](M output,int coefficient){plusrow(residual[output],row,coefficient);});
            for(int i=0;i<4;++i) {
                S raised;power(mask,E[i],1-wl[1][i],1,raised);
                for(auto[output,coefficient]:raised)if(coefficient)
                    plusrow(residual[output|(M(1+i)<<60)],row,coefficient);
            }
        }
        clean(residual);
        if(!residual.empty()){cerr<<"FAILED exact seed "<<str(lambda)<<endl;abort();}
        for(int a=0;a<52;++a)descend(a);
        scale=1;for(auto& layer:values)scale=lcm2(scale,layer.d);
        ZT equations;
        for(int a=0;a<52;++a)for(auto&[mask,row]:values[a].num) {
            VR scaled=row;ZZ factor=scale/values[a].d;
            for(auto& x:scaled)x*=factor;
            for(auto[b,metric]:du[a]) {
                if(!(mask&bit(b)))
                    plusrow(equations[(M(1)<<62)|(mask|bit(b))],scaled,sg(mask,b)*metric);
                FOR_MASK(mask,c)for(auto[e,bracket]:Lie[b][c])
                    plusrow(equations[(M(e)<<52)|(mask^bit(c))],scaled,sg(mask,c)*metric*bracket);
            }
        }
        size_t raw=equations.size();clean(equations);
        if(!equations.empty()){cerr<<"FAILED exact mixed/spin "<<str(lambda)<<endl;abort();}
        cout<<lambda[0]<<"_"<<lambda[1]<<"_"<<lambda[2]<<"_"<<lambda[3]
            <<" "<<dim<<" "<<seeds.size()<<" "<<raw<<" exact_residual_zero"<<endl;
    }
};

int main(int argc,char** argv) {
    assert(argc==2);init();
    assert(pop(low[0])==3&&pop(low[1])==4&&(low[1]^low[0])==bit(18));
    ifstream in(argv[1]);int count;in>>count;assert(in&&count==190);
    int paired=0,nonzero=0;
    for(int i=0;i<count;++i) {
        W lambda;for(int& x:lambda)in>>x;
        int dim,copies,rows;in>>dim>>copies>>rows;
        assert(in&&dim>=0&&copies>0&&rows>=0);
        vector<M> pivots(dim);for(auto& x:pivots)in>>x;
        QT seeds;
        for(int j=0;j<rows;++j) {
            M mask;in>>mask;assert(!seeds.count(mask));
            VQ row(dim);
            for(auto& value:row){in>>value;value.canonicalize();}
            assert(in);seeds.emplace(mask,move(row));
        }
        ExactGhost4 check(lambda,dim,seeds,pivots);
        paired+=dim*copies;nonzero+=dim>0;
    }
    string trailing;assert(!(in>>trailing));
    cerr<<"verified_types "<<count<<" nonzero_types "<<nonzero
        <<" exact_paired_kernel_dimension "<<paired<<endl;
}
