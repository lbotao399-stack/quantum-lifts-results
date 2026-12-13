// Exact coordinate matching for every adjoint-coupled native ghost factor.
// The complete input is recovered from the output factors in all colours.
#define main inherited_complete_scalar_pilot_main
#include "scalar_pilot.cpp"
#undef main

MQ invert_gram(MQ input) {
    int n=input.size();MQ result(n,VQ(n));for(int i=0;i<n;++i)result[i][i]=1;
    for(int i=0;i<n;++i) {
        assert(input[i][i]!=0);QQ scale=input[i][i];
        for(auto& x:input[i])x/=scale;for(auto& x:result[i])x/=scale;
        for(int j=0;j<n;++j)if(j!=i&&input[j][i]!=0) {
            QQ value=-input[j][i];plusq(input[j],input[i],value);plusq(result[j],result[i],value);
        }
    }
    return result;
}

int linear_height(W value) {return c2(value)-c2(W{}-value);}

void exact_output_check(W output,const QT& value,int columns) {
    ZT unused;
    QT residual;
    for(auto& [word,row]:value) {
        assert(pop(word)==4&&int(row.size())==columns);
        W weight{};FOR_MASK(word,a)weight=weight+w[a];assert((weight==output-W{0,0,2,0}));
        contraction(word,[&](M changed,int coefficient){plusq(residual[changed],row,coefficient);});
        for(int simple=0;simple<4;++simple) {
            S raised;power(word,E[simple],1+(simple==2?2:0),1,raised);
            for(auto [changed,coefficient]:raised)if(coefficient)
                plusq(residual[changed|(M(simple+1)<<60)],row,coefficient);
        }
    }
    clean(residual);assert(residual.empty());
}

int main(int argc,char** argv) {
    assert(argc==4);startq();
    ifstream input(argv[1]);ofstream all(argv[2]),selected(argv[3]);assert(input&&all&&selected);
    set<W> requested={{0,0,0,6},{0,0,0,8},{0,0,1,5},{0,0,2,4},{0,1,0,4},
                      {1,0,1,4},{1,0,1,5},{1,1,0,4},{2,0,0,4},{2,0,0,6}};
    all<<requested.size()<<'\n';selected<<requested.size()<<'\n';
    int types_count;input>>types_count;assert(types_count==190);
    for(int index=0;index<types_count;++index) {
        W lambda;for(int& x:lambda)input>>x;
        int dim,copies;long long rows;ZZ denominator;input>>dim>>copies>>rows>>denominator;
        bool wanted=requested.count(lambda);QT remaining[52];
        for(long long i=0;i<rows;++i) {
            int mark;M word;input>>mark>>word;VR numerator(dim);for(auto& x:numerator)input>>x;
            if(!wanted)continue;
            VQ row;for(auto& x:numerator)row.push_back(QQ(x)/denominator);
            for(int a=0;a<52;++a)if(B[a][mark])plusq(remaining[a][word],row,B[a][mark]);
        }
        assert(input);if(!wanted)continue;
        for(auto& value:remaining)clean(value);
        vector<int> colours(52);iota(colours.begin(),colours.end(),0);
        stable_sort(colours.begin(),colours.end(),[](int a,int b){return linear_height(w[a])>linear_height(w[b]);});
        vector<W> outputs;
        for(int a:colours)if(dom(lambda+w[a])&&find(outputs.begin(),outputs.end(),lambda+w[a])==outputs.end())
            outputs.push_back(lambda+w[a]);
        vector<pair<W,pair<int,QT>>> factors;
        bool found_selected=false;
        for(W mu:outputs) {
            Cq coupled(lambda,mu);if(!coupled.nc)continue;
            int count=coupled.nc;vector<int> top;QT component[52];
            for(int a:colours)if(lambda+w[a]==mu){top.push_back(a);component[a]=move(remaining[a]);remaining[a].clear();}
            MQ gram(count,VQ(count));
            for(int a:top)for(int b:top)if(B[a][rev[b]])
                for(int i=0;i<count;++i)plusq(gram[i],coupled.s[b],B[a][rev[b]]*conjsign[b]*coupled.s[a][i]);
            MQ inverse=invert_gram(gram);QT factor;
            for(int a:top) {
                VQ coefficients(count);
                for(int i=0;i<count;++i)plusq(coefficients,inverse[i],coupled.s[a][i]);
                for(auto& [word,row]:component[a])for(int i=0;i<count;++i)if(coefficients[i]!=0)
                    plusq(factor[word],row,coefficients[i],count*dim,i*dim);
            }
            clean(factor);exact_output_check(mu,factor,count*dim);
            // Verify every top coordinate in the full contravariant Gram,
            // including the complete multi-dimensional zero-weight space.
            for(int a:top) {
                VQ coefficients(count);
                for(int b:top)if(B[a][rev[b]])plusq(coefficients,coupled.s[b],B[a][rev[b]]*conjsign[b]);
                QT residual=component[a];
                for(auto& [word,row]:factor) {
                    auto& value=residual[word];if(value.empty())value.resize(dim);
                    for(int i=0;i<count;++i)for(int j=0;j<dim;++j)value[j]-=coefficients[i]*row[i*dim+j];
                }
                clean(residual);assert(residual.empty());
            }
            for(int a:colours) {
                if(linear_height(lambda+w[a])>=linear_height(mu))continue;
                int divisor=c2(mu)-c2(lambda+w[a]);if(divisor<=0)continue;
                for(int root=0;root<24;++root)for(auto [previous,value]:Lie[pos[root]][a])
                    exciteq(component[a],component[previous],QQ(value*D[pos[root]][neg[root]])/divisor,neg[root]);
                clean(component[a]);
                for(auto& [word,row]:component[a])plusq(remaining[a][word],row,-1);
                clean(remaining[a]);
            }
            if(mu==W{1,0,0,6}) {
                assert(count==1);found_selected=true;
                for(int x:lambda)selected<<x<<' ';selected<<dim<<' '<<copies<<' '<<factor.size()<<'\n';
                vector<M> keys;for(auto& [word,row]:factor)keys.push_back(word);sort(keys.begin(),keys.end());
                for(M word:keys){selected<<word;for(auto& x:factor.at(word))selected<<' '<<x;selected<<'\n';}
            }
            factors.push_back({mu,{count,move(factor)}});
        }
        assert(found_selected);
        for(auto& residual:remaining){clean(residual);assert(residual.empty());}
        for(int x:lambda)all<<x<<' ';all<<dim<<' '<<copies<<' '<<factors.size()<<'\n';
        for(auto& entry:factors) {
            for(int x:entry.first)all<<x<<' ';all<<entry.second.first<<' '<<entry.second.second.size()<<'\n';
            vector<M> keys;for(auto& [word,row]:entry.second.second)keys.push_back(word);sort(keys.begin(),keys.end());
            for(M word:keys){all<<word;for(auto& x:entry.second.second.at(word))all<<' '<<x;all<<'\n';}
        }
        cerr<<"all_output_coefficients_matched "<<str(lambda)<<" "<<dim<<" "<<factors.size()<<endl;
    }
    assert(all&&selected);
}
