// Exact character sizes for extending the complete spectator construction.
// These are planning dimensions, never ranks of the missing native maps.
#include "../f4_seventh_extension_20261212/core.h"
#include "../f4_seventh_extension_20261212/big.h"
#include "../f4_seventh_extension_20261212/exactscalar.h"

map<W,int> regular_orbit(W target) {
    for(int& x:target)++x;map<W,int> signs;signs[target]=1;vector<W> queue={target};
    for(size_t p=0;p<queue.size();++p)for(int simple=0;simple<4;++simple) {
        W next=queue[p];for(int j=0;j<4;++j)next[j]-=queue[p][simple]*w[E[simple]][j];
        auto found=signs.find(next);
        if(found==signs.end()){signs[next]=-signs.at(queue[p]);queue.push_back(next);}
        else assert(found->second==-signs.at(queue[p]));
    }
    assert(signs.size()==1152);return signs;
}

int main(int argc,char** argv) {
    assert(argc==2);startq();map<W,int> cubes,pairs,last,fours;
    for(auto& [weight,words]:weights)cubes[weight]=words.size();
    weights.clear();wed(2,0,{},0);for(auto& [weight,words]:weights)pairs[weight]=words.size();
    for(int a=0;a<52;++a)for(auto& [weight,count]:pairs)last[w[a]+weight]+=count;
    weights.clear();wed(4,0,{},0);for(auto& [weight,words]:weights)fours[weight]=words.size();
    ifstream input(argv[1]);int count;input>>count;assert(input&&count==190);
    struct Output {long long scalar_columns=0,variables=0;int input_types=0,couplings=0;};map<W,Output> outputs;
    long long raw_all=0,highest_all=0,raw_active=0,highest_active=0,active_scalar=0;int active=0,columns=0;
    for(int i=0;i<count;++i) {
        W target;for(int& x:target)input>>x;int scalar,ghost;input>>scalar>>ghost;assert(input);
        auto orbit=regular_orbit(target);long long raw=0,highest=0;int largest=0,used=0,max_couplings=0;
        for(auto type:types) {
            int raw_count=cubes[target-type.wt];raw+=raw_count*type.copies;largest=max(largest,raw_count);
            int multiplicity=0;W shifted=type.wt;for(int& x:shifted)++x;
            for(auto& [point,sign]:orbit) {
                auto found=cubes.find(point-shifted);if(found!=cubes.end())multiplicity+=sign*found->second;
            }
            assert(multiplicity>=0);highest+=multiplicity*type.copies;
            if(multiplicity)++used;max_couplings=max(max_couplings,multiplicity);
        }
        assert(highest>=scalar);raw_all+=raw;highest_all+=highest;
        cout<<"input "<<str(target)<<' '<<scalar<<' '<<ghost<<' '<<raw<<' '<<highest<<' '<<largest<<' '<<used<<' '<<max_couplings<<'\n';
        if(ghost) {
            ++active;raw_active+=raw;highest_active+=highest;active_scalar+=scalar;columns+=scalar*ghost;
            for(W output:next_weights(target)) {
                Cq coupled(target,output);if(!coupled.nc)continue;
                auto& value=outputs[output];++value.input_types;value.couplings+=coupled.nc;
                value.scalar_columns+=scalar*coupled.nc;value.variables+=scalar*ghost;
            }
        }
    }
    assert(active==97&&columns==30112);
    for(auto& [output,value]:outputs) {
        long long rows=0;for(auto type:types)rows+=type.copies*last[output-type.wt];
        cout<<"output "<<str(output)<<' '<<value.input_types<<' '<<value.couplings<<' '<<value.scalar_columns<<' '
            <<value.variables<<' '<<rows<<' '<<fours[output-W{0,0,2,0}]<<'\n';
    }
    cout<<"totals all_input_types "<<count<<" raw_seeds "<<raw_all<<" highest_columns "<<highest_all
        <<" active_types "<<active<<" active_raw_seeds "<<raw_active<<" active_highest_columns "<<highest_active
        <<" active_scalar_copies "<<active_scalar<<" original_variables "<<columns<<" possible_output_types "<<outputs.size()<<'\n';
}
