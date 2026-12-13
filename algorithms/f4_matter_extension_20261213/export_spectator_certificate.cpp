// Export complete immutable coefficient data for the finished scalar types.
#include "../f4_seventh_extension_20261212/core.h"
#include "../f4_seventh_extension_20261212/big.h"
#include "../f4_seventh_extension_20261212/exactscalar.h"
#include <filesystem>

int main(int argc,char** argv) {
    assert(argc==3);startq();string work=argv[1],output=argv[2];filesystem::create_directories(output);
    ofstream extremals(output+"/exterior-extremals.txt");extremals<<7<<'\n';
    for(int degree:{2,3})for(auto& value:(degree==2?q2:q3)) {
        extremals<<degree;for(int x:value.wt)extremals<<' '<<x;
        extremals<<' '<<value.norm<<' '<<value.lo.size()<<' '<<value.hi.size()<<'\n';
        for(auto [word,coefficient]:value.lo)extremals<<word<<' '<<coefficient<<'\n';
        for(auto [word,coefficient]:value.hi)extremals<<word<<' '<<coefficient<<'\n';
    }
    assert(extremals);ofstream spectator(output+"/complete-spectator-basis.txt");spectator<<types.size()<<' '<<202<<'\n';
    long long spectator_rows=0;
    for(int index=0;index<int(types.size());++index) {
        Type type=types[index];auto basis=sq(type);
        spectator<<index;for(int x:type.wt)spectator<<' '<<x;spectator<<' '<<type.copies<<'\n';
        for(int branch=0;branch<5;++branch) {
            spectator<<branch<<' '<<basis[branch].size()<<'\n';vector<M> words;
            for(auto& [word,row]:basis[branch])words.push_back(word);sort(words.begin(),words.end());
            for(M word:words){spectator<<word;for(auto& value:basis[branch].at(word))spectator<<' '<<value;spectator<<'\n';}
            spectator_rows+=words.size();
        }
    }
    assert(spectator);
    for(W target:vector<W>{{0,0,0,6},{0,0,0,8},{0,0,1,5},{0,0,2,4}}) {
        ifstream plan(work+"/"+str(target)+"/plans.txt");int count,width,copies;plan>>count>>width>>copies;assert(plan);
        ofstream seeds(output+"/highest-seeds-"+str(target)+".txt");seeds<<types.size()<<' '<<width<<' '<<copies<<'\n';
        int offset=0,plan_index=0;long long word_count=0;
        for(int index=0;index<int(types.size());++index) {
            Type type=types[index];auto& words=weights[target-type.wt];auto kernel=kq(words,type.wt);
            int couplings=kernel.empty()?0:kernel[0].size();
            seeds<<index;for(int x:type.wt)seeds<<' '<<x;
            seeds<<' '<<type.copies<<' '<<words.size()<<' '<<couplings<<' '<<offset<<' '<<couplings*type.copies<<'\n';
            for(int i=0;i<int(words.size());++i) {
                seeds<<words[i];for(auto& value:kernel[i])seeds<<' '<<value;seeds<<'\n';
            }
            if(couplings) {
                int original_index,original_copies,original_couplings,original_offset,original_width;string label;
                plan>>original_index>>label>>original_copies>>original_couplings>>original_offset>>original_width;
                assert(plan&&original_index==plan_index&&label==str(type.wt)&&original_copies==type.copies&&
                       original_couplings==couplings&&original_offset==offset&&original_width==couplings*type.copies);
                ++plan_index;offset+=couplings*type.copies;
            }
            word_count+=words.size();
        }
        assert(seeds&&offset==width&&plan_index==count);string extra;assert(!(plan>>extra));
        cout<<"complete_highest_dictionary "<<str(target)<<' '<<copies<<' '<<width<<' '<<word_count<<'\n';
    }
    cout<<"complete_native_spectator_basis types "<<types.size()<<" copies 202 rows "<<spectator_rows<<'\n';
}
