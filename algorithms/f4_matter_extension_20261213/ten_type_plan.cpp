// Exact size planning for the complete S_(222) tensor exterior-cube route.
#include "../f4_seventh_extension_20261212/core.h"
#include "../f4_seventh_extension_20261212/big.h"
#include "../f4_seventh_extension_20261212/exactscalar.h"
int main(){
    startq();
    vector<W> requested={{0,0,0,6},{0,0,0,8},{0,0,1,5},{0,0,2,4},{0,1,0,4},
                         {1,0,1,4},{1,0,1,5},{1,1,0,4},{2,0,0,4},{2,0,0,6}};
    for(W target:requested){
        long long raw=0;int highest=0,largest=0,used=0;
        for(auto type:types){
            auto found=weights.find(target-type.wt);if(found==weights.end())continue;
            auto& words=found->second;raw+=words.size()*type.copies;
            largest=max(largest,int(words.size()));
            auto kernel=kq(words,type.wt);int count=kernel.empty()?0:kernel[0].size();
            if(count){highest+=count*type.copies;++used;}
        }
        cout<<str(target)<<" "<<raw<<" "<<highest<<" "<<largest<<" "<<used<<endl;
    }
}
