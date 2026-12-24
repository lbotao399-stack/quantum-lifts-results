// Reconstruct the exact scalar bases in the original kernel coordinates.
#include "../f4_seventh_extension_20261212/core.h"
#include "../f4_seventh_extension_20261212/big.h"
#include "../f4_seventh_extension_20261212/exactscalar.h"
int main(){
  startq();
  for(auto t:types){
    auto x=sq(t);
    for(int i=0;i<4;i++){
      vector<M> keys;for(auto&[m,v]:x[i])keys.push_back(m);
      sort(keys.begin(),keys.end());
      for(auto m:keys){
        cout<<str(t.wt)<<" "<<i<<" "<<m;
        for(auto&v:x[i][m])cout<<" "<<v;
        cout<<'\n';
      }
    }
  }
}
