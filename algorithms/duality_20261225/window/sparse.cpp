#include "field.hpp"
#include <iostream>
#include <map>
#include <set>


// Work on the sparsest rows until the remaining block is dense enough
// for the exact, centred-byte field kernel used by the split calculation.
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int m,n;
    assert(cin>>P>>m>>n);
    assert(P==251||P==239);
    vector<map<int,int>> rows(m);
    vector<set<int>> cols(n);
    auto setval=[&](int i,int j,int x){
        if(!x){
            rows[i].erase(j);
            cols[j].erase(i);
        }else{
            rows[i][j]=x;
            cols[j].insert(i);
        }
    };
    set<pair<int,int>> W;
    for(int i=0;i<m;i++){
        int k;
        assert(cin>>k);
        for(int a=0;a<k;a++){
            int j,b;
            assert(cin>>j>>b);
            assert(j>=0&&j<n&&!rows[i].count(j));
            setval(i,j,centre(b));
        }
        assert(rows[i].size()==size_t(k));
        if(k) W.insert({k,i});
    }
    int r=0;
    while(!W.empty()&&W.begin()->first<=8){
        auto [h,i]=*W.begin();
        int j=-1;
        for(auto [x,a]:rows[i])
           if(j<0 || cols[j].size()>cols[x].size())j=x;
        assert(j>=0);
        W.erase(W.begin());
        int z=inv(rows[i][j]);
        for(auto [x,a]:rows[i])cols[x].erase(i);
        while(cols[j].size()){
            int l=*cols[j].begin();
            W.erase({int(rows[l].size()),l});
            int f=centre(z*rows[l][j]);
            for(auto [x,a]:rows[i]){
                int b=centre(rows[l][x]-f*a);
                setval(l,x,b);
            }
            if(rows[l].size())W.insert({int(rows[l].size()),l});
        }
        rows[i].clear();r++;
    }
    vector<int> perm(n,-1);
    int q=0;
    for(int j=0;j<n;j++)if(!cols[j].empty())perm[j]=q++;

    if(q){
        Mat A(W.size(),q);
        int i=0;
        for(auto [size,idx]:W){
            for(auto [x,b]:rows[idx])A[i][perm[x]]=b;
            i++;
        }
        rows.clear();
        cols.clear();
        r+=Factor(std::move(A)).r;
    }
    cout<<r<<endl;
}
