// Complete modular rank from a literal Ward kernel and all original rows.
// The scalar null basis is full: no cochain projector or omitted direction.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
using R=vector<uint32_t>;
U power(U x,U k,U p){U a=1;for(;k;k>>=1,x=x*x%p)if(k&1)a=a*x%p;return a;}
int main(int argc,char**argv){
 assert(argc==4);ifstream in(argv[1]),ker(argv[2]);assert(in&&ker);
 int nr,nc,t,split=stoi(argv[3]),wr,wn;U p,updates;
 in>>nr>>nc>>t>>p;ker>>wr>>wn>>updates;
 assert(in&&ker&&nc>=5&&0<=split&&split<=nr&&wn==split&&p>2&&p<1000000000);
 int n=nc-5,s=n-wr,k=s+5;
 assert(wr>=0&&s>=0);
 vector<int> free(s);
 for(int j=0;j<s;j++){ker>>free[j];assert(ker&&free[j]>=0&&free[j]<n&&(j==0||free[j]>free[j-1]));}
 vector<R> W(n,R(s));
 for(auto&r:W)for(auto&x:r){ker>>x;assert(ker&&x<p);}
 string extra;assert(!(ker>>extra));
 for(int i=0;i<s;i++)for(int j=0;j<s;j++)assert(W[free[i]][j]==uint32_t(i==j));
 vector<R> piv(k);int mr=0;U wardchecks=0,matterchecks=0;
 for(int i=0;i<nr;i++){
  int count,last=-1;in>>count;assert(in&&count>=0);R z(k);
  for(int a=0;a<count;a++){
   int j;U x;in>>j>>x;assert(in&&last<j&&j<nc&&0<x&&x<p);last=j;
   if(j<n){for(int l=0;l<s;l++)z[l]=(U(z[l])+x*W[j][l])%p;}
   else{assert(i>=split);z[s+j-n]=x;}
  }
  if(i<split){for(auto x:z)assert(x==0);wardchecks+=s;}
  else{
   matterchecks+=k;
   for(int j=0;j<k;j++)if(z[j]){
    if(piv[j].empty()){
     U inv=power(z[j],p-2,p);assert(inv*z[j]%p==1);
     for(int l=j;l<k;l++)z[l]=U(z[l])*inv%p;
     piv[j]=move(z);mr++;break;
    }
    U a=z[j];for(int l=j;l<k;l++)z[l]=(U(z[l])+p-a*piv[j][l]%p)%p;
   }
  }
 }
 assert(!(in>>extra));
 cout<<wr+mr<<" "<<nr<<" "<<updates<<" "<<wr<<" "<<mr<<" "<<wardchecks<<" "<<matterchecks<<"\n";
}
