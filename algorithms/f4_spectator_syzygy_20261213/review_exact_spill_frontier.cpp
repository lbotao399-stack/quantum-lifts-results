// Independent direct integer DAG recurrence versus the sorted-run frontier.
#include "exact_spill_frontier.h"
#include <iostream>
#include <random>

int main(){
 using Z=mpz_class;using Key=ExactSpillFrontier::Key;
 using V=std::array<Z,5>;
 constexpr int H=8,N=41;
 std::mt19937_64 gen(20261218);
 size_t checks=0,spills=0,merges=0,records=0,visits=0;
 for(int trial=0;trial<8;trial++){
  struct Edge{int h,i,c;};
  std::vector<Edge> edge[H+1][N];
  V direct[H+1][N];
  for(int h=0;h<=H;h++)for(int i=0;i<N;i++){
   if(h==0){for(int j=0;j<5;j++)direct[h][i][j]=int(gen()%31)-15;continue;}
   for(int k=0;k<7;k++){
    int l=gen()%h,m=gen()%N,c=int(gen()%17)-8;
    edge[h][i].push_back({l,m,c});
    for(int j=0;j<5;j++)direct[h][i][j]+=c*direct[l][m][j];
   }
  }
  struct Term{int h,i;Z c;};std::vector<Term> input;
  V expected{};
  auto add=[&](int h,int i,const Z& c){
   input.push_back({h,i,c});for(int j=0;j<5;j++)expected[j]+=c*direct[h][i][j];
  };
  for(int k=0;k<1700;k++){
   int h=gen()%(H+1),i=gen()%N;
   Z c=static_cast<unsigned long>(gen());c<<=(gen()%400);
   c+=static_cast<unsigned long>(gen());if(gen()&1)c=-c;
   add(h,i,c);
   if(k%7==0)add(h,i,-c); // exact cancellation even across run boundaries
  }
  for(size_t cap:{size_t(7),size_t(23),size_t(113),size_t(100000)}){
   ExactSpillFrontier f(cap);
   auto key=[](int i)->Key{return {static_cast<unsigned long long>(i/5),static_cast<unsigned long long>(i%5)};};
   for(const auto& t:input)f.add(t.h,key(t.i),t.c);
   V actual{};long long prev=H+1;Key last{};
   f.drain([&](long long h,const Key& k,const Z& c){
    assert(h<=prev&&(h<prev||last<k));prev=h;last=k;
    int i=int(5*k[0]+k[1]);assert(i>=0&&i<N);++visits;
    if(h==0){for(int j=0;j<5;j++)actual[j]+=c*direct[0][i][j];}
    else for(auto e:edge[h][i])f.add(e.h,key(e.i),c*e.c);
   });
   for(int j=0;j<5;j++){assert(expected[j]==actual[j]);++checks;}
   assert(f.peak<=cap&&f.pending==0);
   spills+=f.spills;merges+=f.merges;records+=f.written;
  }
 }
 assert(checks==160&&merges>0);
 std::cout<<"EXACT_SPILL_CONTROL_OK "<<checks<<" SPILLS "<<spills<<" MERGES "<<merges<<" RECORDS "<<records<<" VISITS "<<visits<<"\n";
}
