// Reuse only the published complete native five-ghost seed equations.
#define main inherited_mix_main
#include "../f4_seventh_extension_20261212/mix.cpp"
#undef main

int main(int argc,char**argv){
  assert(argc==3);
  P=atoi(argv[1]);init();extra();
  ifstream in(argv[2]);assert(in);
  in>>columns;assert(columns>0);
  int a;M m;
  while(in>>a>>m){
    assert((a==9||a==17)&&pop(m)==5);
    Row v(columns);for(int&x:v)in>>x;
    assert(in && !tower[a].count(m));tower[a][m]=v;
  }
  for(int i=0;i<52;i++)fillup(i);
  // Both expressions retain all native rows. The first uses the dual
  // coordinate identity; the second contracts the original metric.
  Tensor direct,metric;
  for(int i=0;i<52;i++)for(auto&[m,v]:tower[i]){
    if(m&bit(i))row_ax(direct[m^bit(i)],v,sg(m,i),columns);
    for(auto[j,d]:du[i])FOR_MASK(m,k)if(B[j][k])
      row_ax(metric[m^bit(k)],v,d*B[j][k]*sg(m,k),columns);
  }
  for(auto&[m,v]:metric)modrow(v);
  for(auto&[m,v]:direct){
    modrow(v);
    Row w=metric.count(m)?metric[m]:Row(columns);
    for(int j=0;j<columns;j++)assert(red(2*v[j]-w[j])==0);
  }
  for(auto&[m,v]:metric)if(!direct.count(m))
    for(auto x:v)assert(x==0);
  vector<M> keys;for(auto&[m,v]:direct)
    if(any_of(v.begin(),v.end(),[](int x){return x!=0;}))keys.push_back(m);
  sort(keys.begin(),keys.end());
  cout<<keys.size()<<'\n';
  for(auto m:keys){cout<<m;for(auto x:direct[m])cout<<" "<<x;cout<<'\n';}
}
