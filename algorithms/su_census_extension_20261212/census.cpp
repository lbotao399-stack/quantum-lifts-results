#include "map.hpp"
#include <sys/resource.h>
long rss(){rusage r;getrusage(RUSAGE_SELF,&r);return r.ru_maxrss;}
void vec(const vector<int>&a){
 cout<<'[';for(int i=0;i<int(a.size());i++)cout<<(i?",":"")<<a[i];cout<<']';
}
void census(Module&C,string name){
 int top=-1;if(name.find(':')!=string::npos){top=stoi(name.substr(name.find(':')+1));name.resize(name.find(':'));}
 S W;for(auto a:name)W+=char(a>='a'?a-'a'+10:a-'0');int q=sum(W);
 Module T(0); Chain a; Receipt prev;
 cout<<"{\"n\":"<<C.g.n<<",\"diagram\":\""<<name<<"\",\"p\":"<<prime<<",\"differentials\":[";
 int total=0;
 for(int y=1;y<=(top<0?q+1:q-1);y++){
  Chain b(C,T,W,y);
  cerr<<show(W)<<" y "<<y<<" dim "<<b.d<<" peak "<<C.peak<<" "<<T.peak<<" MiB "<<rss()/1024<<" cpu "<<clock()<<" "<<flush;
  Mat op=differential(C,T,W,a,b);
  cerr<<"D "<<clock()<<" "<<flush;
  vector<int> id(a.d);for(int s:prev.rows)id[s]=1;
  vector<int> left;for(int j=0;j<a.d;j++)if(!id[j])left.push_back(j);
  if(left.size()!=id.size()){
   for(int i=0;i<b.d;i++)for(int j=0;j<int(left.size());j++)op.v[(size_t)i*left.size()+j]=op(i,left[j]);
   op.c=left.size();op.v.resize((size_t)op.r*op.c);
  }
  Receipt rc=rref(op,false);for(auto&j:rc.cols)j=left[j];
  int h=a.d-rc.rows.size()-prev.rows.size();
  assert(h>=0);total+=h;
  if(y>1)cout<<',';
  cout<<"{\"Y\":"<<y-1<<",\"source\":"<<a.d<<",\"target\":"<<b.d<<",\"rank\":"<<rc.rows.size()<<",\"h\":"<<h<<",\"det\":"<<rc.det<<",\"rows\":";
  vec(rc.rows);cout<<",\"cols\":";vec(rc.cols);cout<<'}'<<flush;
  cerr<<" rank "<<rc.rows.size()<<" H("<<y-1<<") "<<h<<" total "<<total<<" time "<<clock()<<"\n";
  a=move(b);prev=move(rc);
 }
 if(top>=0){
  assert(W.front()>=C.g.n);
  int h=a.d-prev.rows.size()-top;assert(h>=0);
  cout<<",{\"Y\":"<<q-1<<",\"source\":"<<a.d<<",\"target\":"<<top<<",\"rank\":"<<top<<",\"h\":"<<h<<",\"maximal\":true}";
  cout<<",{\"Y\":"<<q<<",\"source\":"<<top<<",\"target\":0,\"rank\":0,\"h\":0,\"maximal\":true}";
  total+=h;
 }
 cout<<"]}"<<endl;
 cerr<<name<<" completed "<<total<<" "<<clock()<<"\n";
}
int main(int argc,char**argv){
 if(argc<4)return 2;
 init_field(stoi(argv[1]));int n=stoi(argv[2]);assert(n==3||n==4);
 Module C(n);
 for(int i=3;i<argc;i++)census(C,argv[i]);
}