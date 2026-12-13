// Literal characteristic-zero verification of all simultaneous map coordinates.
// It forms no output component from the input by a projection operation.
#include "../../f4_seventh_extension_20261212/core.h"
#include <gmpxx.h>
using Q=mpq_class;
using V=vector<Q>;
using Tensor=Dict<V>;
using Family=array<Tensor,52>;
struct Pack{int dim;vector<M>pivots;Tensor rows;};
struct Coupling{W mu;int d,off;array<vector<int>,52>top;Pack*target;};
struct Task{W lambda;int width;vector<Coupling>couplings;vector<V>solution;};
map<W,Pack>targets,sources;
vector<Task>tasks;
string label(W w){string s;for(int i=0;i<4;++i)s+=(i?"_":"")+to_string(w[i]);return s;}
Q readq(istream& input){Q q;input>>q;assert(input);q.canonicalize();return q;}
void add(Tensor& output,M word,const V& row,int coefficient,int width){
 if(!coefficient)return;auto& result=output[word];if(result.empty())result.resize(width);
 assert(int(result.size())==width&&int(row.size())==width);
 for(int i=0;i<width;++i)if(row[i]!=0)result[i]+=coefficient*row[i];
}
void scaled(Tensor& output,M word,const V& row,const Q& coefficient,int width){
 if(coefficient==0)return;auto& result=output[word];if(result.empty())result.resize(width);
 for(int i=0;i<width;++i)if(row[i]!=0)result[i]+=coefficient*row[i];
}
void cleanup(Tensor& data){for(auto it=data.begin();it!=data.end();)if(all_of(it->second.begin(),it->second.end(),[](const Q& q){return q==0;}))it=data.erase(it);else ++it;}
void readpack(const string& path,map<W,Pack>& output,bool pivot){
 ifstream input(path);int n;input>>n;assert(input);
 for(int item=0;item<n;++item){W w;for(int& x:w)input>>x;Pack p;int count;input>>p.dim>>count;
   if(pivot){p.pivots.resize(p.dim);for(auto& x:p.pivots)input>>x;}
   for(int row=0;row<count;++row){M word;input>>word;V v(p.dim);for(auto& x:v)x=readq(input);p.rows[word]=move(v);}
   if(pivot)for(int i=0;i<p.dim;++i)for(int j=0;j<p.dim;++j)assert(p.rows.at(p.pivots[i])[j]==int(i==j));
   output.emplace(w,move(p));
 }
 assert(input);
}
void setup(){
 init();ifstream extra("casimir.dat");for(auto& r:H)for(int& x:r)extra>>x;for(int i=0;i<52;++i)extra>>rev[i]>>conjsign[i];assert(extra);
 readpack("target-rational.dat",targets,true);readpack("source-rational.dat",sources,false);
 ifstream input("couplings.dat");int count;input>>count;assert(count==97);
 for(int item=0;item<count;++item){Task task;for(int& x:task.lambda)input>>x;int number;input>>number>>task.width;int offset=0;
   for(int index=0;index<number;++index){Coupling c;for(int& x:c.mu)input>>x;input>>c.d;c.off=offset;c.target=&targets.at(c.mu);offset+=c.d*c.target->dim;
     int skip;for(int i=0;i<c.d;++i)input>>skip;
     int rows;input>>rows;array<vector<int>,52> seed;for(auto& v:seed)v.resize(c.d);
     for(int r=0;r<rows;++r){int colour;input>>colour;for(int& x:seed[colour])input>>x;}
     for(int a=0;a<52;++a){c.top[a].resize(c.d);for(int b=0;b<52;++b)for(int r=0;r<c.d;++r)c.top[a][r]+=B[a][rev[b]]*conjsign[b]*seed[b][r];}
     task.couplings.push_back(move(c));
   }
   assert(offset==task.width);tasks.push_back(move(task));
 }
 ifstream solutions("map-rational.dat");int n;solutions>>n;assert(n==count);
 for(auto& task:tasks){W w;for(int& x:w)solutions>>x;int width,rhs;solutions>>width>>rhs;
   assert(w==task.lambda&&width==task.width&&rhs==sources.at(w).dim);
   task.solution.resize(width,V(rhs));for(auto& row:task.solution)for(auto& q:row)q=readq(solutions);
 }
 assert(input&&solutions);
}
Family original(Pack& source){
 Family output;output[18]=source.rows;array<int,52>done{};done[18]=2;
 function<void(int)>fill=[&](int a){if(done[a]==2)return;assert(done[a]!=1);done[a]=1;
   if(den[a]>0){
     for(int k=0;k<24;++k){int e=pos[k],f=neg[k];for(auto[b,v]:Lie[f][a]){
       fill(b);for(auto&[word,row]:output[b])raising(word,e,[&](M target,int sign){add(output[a],target,row,D[e][f]*v*sign,source.dim);});
     }}
     for(auto&[word,row]:output[a])for(auto& q:row)q/=den[a];
   }
   cleanup(output[a]);done[a]=2;
 };
 for(int a=0;a<52;++a)fill(a);return output;
}
uint64_t check(Task& task){
 int rhs=sources.at(task.lambda).dim;Family recovered;
 for(auto& c:task.couplings)for(int r=0;r<c.d;++r){
   Tensor seed;
   for(auto&[word,row]:c.target->rows)for(int t=0;t<c.target->dim;++t)if(row[t]!=0)
     scaled(seed,word,task.solution[c.off+r*c.target->dim+t],row[t],rhs);
   cleanup(seed);if(seed.empty())continue;
   Family layer;array<int,52>done{};
   function<void(int)>fill=[&](int a){if(done[a]==2)return;assert(done[a]!=1);done[a]=1;W weight=task.lambda+w[a];
     if(weight==c.mu){for(auto&[word,row]:seed)add(layer[a],word,row,c.top[a][r],rhs);}
     else{int denominator=c2(c.mu)-c2(weight);if(denominator>0){
       for(int k=0;k<24;++k){int e=pos[k],f=neg[k];for(auto[j,value]:Lie[e][a]){
         fill(j);for(auto&[word,row]:layer[j])raising(word,f,[&](M target,int sign){add(layer[a],target,row,D[e][f]*value*sign,rhs);});
       }}
       for(auto&[word,row]:layer[a])for(auto& q:row)q/=denominator;
     }}
     cleanup(layer[a]);done[a]=2;
   };
   for(int a=0;a<52;++a){fill(a);for(auto&[word,row]:layer[a])add(recovered[a],word,row,1,rhs);}
 }
 Family expected=original(sources.at(task.lambda));uint64_t checked=0;
 for(int a=0;a<52;++a){
   for(auto&[word,row]:expected[a])add(recovered[a],word,row,-1,rhs);
   checked+=uint64_t(recovered[a].size())*rhs;
   for(auto&[word,row]:recovered[a])for(auto& q:row)if(q!=0){cerr<<label(task.lambda)<<" "<<a<<" "<<word<<" "<<q<<endl;assert(false);}
 }
 return checked;
}
int main(){setup();uint64_t total=0;int columns=0;
 for(auto& task:tasks){auto count=check(task);total+=count;columns+=sources.at(task.lambda).dim;cout<<label(task.lambda)<<" "<<task.width<<" "<<sources.at(task.lambda).dim<<" "<<count<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;}
 cout<<"PASSED "<<tasks.size()<<" "<<columns<<" "<<total<<endl;
}
