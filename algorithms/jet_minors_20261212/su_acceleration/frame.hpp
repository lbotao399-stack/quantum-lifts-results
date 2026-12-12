#pragma once
#include "sector.hpp"
#include <memory>
// Dense scalar products modulo 251. Each update has nonnegative terms.
struct Echelon{
 int size;
 vector<vector<byte1>> rows;
 vector<int> piv;
 vector<int> witness;int det=1;
 Echelon(int n):size(n),rows(n){assert(prime==251&&n<10000);}
 bool insert(vector<int>&v,int tag){
   for(int i=0;i<size;i++){
     int c=v[i]%251;if(!c)continue;
     if(rows[i].empty()){
       int s=inv(c);auto&u=rows[i];u.resize(size);
       for(int j=i;j<size;j++)u[j]=((v[j]%251)*s)%251;
       det=red(det*c);piv.push_back(i);witness.push_back(tag);return true;
     }
     int* __restrict__ x=v.data();
     const byte1* __restrict__ y=rows[i].data();
     for(int j=i;j<size;j++)x[j]+=(251-c)*y[j];
   }
   return false;
 }
};
struct Matrix{
 int a[3][3]{};
 Matrix mul(const Matrix&y)const{
  Matrix z{};
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)z.a[i][j]=(a[i][0]*y.a[0][j]+a[i][1]*y.a[1][j]+a[i][2]*y.a[2][j])%251;
  return z;
 }
 int trace()const{return (a[0][0]+a[1][1]+a[2][2])%251;}
};
struct Frame {
 using Vec=array<int,3>;
 uint64_t seed;
 int n,t,f;
 Vec u[8],v[8];
 int rand(){seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;return seed%251;}
 Vec vec(){return {rand(),rand(),rand()};}
 short table[40][8][8][2];
 int pure[40];
 int slot[128]{},type[128]{};
 int reps[8],starts[8],r;
 struct Perm {int s;byte1 a[8];};
 vector<Perm> perms;
 struct Recipe {
   int odd_count=0,pure_count=0,reverse_sign=1;
   byte1 a[8],b[8],w[8],c[3];
 };
 vector<Recipe> recipes;
 void permutations(int i,Perm p){
   if(i==r){perms.push_back(p);return;}
   int j=starts[i],k=j+reps[i];int sign=p.s;
   do{
    p.s=sign;
    for(int a=j;a<k;a++)for(int b=a+1;b<k;b++)if(p.a[a]>p.a[b])p.s=-p.s;
    permutations(i+1,p);
   }while(next_permutation(p.a+j,p.a+k));
 }
 void init(const Sector&s,const Word&content,const vector<int>&indices){
   n=s.c.y;t=s.c.t;f=n-t;assert(f<=7&&t<=3&&f>0);r=0;
   int a=0,b=0;for(int i=0;i<n;i++){
    int k=content[i];
    if(odd(k)){
      if(!i||k!=content[i-1]){starts[r]=a;reps[r++]=0;slot[k]=a;}
      reps[r-1]++;a++;
    }else if(!i||k!=content[i-1]){type[k]=++b;}
   }
   Perm p{};p.s=1;iota(p.a,p.a+8,0);perms.clear();permutations(0,p);
   recipes.clear();recipes.reserve(indices.size());
   for(int i:indices){
    const Word&w=s.words[i];Recipe h;int order[12],used[8]{},sign=1;
    for(int j=0;j<n;j++)if(odd(w[j])){
      int l=slot[w[j]&127];order[j]=l+used[l]++;
      for(int k=0;k<j;k++)if(odd(w[k])&&order[k]>order[j])sign=-sign;
    }
    for(int j=0;j<n;){
     int l=j,z=-1;do{if(odd(w[j]))z=j;j++;}while(!(w[j-1]&128));
     if(z<0){
      int id=0;for(int k=l;k<j;k++)id=3*id+type[w[k]&127];
      h.c[h.pure_count++]=id;
     }else{
      int first=z,x=0;
      for(int k=l;k<j;k++){
        if(odd(w[k])){
         int m=h.odd_count++;
         h.a[m]=order[z];h.b[m]=order[k];h.w[m]=x;z=k;x=0;
        }else{x=3*x+type[w[k]&127];}
      }
      if(x){
        int firstslot=h.odd_count-1;while(h.a[firstslot]!=order[first])--firstslot;
        int y=h.w[firstslot],m=1;while(y){y=(y-1)/3;m*=3;}
        h.w[firstslot]+=x*m;
      }
     }
    }
    assert(h.odd_count==f);h.reverse_sign=sign;recipes.push_back(h);
   }
 }
 void generate(uint64_t x){
   seed=x;Matrix b[3]{};
   for(int i=0;i<f;i++){
     u[i]=vec();auto t=vec();
     for(int j=0;j<3;j++)v[i][j]=(u[i][(j+1)%3]*t[(j+2)%3]-u[i][(j+2)%3]*t[(j+1)%3]+251*251)%251;
   }
   for(int i=0;i<3;i++){for(auto&row:b[i].a)for(int&k:row)k=rand();b[i].a[2][2]=(502-b[i].a[0][0]-b[i].a[1][1])%251;}
   Matrix q[40]{};for(int i=0;i<3;i++)q[0].a[i][i]=1;
   for(int id=0;id<(t==1?4:t==2?13:40);id++){
      if(id)q[id]=q[(id-1)/3].mul(b[(id-1)%3]);
      int j=id,h=0;while(j){h=3*h+1+(j-1)%3;j=(j-1)/3;}
      pure[id]=q[id].trace();
      for(int i=0;i<f;i++)for(int k=0;k<f;k++){
        num val=0;for(int l=0;l<3;l++)for(int m=0;m<3;m++)val+=v[i][l]*q[id].a[l][m]*u[k][m];
        table[id][i][k][0]=table[h][k][i][1]=val%251;
      }
   }
 }
 template<int F>int scalar(const Recipe&h)const{
   num s=0,t=0;
   for(const auto&p:perms){
      unsigned a=1,b=1,c=1,d=1;
      for(int i=0;i<F;i++){
         int j=p.a[h.a[i]],k=p.a[h.b[i]],l=h.w[i];
         if(i<3){a*=table[l][j][k][0];b*=table[l][j][k][1];}
         else{c*=table[l][j][k][0];d*=table[l][j][k][1];}
      }
      s+=num(p.s)*a*c;t+=num(p.s)*b*d;
   }
   // The longest input has six odd letters. Each sum is bounded by
   // 6! * 250^6 < 2^58. Reduce before multiplying a pure trace.
   int u=s%251,v=t%251;
   if(h.pure_count){
     assert(h.pure_count==1);
     int id=h.c[0],j=id,k=0;while(j){k=3*k+1+(j-1)%3;j=(j-1)/3;}
     u*=pure[id];v*=pure[k];
   }
   return ((u-signof(n)*v)*h.reverse_sign%251+251)%251;
 }
 int eval(const Recipe&h)const{
   switch(f){case 2:return scalar<2>(h);case 3:return scalar<3>(h);
     case 4:return scalar<4>(h);case 5:return scalar<5>(h);case 6:return scalar<6>(h);
     default:abort();}
 }
};
int norm_inv(Word w,int n){
 num d=1;
 for(int r=0;r<n;r++){
  int a=aof(w[r]),b=bof(w[r]);
  d*=fac(a+b)/(fac(a)*fac(b));
 }
 Word x=w;int orbit=1+(transpose(x,n),!(w==x));
 int i=0,prev=0,npart=0;
 while(i<n){
   int j=i;while(!(w[j++]&128)){}
   int l=j-i,st=0;
   for(int k=0;k<l;k++){
     bool ok=true;for(int m=0;m<l;m++)if((w[i+m]&127)!=(w[i+(m+k)%l]&127)){ok=false;break;}
     st+=ok;
   }
   npart=(i>0&&i-prev==l&&!memcmp(&w[i],&w[prev],l))?npart+1:1;
   prev=i;i=j;d*=st*npart;
 }
 return red(orbit*inv(red(d)));
}
struct Record{Word content;uint64_t seed;int lead;};
struct Block{
 vector<int> stable;
 vector<int> finite;
 vector<Record> samples;
 vector<vector<byte1>> evals;
};
struct Frames{
 map<Skeleton,Block> blocks;
 vector<int> local;
 int checked=0;
 void make(Sector&s){
  vector<int> factors;
  vector<vector<int>> graph(s.stable.size());
  map<Skeleton,map<Word,vector<int>>> raw;
  for(int i=0;i<(int)s.words.size();i++){
    const auto&w=s.words[i];factors.push_back(norm_inv(w,s.c.y));
    Word t=w;for(auto&x:t.w)x&=127;sort(t.w.begin(),t.w.begin()+s.c.y);
    raw[skeleton(w)][t].push_back(i);
    auto&r=s.spin[i];for(auto [j,c]:r)graph[j].push_back(i);
  }
  local.resize(s.stable.size());
  for(int i=0;i<(int)s.stable.size();i++){
    auto &b=blocks[skeleton(s.stable[i])];local[i]=b.stable.size();b.stable.push_back(i);
  }
  vector<Row> dual(s.stable.size());
  vector<int> ix(s.stable.size(),-1);
  for(int j=0;j<(int)s.stable.size();j++)if(ix[j]==-1){
    vector<int> v{j};ix[j]=0;
    for(int h=0;h<(int)v.size();h++)for(int w:graph[v[h]])for(auto [k,b]:s.spin[w])
      if(ix[k]==-1){ix[k]=v.size();v.push_back(k);}
    int n=v.size();vector<int> aug(n*2*n);
    for(int i=0;i<n;i++){
     int *u=aug.data()+2*n*i;u[n+i]=1;
     for(int w:graph[v[i]]){
       int val=0;for(auto [k,b]:s.spin[w])if(k==v[i])val=(b*factors[w])%251;
       for(auto [k,b]:s.spin[w])u[ix[k]]=(u[ix[k]]+val*b)%251;
     }
    }
    for(int i=0;i<n;i++){
       int j=i;while(j<n&&!aug[j*2*n+i])j++;
       assert(j<n);
       int*p=aug.data()+i*2*n,*q=aug.data()+j*2*n;
       if(i!=j)swap_ranges(p,p+2*n,q);
       int t=inv(p[i]);for(int u=i;u<2*n;u++)p[u]=p[u]*t%251;
       for(j=0;j<n;j++)if(i!=j){
         q=aug.data()+2*n*j;int c=251-q[i];for(int u=i;u<2*n;u++)q[u]=(q[u]+c*p[u])%251;
       }
    }
    for(int i=0;i<n;i++)for(int k=0;k<n;k++){
      int a=aug[2*n*i+n+k];if(a)dual[v[i]].push_back({local[v[k]],a});
    }
  }
  vector<Row> coeff(s.words.size());Dense d(s.stable.size());
  for(int w=0;w<(int)s.words.size();w++){
    for(auto [j,x]:s.spin[w])d.add(dual[j],x*factors[w]%251);
    coeff[w]=d.take();
  }
  uint64_t seed=9347202934;
  for(auto&[sk,b]:blocks){
    int k=b.stable.size(),n=k-s.need[sk];assert(k<10000);
    b.evals.assign(k,vector<byte1>(n));
    Echelon a(k);
    vector<Frame> frames;vector<vector<int>> index;
    for(auto&[key,val]:raw[sk]){
      frames.emplace_back();frames.back().init(s,key,val);index.push_back(val);
    }
    for(int pass=0;(int)a.piv.size()<n;pass++){
     if(pass>5000){cerr<<"frame failed "<<s.c.y<<" "<<hex<<uint64_t(sk)<<dec<<" "<<a.piv.size()<<"/"<<n<<endl;abort();}
     for(int i=0;i<(int)frames.size()&&int(a.piv.size())<n;i++){
       auto&f=frames[i];++seed;f.generate(seed);checked++;
       vector<int> v(k);assert(f.recipes.size()<20000);
       for(int w=0;w<(int)f.recipes.size();w++){
         int c=f.eval(f.recipes[w]);if(c)for(auto [j,d]:coeff[index[i][w]])v[j]+=c*d;
       }
       auto original=v;
       if(a.insert(v,checked)){
         int offset=b.samples.size();
         for(int j=0;j<k;j++)b.evals[j][offset]=original[j]%251;
         Word content=s.words[index[i][0]];for(auto&x:content.w)x&=127;
         sort(content.w.begin(),content.w.begin()+s.c.y);
         b.samples.push_back({content,seed,a.piv.back()});
       }
     }
    }
    for(int i=0;i<n;i++){
      int pivot=a.piv[i];b.finite.push_back(s.finite.size());
      
      s.finite.push_back(s.stable[b.stable[pivot]]);
      s.subset.push_back(b.stable[pivot]);
    }
  }
  assert(s.nat==(int)s.finite.size());
 }
 vector<int> image(const Sector&s,const Row&r)const{
    vector<int> v(s.nat);assert(r.size()<20000);
    for(auto [j,d]:r){
       auto&b=blocks.at(skeleton(s.stable[j]));
       if(!b.finite.size())continue;
       int * __restrict__ u=v.data()+b.finite[0];const byte1* __restrict__ a=b.evals[local[j]].data();
       for(int i=0;i<(int)b.finite.size();i++)u[i]+=d*a[i];
    }
    return v;
 }
};
