// Complete known-covector recurrence, by first exterior weight.
// This header is included after the existing literal factor evaluator.
// No unknown space is changed. Both input tensors and every terminal mark
// pair are retained; both ghost extremal branches are evaluated.
namespace weight_block_ghost {
using WordMap=map<W,vector<M>>;
using Action=vector<vector<pair<size_t,int>>>;
struct Request { uint32_t i,j,term; uint16_t mark; int8_t sign; uint8_t column; };
struct Term { Pair words; ZZ numerator; };
struct Input { ZZ denominator=1; vector<Term> terms; };
struct Entry { W beta; const vector<M>* first; const vector<M>* second; size_t uses=0; };
size_t index_of(const vector<M>& v,M x){
 auto i=lower_bound(v.begin(),v.end(),x);
 assert(i!=v.end()&&*i==x);return i-v.begin();
}
WordMap inventory(){
 WordMap out;size_t n=0;
 for(M m=(M(1)<<5)-1;m<(M(1)<<52);){
   out[wt(m)].push_back(m);++n;
   M u=m&(-m),v=m+u;m=v+(((v^m)/u)>>2);
 }
 assert(n==2598960&&out.size()==6817);
 for(const auto& [w,v]:out)assert(is_sorted(v.begin(),v.end()));
 return out;
}
Action actions(const vector<M>& parent,const vector<M>& child,int root){
 Action a(parent.size());
 for(size_t i=0;i<parent.size();i++){
   map<size_t,int> c;
   raising(parent[i],root,[&](M x,int v){if(v)c[index_of(child,x)]+=v;});
   for(auto [j,v]:c)if(v)a[i].emplace_back(j,v);
 }
 return a;
}
void add_small(ZZ& a,const ZZ& b,int c){
 if(b==0||c==0)return;
 if(c>0)mpz_addmul_ui(a.get_mpz_t(),b.get_mpz_t(),static_cast<unsigned long>(c));
 else mpz_submul_ui(a.get_mpz_t(),b.get_mpz_t(),static_cast<unsigned long>(-c));
}
void add_large(ZZ& a,const ZZ& b,const ZZ& c){
 if(b!=0&&c!=0)mpz_addmul(a.get_mpz_t(),b.get_mpz_t(),c.get_mpz_t());
}
size_t idx(size_t i,size_t j,size_t c,size_t ny,size_t ng){return (i*ny+j)*ng+c;}
// A_x and B_y are exact full native root-action row lists.  The two
// modes sum every (x,y) contribution in opposite orders.  A separate
// unfactored integer check is made at literal output entries.
void update(VZ& parent,const VZ& child,const Action& A,const Action& B,
            size_t nx,size_t ny,size_t ng,const ZZ& factor,bool left,size_t& checks){
 const size_t px=A.size(),py=B.size();
 assert(child.size()==nx*ny*ng&&parent.size()==px*py*ng);
 vector<pair<size_t,size_t>> samples;
 if(px*py<=128){
   for(size_t i=0;i<px;i++)for(size_t j=0;j<py;j++)samples.emplace_back(i,j);
 }else{
   samples={{0,0},{px-1,py-1},{px/2,py/2},{px/3,2*py/3}};
   sort(samples.begin(),samples.end());samples.erase(unique(samples.begin(),samples.end()),samples.end());
 }
 VZ direct(samples.size()*ng);
 for(size_t s=0;s<samples.size();s++){
   auto [i,j]=samples[s];
   for(size_t c=0;c<ng;c++){
     ZZ z=parent[idx(i,j,c,py,ng)];
     for(auto [x,a]:A[i])for(auto [y,b]:B[j]){
       ZZ coeff=factor*(a*b);add_large(z,child[idx(x,y,c,ny,ng)],coeff);
     }
     direct[s*ng+c]=move(z);
   }
 }
 if(left){
   VZ temp(px*ny*ng);
   for(size_t i=0;i<px;i++)for(auto [x,a]:A[i])
     for(size_t j=0;j<ny;j++)for(size_t c=0;c<ng;c++)
       add_small(temp[idx(i,j,c,ny,ng)],child[idx(x,j,c,ny,ng)],a);
   for(size_t j=0;j<py;j++)for(auto [y,b]:B[j]){
     ZZ coeff=factor*b;
     for(size_t i=0;i<px;i++)for(size_t c=0;c<ng;c++)
       add_large(parent[idx(i,j,c,py,ng)],temp[idx(i,y,c,ny,ng)],coeff);
   }
 }else{
   VZ temp(nx*py*ng);
   for(size_t x=0;x<nx;x++)for(size_t j=0;j<py;j++)for(auto [y,b]:B[j])
     for(size_t c=0;c<ng;c++)
       add_small(temp[idx(x,j,c,py,ng)],child[idx(x,y,c,ny,ng)],b);
   for(size_t i=0;i<px;i++)for(auto [x,a]:A[i]){
     ZZ coeff=factor*a;
     for(size_t j=0;j<py;j++)for(size_t c=0;c<ng;c++)
       add_large(parent[idx(i,j,c,py,ng)],temp[idx(x,j,c,py,ng)],coeff);
   }
 }
 for(size_t s=0;s<samples.size();s++)for(size_t c=0;c<ng;c++){
   auto [i,j]=samples[s];assert(parent[idx(i,j,c,py,ng)]==direct[s*ng+c]);++checks;
 }
}
// Lossless layer representation: store positive common integer content
// followed by every exact signed quotient, with a streaming zstd envelope.
// The scale_at denominator and all later recurrence multipliers are unchanged.
void write_layer(const string& path,const VZ& v){
 ZZ g=0;
 for(const auto& z:v){
   mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),z.get_mpz_t());
   if(g==1)break;
 }
 if(g==0)g=1;
 assert(g>0);
 FILE* f=popen(("zstd -q -1 -T1 -c > "+path).c_str(),"w");assert(f);
 assert(mpz_out_raw(f,g.get_mpz_t())>0);
 ZZ q;
 for(const auto& z:v){
   if(g==1)assert(mpz_out_raw(f,z.get_mpz_t())>0);
   else{
     assert(mpz_divisible_p(z.get_mpz_t(),g.get_mpz_t()));
     mpz_divexact(q.get_mpz_t(),z.get_mpz_t(),g.get_mpz_t());
     assert(mpz_out_raw(f,q.get_mpz_t())>0);
   }
 }
 assert(pclose(f)==0);
}
VZ read_layer(const string& path,size_t count){
 FILE* f=popen(("zstd -q -d -c "+path).c_str(),"r");assert(f);
 ZZ g;assert(mpz_inp_raw(g.get_mpz_t(),f)>0&&g>0);
 VZ v(count);
 for(auto& z:v){
   assert(mpz_inp_raw(z.get_mpz_t(),f)>0);
   if(g!=1)z*=g;
 }
 assert(fgetc(f)==EOF&&!ferror(f));assert(pclose(f)==0);return v;
}
Input read_input(const string& path,W& common,bool first){
 ifstream file(path);assert(file);auto* saved=cin.rdbuf(file.rdbuf());
 assert(tensor.empty());read_tensor();cin.rdbuf(saved);
 if(first)common=lambda;else assert(common==lambda);
 Input out;
 for(const auto& [words,c]:tensor)out.denominator=lcm2(out.denominator,c.get_den());
 for(const auto& [words,c]:tensor){
   assert(out.denominator%c.get_den()==0);
   out.terms.push_back({words,c.get_num()*(out.denominator/c.get_den())});
 }
 tensor.clear();return out;
}
size_t ghost_index(size_t column,size_t mark,size_t c,size_t ng){
 return (column*2704+mark)*ng+c;
}
VZ base_layer(Extremal& a,const Entry& e,const WeightScale& scale,size_t ng){
 assert(scale.terminal&&e.beta==minusw(a.alpha));
 const auto& X=*e.first;const auto& Y=*e.second;
 VZ result(X.size()*Y.size()*ng),second(Y.size()*ng);
 for(size_t j=0;j<Y.size();j++)for(auto [m,g]:metric_support(Y[j])){
   auto it=a.seed.find(m);if(it==a.seed.end())continue;
   for(size_t c=0;c<ng;c++){
     const auto& q=it->second[c];if(q==0)continue;
     ZZ d=a.norm*q.get_den();assert(scale.denominator%d==0);
     second[j*ng+c]+=g*q.get_num()*(scale.denominator/d);
   }
 }
 for(size_t i=0;i<X.size();i++){
   ZZ f=0;for(auto [m,s]:a.hi)f+=ZZ(s)*metric(X[i],m);
   if(f!=0)for(size_t j=0;j<Y.size();j++)for(size_t c=0;c<ng;c++)
     result[idx(i,j,c,Y.size(),ng)]=f*second[j*ng+c];
 }
 // Direct original terminal formula, not the factored base construction.
 for(size_t i=0;i<X.size();i++)for(size_t j=0;j<Y.size();j++){
   auto z=extremal_integer(a,{X[i],Y[j]},ng);
   for(size_t c=0;c<ng;c++)
     assert(result[idx(i,j,c,Y.size(),ng)]==(z.empty()?ZZ(0):z[c]));
 }
 a.integers.clear();return result;
}
void run(const string& label,const string& in0,const string& in1,const string& out0,const string& out1){
 assert(label=="0004");
 startq();init_metric_edges();readK();
 Block* bp=nullptr;for(auto& b:blocks)if(str(b.label)==label){assert(!bp);bp=&b;}
 assert(bp&&active(*bp));auto& b=*bp;load(b);const size_t ng=b.ng;
 W common;array<Input,2> input{read_input(in0,common,true),read_input(in1,common,false)};
 assert(str(common)=="0006");lambda=common;
 assert(input[0].terms.size()==96052&&input[1].terms.size()==98864);
 vector<size_t> marks;for(size_t m=0;m<2704;m++)
   if(lambda+w[m/52]+w[m%52]==b.label)marks.push_back(m);
 assert(marks.size()==7 && ng==1);
 auto native=inventory();
 size_t native_pairs=0;
 for(const auto& [beta,v]:native){
   auto it=native.find(minusw(b.label)-beta);
   if(it!=native.end())native_pairs+=v.size()*it->second.size();
 }
 assert(native_pairs==714245234ULL);
 map<W,vector<Request>> requests;size_t total_requests=0;
 array<size_t,2> rejected{};
 for(size_t column=0;column<2;column++)for(size_t mark:marks){
   const int p=mark/52,q=mark%52;
   for(size_t t=0;t<input[column].terms.size();t++){
     const auto& g=input[column].terms[t].words;
     if((g[0]&bit(p))||(g[1]&bit(q))){++rejected[column];continue;}
     auto [u,i]=mirror(g[0]|bit(p));auto [v,j]=mirror(g[1]|bit(q));
     W beta=wt(u),gamma=wt(v);assert(beta+gamma==minusw(b.label));
     size_t x=index_of(native.at(beta),u),y=index_of(native.at(gamma),v);
     assert(x<=UINT32_MAX&&y<=UINT32_MAX&&t<=UINT32_MAX);
     int s=sg(g[0],p)*sg(g[1],q)*i*j;assert(s==1||s==-1);
     requests[beta].push_back({uint32_t(x),uint32_t(y),uint32_t(t),uint16_t(mark),int8_t(s),uint8_t(column)});
     ++total_requests;
   }
 }
 assert(total_requests+rejected[0]+rejected[1]==marks.size()*(input[0].terms.size()+input[1].terms.size()));
 cerr<<"WEIGHT_BATCH_REQUESTS "<<label<<" "<<native_pairs<<" "<<marks.size()<<" "<<total_requests
     <<" REJECTED "<<rejected[0]<<" "<<rejected[1]<<endl;
 vector<QQ> output(2*2704*ng);
 const char* order=getenv("F4_WEIGHT_ORDER");assert(order);
 string mode(order);assert(mode=="left"||mode=="right");
 size_t direct_checks=0,read_cells=0,write_cells=0;
 for(size_t branch=0;branch<b.gh.size();branch++){
   auto& a=b.gh[branch];vector<Entry> entries;
   for(const auto& [beta,words]:native){
     auto it=native.find(minusw(b.label)-beta);
     if(it!=native.end()&&scale_at(a,beta).possible)
       entries.push_back({beta,&words,&it->second,0});
   }
   sort(entries.begin(),entries.end(),[](const Entry& x,const Entry& y){
     auto hx=ht(x.beta),hy=ht(y.beta);return hx!=hy?hx<hy:x.beta<y.beta;
   });
   map<W,size_t> where;for(size_t i=0;i<entries.size();i++)assert(where.emplace(entries[i].beta,i).second);
   for(size_t i=0;i<entries.size();i++){
     const auto& e=entries[i];const auto& scale=scale_at(a,e.beta);
     if(scale.terminal)continue;
     for(int k=0;k<24;k++)if(scale.multiplier[k]!=0){
       auto it=where.find(e.beta-w[pos[k]]);if(it==where.end())continue;
       assert(it->second<i);++entries[it->second].uses;
     }
   }
   char directory[]="./f4-weight-XXXXXX";assert(mkdtemp(directory));
   auto path=[&](size_t i){return string(directory)+"/"+to_string(i);};
   size_t visited=0,skipped=0,live=0,peak=0,blocks=0;
   uintmax_t live_bytes=0,peak_bytes=0;
   for(const auto& [beta,rr]:requests)if(!where.count(beta))skipped+=rr.size();
   for(size_t i=0;i<entries.size();i++){
     auto& e=entries[i];const auto& scale=scale_at(a,e.beta);
     const size_t px=e.first->size(),py=e.second->size();
     VZ parent;
     if(scale.terminal)parent=base_layer(a,e,scale,ng);
     else{
       parent.resize(px*py*ng);
       for(int k=0;k<24;k++)if(scale.multiplier[k]!=0){
         auto it=where.find(e.beta-w[pos[k]]);if(it==where.end())continue;
         size_t j=it->second;auto& child_entry=entries[j];assert(j<i&&child_entry.uses>0);
         size_t nx=child_entry.first->size(),ny=child_entry.second->size();
         VZ child=read_layer(path(j),nx*ny*ng);read_cells+=child.size();
         auto A=actions(*e.first,*child_entry.first,neg[k]);
         auto B=actions(*e.second,*child_entry.second,pos[k]);
         ZZ factor=scale.multiplier[k]*(-D[pos[k]][neg[k]]);
         update(parent,child,A,B,nx,ny,ng,factor,mode=="left",direct_checks);
         if(--child_entry.uses==0){
           live-=child.size();live_bytes-=std::filesystem::file_size(path(j));
           assert(std::filesystem::remove(path(j)));
         }
       }
     }
     auto req=requests.find(e.beta);
     if(req!=requests.end()){
       VZ accum(output.size());
       for(const auto& q:req->second){
         assert(q.i<px&&q.j<py);
         const ZZ& coeff=input[q.column].terms[q.term].numerator;
         for(size_t c=0;c<ng;c++){
           const ZZ& v=parent[idx(q.i,q.j,c,py,ng)];
           ZZ& z=accum[ghost_index(q.column,q.mark,c,ng)];
           if(q.sign>0)add_large(z,v,coeff);
           else if(v!=0&&coeff!=0)mpz_submul(z.get_mpz_t(),v.get_mpz_t(),coeff.get_mpz_t());
         }
         ++visited;
       }
       for(size_t column=0;column<2;column++){
         ZZ den=input[column].denominator*scale.denominator;
         for(size_t mark:marks)for(size_t c=0;c<ng;c++){
           size_t j=ghost_index(column,mark,c,ng);
           if(accum[j]!=0){QQ z(accum[j],den);z.canonicalize();output[j]+=z;}
         }
       }
     }
     if(e.uses){
       write_layer(path(i),parent);write_cells+=parent.size();live+=parent.size();
       live_bytes+=std::filesystem::file_size(path(i));peak=max(peak,live);
       peak_bytes=max(peak_bytes,live_bytes);
     }
     ++blocks;
     if(blocks%50==0)cerr<<"WEIGHT_BATCH_PROGRESS "<<branch<<" "<<blocks<<" "<<entries.size()
       <<" LIVE_BYTES "<<live_bytes<<" CHECKS "<<direct_checks<<endl;
   }
   assert(visited+skipped==total_requests&&live==0&&live_bytes==0);
   assert(std::filesystem::remove(directory));
   cerr<<"WEIGHT_BATCH_BRANCH "<<branch<<" "<<blocks<<" "<<visited<<" "<<skipped
       <<" PEAK_CELLS "<<peak<<" PEAK_BYTES "<<peak_bytes<<endl;
 }
 for(size_t column=0;column<2;column++){
   ofstream f(column?out1:out0);assert(f);
   f<<"F4_WEIGHT_GHOST_V1 "<<label<<" "<<str(lambda)<<" "<<ng<<" "<<marks.size()<<"\n";
   for(size_t m:marks){f<<m;for(size_t c=0;c<ng;c++)f<<" "<<output[ghost_index(column,m,c,ng)];f<<"\n";}
   f.close();assert(f);
 }
 cerr<<"WEIGHT_BATCH_COMPLETE "<<label<<" "<<mode<<" DIRECT_CHECKS "<<direct_checks
     <<" READ_CELLS "<<read_cells<<" WRITE_CELLS "<<write_cells<<endl;
}
} // namespace weight_block_ghost
