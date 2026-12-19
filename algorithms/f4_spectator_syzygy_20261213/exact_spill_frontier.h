// Exact disk-backed accumulation of strictly descending integer recurrences.
// Each sorted run is an additive contribution, not a new coordinate system.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <map>
#include <queue>
#include <string>
#include <vector>
#include <gmpxx.h>

class ExactSpillFrontier {
public:
 using Key=std::array<unsigned long long,2>;
 using Z=mpz_class;
 using Layer=std::map<Key,Z>;
 size_t cap, pending=0, peak=0, spills=0, merges=0, written=0, read=0;
 explicit ExactSpillFrontier(size_t n):cap(n) {
   assert(cap>0);
   char name[]="./f4-frontier-XXXXXX";
   char* p=mkdtemp(name);assert(p);directory=p;
 }
 ~ExactSpillFrontier(){std::error_code ec;std::filesystem::remove_all(directory,ec);}
 ExactSpillFrontier(const ExactSpillFrontier&)=delete;
 ExactSpillFrontier& operator=(const ExactSpillFrontier&)=delete;
 void add(long long h,Key key,const Z& x){
   if(draining)assert(h<active_height);
   if(x==0)return;
   auto& L=memory[h];auto [it,fresh]=L.try_emplace(key,x);
   if(fresh){++pending;peak=std::max(peak,pending);}
   else {it->second+=x;if(it->second==0){L.erase(it);--pending;}}
   if(pending>=cap)flush();
 }
 template<class Fn> void drain(Fn fn){
   assert(!draining);draining=true;
   flush();
   while(!runs.empty()){
     auto it=runs.begin();long long h=it->first;active_height=h;
     auto files=std::move(it->second);runs.erase(it);
     // All subsequent additions have smaller height.  Thus all contributions
     // to h are already present, including those spilled in earlier passes.
     while(files.size()>32){
       std::vector<std::string> next;
       for(size_t i=0;i<files.size();i+=32){
         size_t j=std::min(i+32,files.size());
         std::vector<std::string> group(files.begin()+i,files.begin()+j);
         if(group.size()==1){next.push_back(group.front());continue;}
         auto dest=new_name();FILE* f=open(dest,"wb");
         merge(group,[&](const Key& k,const Z& x){write_record(f,k,x);});
         assert(fclose(f)==0);next.push_back(dest);++merges;
       }
       files=std::move(next);
     }
     merge(files,[&](const Key& k,const Z& x){fn(h,k,x);});
     flush();
   }
   assert(pending==0&&memory.empty());draining=false;
 }
private:
 std::string directory;
 size_t serial=0;bool draining=false;long long active_height=0;
 std::map<long long,Layer,std::greater<long long>> memory;
 std::map<long long,std::vector<std::string>,std::greater<long long>> runs;
 std::string new_name(){return directory+"/"+std::to_string(serial++);}
 static FILE* open(const std::string& s,const char* mode){FILE* f=fopen(s.c_str(),mode);assert(f);return f;}
 void write_record(FILE* f,const Key& k,const Z& x){
   assert(x!=0);assert(fwrite(k.data(),sizeof(k[0]),2,f)==2);
   assert(mpz_out_raw(f,x.get_mpz_t())>0);++written;
 }
 bool read_record(FILE* f,Key& k,Z& x){
   size_t n=fread(k.data(),1,sizeof(k[0])*2,f);
   if(n==0){assert(feof(f)&&!ferror(f));return false;}
   assert(n==sizeof(k[0])*2);assert(mpz_inp_raw(x.get_mpz_t(),f)>0);assert(x!=0);++read;return true;
 }
 void flush(){
   for(auto& [h,L]:memory)if(!L.empty()){
     auto path=new_name();FILE* f=open(path,"wb");
     for(const auto& [k,x]:L)write_record(f,k,x);
     assert(fclose(f)==0);runs[h].push_back(path);++spills;
   }
   memory.clear();pending=0;
 }
 template<class Fn> void merge(const std::vector<std::string>& files,Fn fn){
   struct Head{FILE* file=nullptr;Key key{};Z value;bool live=false;};
   std::vector<Head> head(files.size());
   using Entry=std::pair<Key,size_t>;
   std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> queue;
   for(size_t i=0;i<files.size();i++){
     auto& a=head[i];a.file=open(files[i],"rb");
     a.live=read_record(a.file,a.key,a.value);
     if(a.live)queue.push({a.key,i});
   }
   while(!queue.empty()){
     Key k=queue.top().first;Z sum=0;
     do{
       size_t i=queue.top().second;queue.pop();auto& a=head[i];
       assert(a.live&&a.key==k);sum+=a.value;
       a.live=read_record(a.file,a.key,a.value);
       if(a.live){assert(k<a.key);queue.push({a.key,i});}
     }while(!queue.empty()&&queue.top().first==k);
     if(sum!=0)fn(k,sum);
   }
   for(size_t i=0;i<files.size();i++){
     assert(fclose(head[i].file)==0);assert(std::filesystem::remove(files[i]));
   }
 }
};
