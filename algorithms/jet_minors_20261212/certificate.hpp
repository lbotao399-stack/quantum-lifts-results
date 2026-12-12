#pragma once
#include "diagonal.hpp"
#include <filesystem>
#ifdef NDEBUG
#error Assertions are part of verification; compile with assertions enabled.
#endif
struct Packet{
 string dir;
 ofstream log;
 vector<pair<string,num>> stages;
 num t;
 Packet(int argc,char**argv){
   t=now();
   assert(argc==5&&string(argv[1])=="--sources"&&string(argv[3])=="--out");
   dir=argv[4];assert(filesystem::is_directory(dir)&&filesystem::is_empty(dir));
   log.exceptions(ios_base::failbit|ios_base::badbit);log.open(dir+"/certificate.txt");
   log<<"JET-MINORS 1 "<<(sympl?"Sp3":"SU3")<<" "<<prime<<"\n";
 }
 void stage(string name){auto u=now();stages.emplace_back(name,u-t);t=u;}
 void indices(string name,const vector<int>&v){
    log<<name<<" "<<v.size();for(int x:v)log<<" "<<x;log<<'\n';
 }
 void words(string name,const vector<Word>&v){
    log<<name<<" "<<v.size();for(auto&w:v)log<<" "<<encode(w);log<<'\n';
 }
 void sector(Sector&s){
    auto c=s.c;
    log<<"sector "<<c.y<<" "<<c.a<<" "<<c.b<<" "<<c.t<<" "<<s.parity<<" "<<s.words.size()<<" "<<s.stable.size()<<" "<<s.nat<<'\n';
    words("words",s.words);words("upper",s.upper);indices("lower_pivots",s.lower_piv);indices("stable",s.spin_index);indices("finite",s.subset);
    for(size_t j=0;j<s.identities.size();j++)
      log<<"identity "<<s.rel_pivots[j]<<" "<<s.identities[j].encode_all()<<'\n';
 }
 void native(Sector&source,Sector&target){
    log<<"Q "<<source.c.y<<" "<<target.c.y<<" "<<source.nat<<'\n';
    for(int j=0;j<source.nat;j++){
      log<<"split "<<j;
      variation(source.finite[j],source.c.y,source.parity,[&](Word w,int sign){log<<" "<<target.id(w)<<" "<<sign;});
      log<<'\n';
    }
 }
 void diagonal_data(const Diagonal&c){
    words("Cartan",c.keys);words("parents",c.parents);indices("lower_cartan",c.piv);
    indices("free_cartan",c.free);indices("restrict",c.cover);
 }
 void minor(string name,const vector<int>&p,const vector<int>&v,int det){
   assert(p.size()==v.size()&&det>0);
   log<<"minor "<<name<<" "<<det<<'\n';indices("rows",p);indices("columns",v);
 }
 void minor(string name,const Span&a){minor(name,a.lead,a.witness,a.det);}
 void finish(int in,int out,int h,int pr,const string&extra){
    log.flush();log.close();stage("commit_certificate");
    ofstream r;r.exceptions(ios_base::failbit|ios_base::badbit);r.open(dir+"/result.json");
    r<<"{\n \"passed\":true, \"incoming_rank\":"<<in<<", \"outgoing_rank\":"<<out
     <<", \"cohomology\":"<<h<<",\n ";
    if(sympl)r<<"\"fortuitous_quotient_dimension\":"<<h<<", ";
    else r<<"\"proper_products\":"<<pr<<", \"primitive_quotient\":"<<h-pr<<", ";
    r<<extra<<",\n \"independent_decisive_check\":true, \"stages\":[";
    bool first=true;
    for(auto&[n,ns]:stages){
      if(!first)r<<",";first=false;
      r<<"\n  {\"name\":\""<<n<<"\",\"wall_ns\":"<<ns<<"}";
    }
    r<<"\n ]\n}\n";r.close();
    cout<<ifstream(dir+"/result.json").rdbuf();
 }
};
