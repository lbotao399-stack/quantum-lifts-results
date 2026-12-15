// Literal remaining-transfer rows selected by a complete character rank bound.
// No cochain coordinates are dropped, no spectral selection is used.
// All equations use the inherited complete spectator/third-cube basis.
#include "../f4_matter_extension_20261213/ten_type_scalar_literal_include.cpp"
#include <random>

using LiteralTransferKey=tuple<int,M,M>;
W literal_mask_weight(M m){W x{};FOR_MASK(m,a)x=x+w[a];return x;}

void literal_initialize(){
 startq();
 for(auto& [weight,words]:weights)for(M word:words){all_cubes.push_back(word);cube_weights[word]=weight;}
 for(int root:pos)for(int a=0;a<52;++a)for(auto [b,value]:Lie[root][a])reverse_lie[root][b].emplace_back(a,value);
}

vector<LiteralTransferKey> literal_all_keys(W target){
 map<W,vector<M>> fourth;
 for(int a=0;a<52;a++)for(int b=a+1;b<52;b++)for(int c=b+1;c<52;c++)for(int d=c+1;d<52;d++){
   M m=bit(a)|bit(b)|bit(c)|bit(d);
   fourth[w[a]+w[b]+w[c]+w[d]].push_back(m);
 }
 vector<LiteralTransferKey> keys;
 for(int branch=0;branch<5;branch++)for(int a=0;a<52;a++)for(int b=a+1;b<52;b++){
   auto it=fourth.find(target-q3[branch].wt-w[a]-w[b]);
   if(it==fourth.end())continue;
   for(M m:it->second)keys.emplace_back(branch,bit(a)|bit(b),m);
 }
 sort(keys.begin(),keys.end());assert(adjacent_find(keys.begin(),keys.end())==keys.end());
 return keys;
}

void literal_write_plans(const string& prefix,const vector<ScalarPlan>& plans,int width,int expected){
 ofstream f(prefix+"/plans.txt");assert(f);
 f<<plans.size()<<' '<<width<<' '<<expected<<'\n';
 for(int i=0;i<int(plans.size());i++){
   const auto& p=plans[i];f<<i<<' '<<str(p.type.wt)<<' '<<p.type.copies<<' '<<p.couplings<<' '<<p.offset<<' '<<p.width<<'\n';
 }
 assert(f);
}

// Evaluate each actual original equation using every inverse exterior
// transfer preimage. The alternate sign computation is a replay of the
// forward wedge convention, not a different native highest basis.
vector<VQ> literal_evaluate(W target,const vector<ScalarPlan>& plans,int width,const vector<LiteralTransferKey>& keys,bool replay){
 vector<VQ> rows(keys.size(),VQ(width));
 for(const auto& p:plans){
   auto spectator=sq(p.type);
   for(int branch=0;branch<5;branch++){
     if(spectator[branch].empty())continue;
     CompleteThirdCoupling coupled(target,p,spectator[branch]);
     for(size_t i=0;i<keys.size();i++){
       auto [br,pair,fourth]=keys[i];if(br!=branch)continue;
       assert(pop(pair)==2&&pop(fourth)==4);
       FOR_MASK(fourth,a)if(!(pair&bit(a))){
         M second=pair|bit(a),third=fourth^bit(a);
         assert(pop(second)==3&&pop(third)==3);
         const auto& values=coupled.value(third);
         auto it=values.find(second);if(it==values.end())continue;
         int sign=sg(second,a)*sg(third,a);
         if(replay){
           // Reconstruct the forward operation in ascending occupied
           // indices: deletion sign times insertion sign.
           int deletion=0,insertion=0;
           for(int c=0;c<a;c++){deletion+=bool(second&bit(c));insertion+=bool(third&bit(c));}
           sign=(deletion+insertion)%2?-1:1;
           assert((second^bit(a))==pair&&!(third&bit(a))&&(third|bit(a))==fourth);
         }
         plusq(rows[i],it->second,sign,width,p.offset);
       }
     }
   }
   cerr<<"literal_plan "<<str(target)<<' '<<str(p.type.wt)<<" columns "<<p.width<<" rows "<<keys.size()<<endl;
 }
 return rows;
}

int main(int argc,char**argv){
 assert(argc==10);string mode=argv[1],prefix=argv[7];W target;
 for(int i=0;i<4;i++)target[i]=atoi(argv[2+i]);
 int expected=atoi(argv[6]),bound=atoi(argv[8]),batchfactor=atoi(argv[9]);
 assert(expected>0&&bound>=expected&&batchfactor>0);
 literal_initialize();int width;auto plans=scalar_plans(target,width);assert(width==bound);
 int rank=width-expected;assert(rank>0);
 if(mode=="select"){
   filesystem::create_directories(prefix);literal_write_plans(prefix,plans,width,expected);
   auto keys=literal_all_keys(target);assert(!keys.empty());
   // Deterministically order the complete row domain. No inference from
   // a sample is accepted: only a minor saturating the proven rank.
   mt19937_64 rng(0xF4333ULL);shuffle(keys.begin(),keys.end(),rng);
   P=1000003;Elim independent(width);
   ofstream out(prefix+"/selected.txt");assert(out);
   out<<width<<' '<<rank<<' '<<expected<<'\n';
   size_t attempted=0;
   while(independent.r<rank&&attempted<keys.size()){
     size_t size=min(keys.size()-attempted,size_t(max(64,batchfactor*rank)));
     vector<LiteralTransferKey> batch(keys.begin()+attempted,keys.begin()+attempted+size);
     auto rows=literal_evaluate(target,plans,width,batch,false);
     for(size_t i=0;i<rows.size()&&independent.r<rank;i++){
       sparse reduced;
       for(int j=0;j<width;j++)if(rows[i][j]!=0){int a=residue(rows[i][j]);if(a)reduced.emplace_back(j,a);}
       int before=independent.r;independent.step(reduced);
       if(independent.r>before){
         auto [br,a,b]=batch[i];out<<br<<' '<<a<<' '<<b;
         for(const auto& q:rows[i])out<<' '<<q;out<<'\n';
       }
     }
     attempted+=size;out.flush();
     cerr<<"literal_selection "<<str(target)<<" attempted "<<attempted<<" complete_keys "<<keys.size()<<" rank "<<independent.r<<" required "<<rank<<endl;
   }
   assert(independent.r==rank&&out);
   ofstream rec(prefix+"/literal-selection.txt");rec<<width<<' '<<rank<<' '<<expected<<' '<<attempted<<' '<<keys.size()<<' '<<P<<'\n';
 }else if(mode=="replay"){
   ifstream in(prefix+"/selected.txt");int n,k,c;in>>n>>k>>c;assert(in&&n==width&&k==rank&&c==expected);
   vector<LiteralTransferKey> keys;vector<VQ> saved;
   for(int i=0;i<rank;i++){
     int branch;M a,b;in>>branch>>a>>b;assert(in&&0<=branch&&branch<5&&pop(a)==2&&pop(b)==4);
     assert(literal_mask_weight(a)+literal_mask_weight(b)==target-q3[branch].wt);
     keys.emplace_back(branch,a,b);VQ row(width);for(auto& x:row){in>>x;x.canonicalize();assert(in);}saved.push_back(move(row));
   }
   string extra;assert(!(in>>extra));assert(set<LiteralTransferKey>(keys.begin(),keys.end()).size()==keys.size());
   auto actual=literal_evaluate(target,plans,width,keys,true);assert(actual==saved);
   cout<<"literal_selected_replay "<<str(target)<<" exact_positions "<<(long long)rank*width<<" rows "<<rank<<endl;
 }else assert(false);
}
