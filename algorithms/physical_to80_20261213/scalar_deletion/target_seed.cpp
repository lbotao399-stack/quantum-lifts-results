// Both complete exterior-square factors against the entire exterior cube.
#include "../../f4_seventh_extension_20261212/core.h"
#include <filesystem>
W first[2]={{1,0,0,0},{0,1,0,0}};
string label(W value){string s;for(int i=0;i<4;++i)s+=(i?"_":"")+to_string(value[i]);return s;}
void calculate(W value,const string& directory){
 vector<M> mon;
 for(int branch=0;branch<2;++branch)for(M word:weights[value-first[branch]])mon.push_back(word|(M(branch)<<52));
 int n=mon.size();Dict<sparse> grouped;
 for(int column=0;column<n;++column){
   int branch=mon[column]>>52;M word=mon[column]&((M(1)<<52)-1);
   for(int simple=0;simple<4;++simple){
     S out;power(word,E[simple],first[branch][simple]+1,1,out);
     for(auto[key,coefficient]:out)if(coefficient)
       grouped[key|(M(branch)<<52)|(M(simple)<<60)].push_back({column,coefficient});
   }
 }
 vector<pair<size_t,M>> order;for(auto& row:grouped)order.push_back({row.second.size(),row.first});
 sort(order.begin(),order.end());Sp equations;for(auto[size,key]:order)equations.push_back(move(grouped[key]));
 Elim system(n);system.setup(equations);for(auto& row:equations)system.step(row);
 auto basis=system.kernel();int dimension=system.nullity();
 for(auto& row:equations)for(int column=0;column<dimension;++column){
   int64_t value=0;for(auto[index,coefficient]:row)value+=int64_t(coefficient)*basis[index][column];assert(red(value)==0);
 }
 ofstream out(directory+"/"+label(value)+".txt");assert(out);out<<dimension<<" "<<n<<" 1\n";
 for(int row=0;row<n;++row)if(any_of(basis[row].begin(),basis[row].end(),[](int x){return x!=0;})){
   out<<mon[row];for(int x:basis[row])out<<" "<<x;out<<"\n";
 }
 cout<<label(value)<<" "<<n<<" "<<dimension<<" "<<equations.size()<<endl;
}
int main(int argc,char**argv){
 assert(argc==3);P=stoi(argv[1]);assert(P>1000&&P<(1<<20));for(int d=2;d*d<=P;++d)assert(P%d);
 init();wed(3,0,{},0);ifstream input("target-types.dat");int n;input>>n;assert(input);vector<W> tasks(n);
 for(auto& value:tasks)for(int& x:value)input>>x;assert(input);string directory=argv[2];filesystem::create_directories(directory);
 for(auto value:tasks)calculate(value,directory);
}
