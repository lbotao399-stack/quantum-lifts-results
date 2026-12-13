// Complete simultaneous coordinate change for all 53 S222 deletion types.
// No output component is selected from the input tensor or discarded.
#include "../../f4_seventh_extension_20261212/core.h"
#include <filesystem>
using Tensor=Dict<Row>;
using Family=array<Tensor,52>;
struct Pack{int dim;vector<M>pivots;Tensor rows;};
struct Coupling{W mu;int d,off;vector<int>selected;array<Row,52>top;Pack*target;};
struct Task{W lambda;int width;vector<Coupling>couplings;};
map<W,Pack>targets,sources;
vector<Task>tasks;
constexpr M native_mask=(M(1)<<52)-1;
template<class Func>void tensor_action(M key,int root,const Func& callback){
 M branch=key&~native_mask;
 raising(key&native_mask,root,[&](M output,int coefficient){callback(branch|output,coefficient);});
}
Op reverse_lie[52][52];
array<unordered_map<M,vector<pair<M,int>>>,52>reverse_cache;

string label(W w){string s;for(int i=0;i<4;++i)s+=(i?"_":"")+to_string(w[i]);return s;}
int readinteger(string s){int sign=1,z=0;if(s[0]=='-'){sign=-1;s.erase(s.begin());}for(char c:s){assert(isdigit(c));z=red(int64_t(z)*10+c-'0');}return red(sign*z);}
int readrational(istream& input){string s;input>>s;assert(input);auto slash=s.find('/');if(slash==string::npos)return readinteger(s);return red(int64_t(readinteger(s.substr(0,slash)))*inv(readinteger(s.substr(slash+1))));}
void plusrow(Row& to,const Row& from,int coefficient,int width){
 if(to.empty())to.resize(width);assert(int(to.size())==width&&int(from.size())==width);
 for(int i=0;i<width;++i)to[i]=red(to[i]+int64_t(coefficient)*from[i]);
}
void cleanup(Tensor& value){for(auto it=value.begin();it!=value.end();)if(all_of(it->second.begin(),it->second.end(),[](int x){return x==0;}))it=value.erase(it);else ++it;}

void readpack(const string& path,map<W,Pack>& out,bool pivots){
 ifstream input(path);int n;input>>n;assert(input);
 for(int record=0;record<n;++record){W lambda;for(int& x:lambda)input>>x;int dim,rows;input>>dim>>rows;Pack pack;pack.dim=dim;
   if(pivots){pack.pivots.resize(dim);for(auto& m:pack.pivots)input>>m;}
   for(int row=0;row<rows;++row){M m;input>>m;Row v(dim);for(int& x:v)x=readrational(input);pack.rows[m]=move(v);}
   out.emplace(lambda,move(pack));
 }
 assert(input);
}
void setup(){
 init();ifstream extra("casimir.dat");for(auto& r:H)for(int& x:r)extra>>x;for(int i=0;i<52;++i)extra>>rev[i]>>conjsign[i];assert(extra);
 for(int e=0;e<52;++e)for(int a=0;a<52;++a)for(auto[b,v]:Lie[e][a])reverse_lie[e][b].push_back({a,v});
 readpack("target-rational.dat",targets,true);readpack("source-rational.dat",sources,false);
 ifstream input("couplings.dat");int n;input>>n;
 for(int record=0;record<n;++record){Task task;for(int& x:task.lambda)input>>x;int count;input>>count>>task.width;int offset=0;
   for(int item=0;item<count;++item){Coupling c;for(int& x:c.mu)input>>x;input>>c.d;c.off=offset;c.target=&targets.at(c.mu);offset+=c.d*c.target->dim;
     c.selected.resize(c.d);for(int& a:c.selected)input>>a;
     int rows;input>>rows;array<Row,52> seeds;for(auto& v:seeds)v.resize(c.d);
     for(int row=0;row<rows;++row){int a;input>>a;for(int& x:seeds[a])x=readrational(input);}
     for(int i=0;i<52;++i){c.top[i].resize(c.d);for(int j=0;j<52;++j)if(B[i][rev[j]])plusrow(c.top[i],seeds[j],B[i][rev[j]]*conjsign[j],c.d);}
     task.couplings.push_back(move(c));
   }
   assert(offset==task.width);tasks.push_back(move(task));
 }
 assert(input&&n==53);
}

const vector<pair<M,int>>& transpose_action(M target,int root){
 auto found=reverse_cache[root].find(target);if(found!=reverse_cache[root].end())return found->second;
 map<M,int> coefficients;M branch=target&~native_mask;target&=native_mask;
 FOR_MASK(target,a){M remainder=target^bit(a);for(auto[b,value]:reverse_lie[root][a])if(!(remainder&bit(b)))
   coefficients[branch|remainder|bit(b)]+=sg(remainder,a)*sg(remainder,b)*value;
 }
 vector<pair<M,int>> out;for(auto[m,value]:coefficients)if(value)out.push_back({m,value});
 return reverse_cache[root].emplace(branch|target,move(out)).first->second;
}

struct CompleteColumn{
 Task& task;Coupling& coupled;int width;array<unordered_map<M,Row>,52> cache;
 CompleteColumn(Task& t,Coupling& c):task(t),coupled(c),width(c.d*c.target->dim){}
 const Row& value(int a,M word){
   auto found=cache[a].find(word);if(found!=cache[a].end())return found->second;
   Row result(width);W weight=task.lambda+w[a];
   if(weight==coupled.mu){
     auto found=coupled.target->rows.find(word);
     if(found!=coupled.target->rows.end())for(int r=0;r<coupled.d;++r)for(int t=0;t<coupled.target->dim;++t)
       result[r*coupled.target->dim+t]=red(int64_t(coupled.top[a][r])*found->second[t]);
   }else{
     int denominator=c2(coupled.mu)-c2(weight);
     if(denominator>0){
       for(int k=0;k<24;++k){int e=pos[k],f=neg[k];
         for(auto[j,coefficient]:Lie[e][a])for(auto[previous,sign]:transpose_action(word,f)){
           auto& row=value(j,previous);int factor=red(int64_t(D[e][f])*coefficient*sign);
           for(int column=0;column<width;++column)result[column]=red(result[column]+int64_t(factor)*row[column]);
         }
       }
       int reciprocal=inv(denominator);for(int& x:result)x=red(int64_t(x)*reciprocal);
     }
   }
   return cache[a].emplace(word,move(result)).first->second;
 }
};

struct FrameNode{int branch=-1,parent=-1,root=-1;};
struct FrameQuery{int branch,colour;vector<pair<int,int>> terms;};
vector<FrameNode>frame;vector<FrameQuery>queries;
void readframe(){
 if(!frame.empty())return;ifstream input("frame.dat");int n,size;input>>n>>size;frame.resize(size);
 for(int i=0;i<n;++i){int id;input>>id;input>>frame[id].branch>>frame[id].parent>>frame[id].root;}
 int count;input>>count;assert(count==104);queries.resize(count);
 for(auto& q:queries){int terms;input>>q.branch>>q.colour>>terms;for(int i=0;i<terms;++i){int id;input>>id;int coefficient=readrational(input);q.terms.push_back({id,coefficient});}}
 assert(input);
}
Family original(W lambda,Pack& source){
 readframe();vector<Tensor> nodes(frame.size());vector<int>done(frame.size());
 function<void(int)>fill=[&](int id){if(done[id])return;auto& node=frame[id];assert(node.branch>=0);
   if(node.parent<0){for(auto&[key,row]:source.rows)if(int(key>>52)==node.branch)nodes[id][key&native_mask]=row;}
   else{fill(node.parent);for(auto&[word,row]:nodes[node.parent])tensor_action(word,node.root,[&](M output,int sign){plusrow(nodes[id][output],row,sign,source.dim);});}
   cleanup(nodes[id]);done[id]=1;
 };
 Family output;
 for(auto& query:queries)for(auto[id,coefficient]:query.terms){
   fill(id);for(auto&[word,row]:nodes[id])plusrow(output[query.colour][word|(M(query.branch)<<52)],row,coefficient,source.dim);
 }
 for(auto& part:output)cleanup(part);return output;
}

pair<vector<Row>,int> solve(vector<Row> matrix,int n,int rhs){
 int determinant=1;
 for(int column=0;column<n;++column){
   int pivot=column;while(pivot<n&&!matrix[pivot][column])++pivot;assert(pivot<n);
   if(pivot!=column){swap(matrix[pivot],matrix[column]);determinant=red(-determinant);}
   int scale=matrix[column][column];determinant=red(int64_t(determinant)*scale);int reciprocal=inv(scale);
   vector<int> nonzero;
   for(int j=column+1;j<n+rhs;++j)if(matrix[column][j]){matrix[column][j]=red(int64_t(matrix[column][j])*reciprocal);nonzero.push_back(j);}
   matrix[column][column]=1;
   for(int row=column+1;row<n;++row)if(matrix[row][column]){
     int coefficient=matrix[row][column];matrix[row][column]=0;
     for(int j:nonzero)matrix[row][j]=red(matrix[row][j]-int64_t(coefficient)*matrix[column][j]);
   }
 }
 vector<Row> result(n,Row(rhs));
 for(int row=n-1;row>=0;--row){
   for(int column=0;column<rhs;++column)result[row][column]=matrix[row][n+column];
   for(int j=row+1;j<n;++j)if(matrix[row][j])for(int column=0;column<rhs;++column)
     result[row][column]=red(result[row][column]-int64_t(matrix[row][j])*result[j][column]);
 }
 return {result,determinant};
}

void check_every_row(Task& task,const vector<Row>& solution,const Family& expected,int rhs,uint64_t& checked){
 Family recovered;
 for(auto& coupled:task.couplings)for(int r=0;r<coupled.d;++r){
   Tensor highest;
   for(auto&[word,row]:coupled.target->rows)for(int t=0;t<coupled.target->dim;++t)if(row[t])
     plusrow(highest[word],solution[coupled.off+r*coupled.target->dim+t],row[t],rhs);
   cleanup(highest);if(highest.empty())continue;
   Family tower;array<int,52>done{};
   function<void(int)>fill=[&](int a){if(done[a]==2)return;assert(done[a]!=1);done[a]=1;W weight=task.lambda+w[a];
     if(weight==coupled.mu){for(auto&[word,row]:highest)if(coupled.top[a][r])plusrow(tower[a][word],row,coupled.top[a][r],rhs);}
     else{int denominator=c2(coupled.mu)-c2(weight);if(denominator>0){
       for(int k=0;k<24;++k){int e=pos[k],f=neg[k];for(auto[j,value]:Lie[e][a]){
         fill(j);for(auto&[word,row]:tower[j])tensor_action(word,f,[&](M target,int sign){plusrow(tower[a][target],row,D[e][f]*value*sign,rhs);});
       }}
       int reciprocal=inv(denominator);for(auto&[word,row]:tower[a])for(int& x:row)x=red(int64_t(x)*reciprocal);
     }}
     cleanup(tower[a]);done[a]=2;
   };
   for(int a=0;a<52;++a){fill(a);for(auto&[word,row]:tower[a])plusrow(recovered[a][word],row,1,rhs);}
 }
 for(int a=0;a<52;++a){
   for(auto&[word,row]:expected[a])plusrow(recovered[a][word],row,-1,rhs);
   checked+=uint64_t(recovered[a].size())*rhs;
   for(auto&[word,row]:recovered[a])for(int x:row)assert(x==0);
 }
}

void calculate(Task& task,const string& directory){
 auto& source=sources.at(task.lambda);int n=task.width,rhs=source.dim;
 auto native=original(task.lambda,source);
 vector<pair<int,M>> coordinates;
 for(auto& c:task.couplings)for(int a:c.selected)for(M word:c.target->pivots)coordinates.push_back({a,word});
 assert(int(coordinates.size())==n&&n>0);
 vector<Row> matrix(n,Row(n+rhs));
 for(int row=0;row<n;++row){auto[a,word]=coordinates[row];auto found=native[a].find(word);if(found!=native[a].end())for(int j=0;j<rhs;++j)matrix[row][n+j]=found->second[j];}
 for(auto& coupled:task.couplings){
   CompleteColumn column(task,coupled);
   for(int row=0;row<n;++row){auto[a,word]=coordinates[row];auto& values=column.value(a,word);copy(values.begin(),values.end(),matrix[row].begin()+coupled.off);}
 }
 auto[solution,determinant]=solve(matrix,n,rhs);
 for(int row=0;row<n;++row)for(int column=0;column<rhs;++column){int64_t value=-matrix[row][n+column];for(int k=0;k<n;++k)value+=int64_t(matrix[row][k])*solution[k][column];assert(red(value)==0);}
 uint64_t checked=0;check_every_row(task,solution,native,rhs,checked);
 ofstream out(directory+"/"+label(task.lambda)+".txt");assert(out);
 out<<n<<" "<<rhs<<" "<<determinant<<" "<<checked<<"\n";
 for(auto& row:solution){for(int j=0;j<rhs;++j)out<<(j?" ":"")<<row[j];out<<"\n";}
 cout<<label(task.lambda)<<" "<<n<<" "<<rhs<<" "<<determinant<<" "<<checked<<" "<<clock()/double(CLOCKS_PER_SEC)<<endl;
 for(auto& cache:reverse_cache)cache.clear();
}
int main(int argc,char**argv){
 assert(argc==5);P=stoi(argv[1]);for(int d=2;d*d<=P;++d)assert(P%d);assert(P>1000&&P<(1<<20));
 setup();int first=stoi(argv[2]),last=stoi(argv[3]);assert(first>=0&&first<=last&&last<int(tasks.size()));
 string directory=argv[4];filesystem::create_directories(directory);
 for(int i=first;i<=last;++i)calculate(tasks[i],directory);
}
