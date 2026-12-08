// Complete two-flavour cohomology with up to two marked slots.
#include <algorithm>
#include <array>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using std::vector;
using Row = vector<int>;
using Table = vector<Row>;
using Weight = std::array<int,3>;
using Triple = std::array<int,3>;
constexpr int prime = 1000003;

int residue(int64_t x) {
    int v = int(x % prime);
    return v < 0 ? v + prime : v;
}
int power(int x, int n) {
    int value = 1;
    for (; n; n /= 2, x = residue(int64_t(x)*x))
        if (n % 2) value = residue(int64_t(value)*x);
    return value;
}
void require(bool test, const char* message) {
    if (!test) throw std::runtime_error(message);
}
struct Samples {
    int64_t state;
    int next() { state = 48271*state % 2147483647; return int(state % prime); }
};
std::string json(int v) { return std::to_string(v); }
template<class T> std::string json(const T& values) {
    std::string out = "[";
    for (const auto& value : values) {
        if (out.size() > 1) out += ",";
        out += json(value);
    }
    return out + "]";
}
std::string objects(const vector<std::string>& records) {
    std::string out = "[";
    for (const auto& s : records) { if (out.size()>1) out += ","; out += s; }
    return out + "]";
}
Row reduce(Table& a, bool all, int* det = nullptr) {
    Row pivots;
    if (det) *det = 1;
    if (a.empty()) return pivots;
    for (size_t j=0; j<a[0].size() && pivots.size()<a.size(); ++j) {
        size_t row=pivots.size(), k=row;
        while (k<a.size() && a[k][j]==0) ++k;
        if (k==a.size()) continue;
        if (k!=row) { std::swap(a[k],a[row]); if (det) *det = residue(-*det); }
        if (det) *det=residue(int64_t(*det)*a[row][j]);
        int inverse=power(a[row][j],prime-2);
        for (size_t c=j;c<a[row].size();++c) a[row][c]=residue(int64_t(a[row][c])*inverse);
        for (size_t i=all?0:row+1;i<a.size();++i) {
            if (i==row || !a[i][j]) continue;
            int scale=a[i][j];
            for (size_t c=j;c<a[i].size();++c)
                a[i][c]=residue(a[i][c]-int64_t(scale)*a[row][c]);
        }
        pivots.push_back(int(j));
    }
    return pivots;
}
int determinant(Table square) {
    int det=1;
    return reduce(square,false,&det).size()==square.size() ? det : 0;
}
struct Minor { Row rows, cols; int det; };
Minor select_minor(const Table& a) {
    if (a.empty()) return {{},{},1};
    Table transpose(a[0].size(),Row(a.size()));
    for (size_t i=0;i<a.size();++i)
        for (size_t j=0;j<a[i].size();++j) transpose[j][i]=a[i][j];
    Row rows=reduce(transpose,false);
    Table selected;
    for (int i:rows) selected.push_back(a[i]);
    Row cols=reduce(selected,false);
    Table square;
    for (int i:rows) { Row r; for (int j:cols) r.push_back(a[i][j]); square.push_back(r); }
    int det=determinant(square);
    require(det!=0,"Singular selected minor");
    return {rows,cols,det};
}
struct Group {
    bool exceptional;
    int rank, size;
    vector<Weight> roots;
    Row degrees;
};
Group root_data(const std::string& name) {
    if (name=="G2") return {true,2,7,{{1,0,0},{0,1,0},{1,1,0},{1,2,0},{1,3,0},{2,3,0}},{2,6}};
    if (name=="Sp3") return {false,3,6,{{1,0,0},{0,1,0},{0,0,1},{1,1,0},{0,1,1},
                                       {1,1,1},{0,2,1},{1,2,1},{2,2,1}},{2,4,6}};
    throw std::runtime_error("Unsupported group");
}
Weight add(Weight a, Weight b, int scale=1) {
    for (int j=0;j<3;++j) a[j]+=scale*b[j];
    return a;
}
Row cochain_series(const Group& g, int even, int odd, int last) {
    Weight zero{};
    vector<Weight> adj(g.rank,zero);
    for (auto w:g.roots) { adj.push_back(w); adj.push_back(add(zero,w,-1)); }
    std::map<Weight,int> weights;
    auto count=[&](Weight w) {
        if (*std::max_element(w.begin(),w.end())<=0) ++weights[add(zero,w,-1)];
    };
    if (!even && !odd) count(zero);
    else if (even+odd==1) { for (auto w:adj) count(w); }
    else {
        for (size_t i=0;i<adj.size();++i) {
            size_t first=even==2 ? i : (odd==2 ? i+1 : 0);
            for (size_t j=first;j<adj.size();++j) count(add(adj[i],adj[j]));
        }
    }
    Weight bound{};
    for (auto [w,n]:weights) for (int j=0;j<3;++j) bound[j]=std::max(bound[j],w[j]);
    std::map<std::pair<Weight,int>,int> coeff{{{zero,0},1}};
    for (auto root:g.roots) {
        auto next=coeff;
        for (auto [key,n]:coeff) {
            Weight w=key.first;
            for (int k=1;;++k) {
                w=add(w,root);
                if (w[0]>bound[0]||w[1]>bound[1]||w[2]>bound[2]) break;
                next[{w,key.second+k}]+=n;
                next[{w,key.second+k-1}]-=n;
            }
        }
        coeff=std::move(next);
    }
    Row series(last+1);
    for (auto [key,n]:coeff) if (key.second<=last) series[key.second]+=n*weights[key.first];
    for (int d:g.degrees) for (int t=d;t<=last;++t) series[t]+=series[t-d];
    return series;
}

using Basis = vector<vector<Triple>>;
Basis colour_basis(const Group& g) {
    Basis out;
    if (!g.exceptional) {
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) out.push_back({{i,j,1},{j+3,i+3,-1}});
        for (int i=0;i<3;++i) for (int j=i;j<3;++j) for (int offset:{0,3}) {
            vector<Triple> v{{i+offset,j+3-offset,1}};
            if (i!=j) v.push_back({j+offset,i+3-offset,1});
            out.push_back(v);
        }
        return out;
    }
    int phi[7][7][7]={};
    for (auto term:vector<std::array<int,4>>{{0,1,2,1},{0,3,4,1},{0,5,6,1},{1,3,5,1},
                                            {1,4,6,-1},{2,3,6,-1},{2,4,5,-1}}) {
        Triple order{term[0],term[1],term[2]};
        do {
            int inv=(order[0]>order[1])+(order[0]>order[2])+(order[1]>order[2]);
            phi[order[0]][order[1]][order[2]]=inv%2 ? -term[3] : term[3];
        } while (std::next_permutation(order.begin(),order.end()));
    }
    vector<std::pair<int,int>> pairs;
    for (int i=0;i<7;++i) for (int j=i+1;j<7;++j) pairs.emplace_back(i,j);
    Table equations;
    for (int i=0;i<7;++i) for (int j=i+1;j<7;++j) for (int k=j+1;k<7;++k) {
        Row row;
        for (auto [a,b]:pairs) {
            int t=(i==b)*phi[a][j][k]-(i==a)*phi[b][j][k]
                  +(j==b)*phi[i][a][k]-(j==a)*phi[i][b][k]
                  +(k==b)*phi[i][j][a]-(k==a)*phi[i][j][b];
            row.push_back(t);
        }
        equations.push_back(row);
    }
    auto reduced=equations;
    for (auto& row:reduced) for (auto& c:row) c=residue(c);
    Row pivots=reduce(reduced,true);
    require(pivots.size()==7,"Wrong G2 colour rank");
    for (int i=0;i<21;++i) if (std::find(pivots.begin(),pivots.end(),i)==pivots.end()) {
        Row v(21); v[i]=1;
        for (size_t j=0;j<pivots.size();++j) {
            int c=residue(-reduced[j][i]); v[pivots[j]]=c>prime/2?c-prime:c;
        }
        for (auto& eq:equations) require(std::inner_product(v.begin(),v.end(),eq.begin(),0)==0,"Invalid integral G2 basis");
        vector<Triple> sparse;
        for (int j=0;j<21;++j) if (v[j]) {
            auto [a,b]=pairs[j]; sparse.push_back({a,b,v[j]}); sparse.push_back({b,a,-v[j]});
        }
        out.push_back(sparse);
    }
    return out;
}
struct Matrix {
    int n; std::array<int,49> data{};
    int& at(int i,int j) { return data[i*7+j]; }
    int at(int i,int j) const { return data[i*7+j]; }
    int trace() const { int64_t t=0; for (int i=0;i<n;++i) t+=at(i,i); return residue(t); }
};
Matrix operator*(const Matrix& a,const Matrix& b) {
    Matrix out{a.n};
    for (int i=0;i<a.n;++i) for (int j=0;j<a.n;++j) {
        int64_t t=0; for (int k=0;k<a.n;++k) t+=int64_t(a.at(i,k))*b.at(k,j);
        out.at(i,j)=residue(t);
    }
    return out;
}
struct Frame { vector<Matrix> x; Row traces; Matrix commutator,psi; };
vector<Frame> frames(const Group& g,int count,int last) {
    auto basis=colour_basis(g);
    Samples rng{791103};
    auto field=[&]() {
        Matrix x{g.size};
        for (auto& v:basis) { int c=rng.next(); for (auto [i,j,t]:v) x.at(i,j)=residue(x.at(i,j)+int64_t(c)*t); }
        return x;
    };
    vector<Frame> out;
    for (int n=0;n<count;++n) {
        Matrix x=field(), y=field(), psi=field(), c=x*y, yx=y*x, identity{g.size};
        for (size_t j=0;j<c.data.size();++j) c.data[j]=residue(c.data[j]-yx.data[j]);
        for (int i=0;i<g.size;++i) identity.at(i,i)=1;
        Frame f{{identity},{g.size},c,psi};
        for (int i=1;i<=last;++i) { f.x.push_back(f.x.back()*x); f.traces.push_back(f.x.back().trace()); }
        out.push_back(std::move(f));
    }
    return out;
}
void partitions(int total,int minimum,Row& part,Table& out) {
    if (!total) out.push_back(part);
    for (int d=minimum;d<=total;d+=2) { part.push_back(d); partitions(total-d,d,part,out); part.pop_back(); }
}
Table partitions(int total) { Table out; Row part; partitions(total,2,part,out); return out; }
struct Source { int a,b; Row scalars; };
std::string boundary(int degree,int expected,const vector<Frame>& frames) {
    vector<Source> src;
    for (int a=0;a<degree-3;++a) for (int b=a+1;b<=degree-4-a;++b)
        for (auto tail:partitions(degree-4-a-b)) src.push_back({a,b,std::move(tail)});
    auto evaluate=[&](const Source& s,const Frame& f,bool literal) {
        const auto &a=f.x[s.a], &b=f.x[s.b], &c=f.commutator, &p=f.psi;
        int first=(c*a*p*b).trace();
        int second=literal?(p*a*c*b).trace():(c*b*p*a).trace();
        int v=residue(first-second); for (int j:s.scalars) v=residue(int64_t(v)*f.traces[j]);
        return v;
    };
    Table values(src.size());
    for (size_t i=0;i<src.size();++i) for (int j=0;j<expected+5;++j) values[i].push_back(evaluate(src[i],frames[j],false));
    auto minor=select_minor(values);
    require(int(minor.rows.size())==expected,"Incomplete source minor");
    Table check; vector<std::string> recipes;
    for (int i:minor.rows) {
        Row r; for (int j:minor.cols) r.push_back(evaluate(src[i],frames[j],true)); check.push_back(r);
        recipes.push_back("["+json(src[i].a)+","+json(src[i].b)+","+json(src[i].scalars)+"]");
    }
    require(determinant(check)==minor.det,"Literal boundary check failed");
    return "{\"rank\":"+json(expected)+",\"sources\":"+objects(recipes)+",\"columns\":"+json(minor.cols)+",\"determinant\":"+json(minor.det)+"}";
}

struct Line { int x,y; Weight weight; };
using Point = vector<Line>;
vector<Point> cartans(const Group& g,int count) {
    vector<Weight> positive;
    for (int i=0;i<g.rank;++i) { Weight w{}; w[i]=1; positive.push_back(w); }
    if (g.exceptional) positive.push_back({-1,-1,0});
    auto weights=positive;
    for (auto w:positive) weights.push_back(add({},w,-1));
    if (g.exceptional) weights.push_back({});
    Samples rng{308111}; vector<Point> out;
    for (int n=0;n<count;++n) {
        Weight x{},y{};
        for (int i=0;i<g.rank;++i) x[i]=rng.next();
        for (int i=0;i<g.rank;++i) y[i]=rng.next();
        Point p;
        for (auto w:weights) {
            p.push_back({residue(std::inner_product(x.begin(),x.end(),w.begin(),int64_t(0))),
                         residue(std::inner_product(y.begin(),y.end(),w.begin(),int64_t(0))),w});
        }
        out.push_back(p);
    }
    return out;
}
using Recipe = vector<Triple>;
int factor(Triple f,const Point& point,int axis,bool literal) {
    auto [degree,t,odd]=f;
    int length=degree-odd;
    int64_t sum=0;
    for (auto [x,y,w]:point) {
        int v;
        if (literal) {
            int constant=1,linear=0;
            for (int k=0;k<length;++k) {
                linear=residue(int64_t(linear)*x+int64_t(constant)*y);
                constant=residue(int64_t(constant)*x);
            }
            v=t?linear:constant;
        } else {
            v=t?residue(int64_t(length)*power(x,length-1)%prime*y):power(x,length);
        }
        sum+=int64_t(v)*(odd?w[axis]:1);
    }
    return residue(sum);
}
std::string products(int degree,int b,int expected,const vector<Point>& points,int rank) {
    std::set<Recipe> recipes;
    for (int d=2;d<degree;d+=2) for (int t=0;t<b;++t) {
        for (auto tail:partitions(degree-1-d)) {
            if (tail.empty()) continue;
            int marked=b-1-t;
            for (int j=0;j<(marked?int(tail.size()):1);++j) {
                Recipe r;
                for (int i=0;i<int(tail.size());++i) r.push_back({tail[i],marked && i==j,0});
                std::sort(r.begin(),r.end()); r.push_back({d,t,1}); recipes.insert(std::move(r));
            }
        }
    }
    vector<Recipe> all(recipes.begin(),recipes.end());
    Table values(all.size());
    for (int j=0;j<expected/rank+5;++j) {
        std::map<Triple,Row> cache;
        for (size_t i=0;i<all.size();++i) {
            Row row(rank,1);
            for (auto f:all[i]) {
                if (!cache.count(f)) {
                    Row v; for (int k=0;k<rank;++k) v.push_back(factor(f,points[j],k,false)); cache[f]=v;
                }
                for (int k=0;k<rank;++k) row[k]=residue(int64_t(row[k])*cache[f][k]);
            }
            values[i].insert(values[i].end(),row.begin(),row.end());
        }
    }
    auto minor=select_minor(values);
    require(int(minor.rows.size())==expected,"Incomplete Cartan product minor");
    vector<Recipe> witness; Table check;
    for (int i:minor.rows) {
        witness.push_back(all[i]); Row row;
        for (int j:minor.cols) {
            int v=1;
            for (auto f:all[i]) v=residue(int64_t(v)*factor(f,points[j/rank],j%rank,true));
            row.push_back(v);
        }
        check.push_back(row);
    }
    require(determinant(check)==minor.det,"Literal Cartan coefficient check failed");
    return "{\"rank\":"+json(expected)+",\"witnesses\":"+json(witness)+",\"columns\":"+json(minor.cols)+",\"determinant\":"+json(minor.det)+"}";
}
struct Block { int level,b; Row dims,ranks,h,highest; };
int64_t cpu_ns() {
    timespec now;
    require(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&now)==0,"Process CPU clock failed");
    return int64_t(now.tv_sec)*1000000000+now.tv_nsec;
}
void calculate(const std::string& name,const vector<int>& levels,const std::filesystem::path& folder) {
    int64_t start=cpu_ns();
    auto group=root_data(name);
    int last=levels.back()/2, max_boundary=0,max_product=0;
    std::map<std::pair<int,int>,Row> series;
    vector<Block> blocks;
    for (int level:levels) {
        Row previous;
        for (int b=0;b<=2;++b) {
            Block row{level,b,{},{},{},{}};
            for (int s=0;s<=b;++s) {
                std::pair<int,int> key{b-s,s};
                if (!series.count(key)) series[key]=cochain_series(group,b-s,s,last);
                row.dims.push_back(series[key][level/2-b-s]);
                row.ranks.push_back(s==2?row.dims.back():0);
            }
            require(row.dims[0]==0,"Odd scalar block is nonempty");
            for (int s=0;s<=b;++s) {
                int h=row.dims[s]-row.ranks[s]-(s<b?row.ranks[s+1]:0);
                require(h>=0 && (s==1||!h),"Contradictory ranks");
                row.h.push_back(h); row.highest.push_back(h-(s<int(previous.size())?previous[s]:0));
                max_product=std::max(max_product,h);
            }
            previous=row.h;
            max_boundary=std::max(max_boundary,row.ranks.back());
            blocks.push_back(std::move(row));
        }
    }
    int64_t character_ns=cpu_ns()-start;
    start=cpu_ns();
    auto samples=frames(group,max_boundary+5,last);
    auto points=cartans(group,max_product/group.rank+5);
    int64_t frame_ns=cpu_ns()-start,product_ns=0,boundary_ns=0;
    vector<std::string> answers,certificates;
    for (const Block& r:blocks) {
        std::string cert="{";
        if (r.b) {
            start=cpu_ns();
            cert+="\"products\":"+products(r.level/2,r.b,r.h[1],points,group.rank);
            product_ns+=cpu_ns()-start;
        }
        if (r.b==2) {
            start=cpu_ns();
            cert+=",\"boundary\":"+boundary(r.level/2,r.ranks[2],samples);
            boundary_ns+=cpu_ns()-start;
        }
        certificates.push_back(cert+"}");
        answers.push_back("{\"level\":"+json(r.level)+",\"b\":"+json(r.b)+",\"cochains\":"+json(r.dims)+",\"outgoing\":"+json(r.ranks)+
                          ",\"cohomology\":"+json(r.h)+",\"proper\":"+json(r.h)+",\"fortuitous\":"+json(Row(r.h.size(),0))+
                          ",\"highest\":"+json(r.highest)+"}");
    }
    start=cpu_ns();
    require(std::filesystem::create_directories(folder),"Output must be a fresh directory");
    std::ofstream answer(folder/"answer.json"), certificate(folder/"certificate.json");
    answer<<"{\"group\":\""<<name<<"\",\"rows\":"<<objects(answers)<<"}\n";
    certificate<<"{\"native_seed\":791103,\"cartan_seed\":308111,\"prime\":"<<prime<<",\"certificates\":"<<objects(certificates)<<"}\n";
    answer.close(); certificate.close();
    require(bool(answer)&&bool(certificate),"Failed to persist the complete result");
    int64_t output_ns=cpu_ns()-start;
    std::ofstream timing(folder/"stages.json");
    timing<<"{\"characters\":"<<character_ns<<",\"input_frames\":"<<frame_ns
          <<",\"products_and_checks\":"<<product_ns<<",\"boundaries_and_checks\":"
          <<boundary_ns<<",\"serialization\":"<<output_ns<<"}\n";
    timing.close();
    require(bool(timing),"Failed to persist stage times");
}
int main(int argc,char** argv) {
    try {
        if (argc<4) throw std::runtime_error("Usage: two_impurity_native GROUP FRESH_OUTPUT LEVEL...");
        Row levels;
        for (int j=3;j<argc;++j) {
            int n=std::stoi(argv[j]);
            require(n>=18 && n<=30 && n%4==2 && (levels.empty() || levels.back()<n),
                    "Supply increasing registered odd-degree levels");
            levels.push_back(n);
        }
        calculate(argv[1],levels,argv[2]);
        return 0;
    } catch (const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
}
