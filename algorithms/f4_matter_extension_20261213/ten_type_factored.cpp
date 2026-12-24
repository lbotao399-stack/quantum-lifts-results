// Complete S_(222) spectator coordinates for the literal marked map.
// All53 spectator types and all202 copies are retained. The inverse
// reconstructs every original native first-cube coordinate explicitly.
#define main inherited_complete_scalar_pilot_main
#include "scalar_pilot.cpp"
#undef main
#include <iomanip>

using SmallKey=pair<int,M>;
using SmallRows=map<SmallKey,VQ>;
const W fixed_output={1,0,0,6};
const M colour_mask=(M(1)<<52)-1;
Op reversed_actions[24][52];

void small_act(SmallRows& output,const SmallRows& input,int root) {
    for(auto& [key,row]:input) {
        auto [mark,word]=key;
        for(auto [changed,value]:Lie[root][mark])plusq(output[{changed,word}],row,value);
        raising(word,root,[&](M changed,int value){plusq(output[{mark,changed}],row,value);});
    }
    for(auto i=output.begin();i!=output.end();)
        if(any_of(i->second.begin(),i->second.end(),[](const QQ& x){return x!=0;}))++i;
        else i=output.erase(i);
}

void factor(W target,int copies,const string& prefix) {
    ifstream kernel_input(prefix+"/kernel.txt");int width,count;kernel_input>>width>>count;assert(kernel_input&&count==copies);
    vector<VR> kernel(width,VR(copies));for(auto& row:kernel)for(auto& value:row)kernel_input>>value;assert(kernel_input);
    ifstream manifest(prefix+"/plans.txt");int plans,manifest_width,expected;manifest>>plans>>manifest_width>>expected;
    assert(manifest&&manifest_width==width&&expected==copies);
    ofstream output(prefix+"/marked-factored.txt");output<<copies<<' '<<setw(20)<<0<<'\n';
    Cq adjoint(target,fixed_output);assert(adjoint.nc==1);int offset=0,index=0;long long rows=0;
    for(int type_index=0;type_index<int(types.size());++type_index) {
        Type type=types[type_index];auto found=weights.find(target-type.wt);if(found==weights.end())continue;
        auto seeds=kq(found->second,type.wt);int couplings=seeds.empty()?0:seeds[0].size();if(!couplings)continue;
        int plan_index,type_copies,plan_couplings,plan_offset,plan_width;string label;
        manifest>>plan_index>>label>>type_copies>>plan_couplings>>plan_offset>>plan_width;
        assert(manifest&&plan_index==index&&label==str(type.wt)&&type_copies==type.copies&&
               plan_couplings==couplings&&plan_offset==offset&&plan_width==couplings*type.copies);
        QT cube;
        for(int i=0;i<int(found->second.size());++i)
            if(any_of(seeds[i].begin(),seeds[i].end(),[](const QQ& x){return x!=0;}))cube[found->second[i]]=seeds[i];
        QPack seed(1);seed[0]=move(cube);QT marked=xs(adjoint,seed,couplings);SmallRows small;
        for(auto& [key,row]:marked)small[{int((key>>52)&63),key&colour_mask}]=move(row);
        // The complete highest presentation of the full spectator is kept.
        for(int simple=0;simple<4;++simple) {
            SmallRows value=small;
            for(int power=0;power<=type.wt[simple];++power){SmallRows next;small_act(next,value,E[simple]);value=move(next);}
            assert(value.empty());
        }
        for(int copy=0;copy<type.copies;++copy)for(auto& [key,row]:small) {
            VQ value(copies);
            for(int coupling=0;coupling<couplings;++coupling)if(row[coupling]!=0)
                for(int column=0;column<copies;++column)if(kernel[offset+coupling*type.copies+copy][column]!=0)
                    value[column]+=row[coupling]*kernel[offset+coupling*type.copies+copy][column];
            if(!any_of(value.begin(),value.end(),[](const QQ& x){return x!=0;}))continue;
            output<<type_index<<' '<<copy<<' '<<key.first<<' '<<key.second;
            for(auto& coefficient:value)output<<' '<<coefficient;output<<'\n';++rows;
        }
        cerr<<"complete_spectator_type "<<str(target)<<' '<<str(type.wt)<<' '<<type.copies<<' '
            <<couplings<<' '<<small.size()<<' '<<clock()/CLOCKS_PER_SEC<<endl;
        offset+=plan_width;++index;
    }
    assert(index==plans&&offset==width&&output);string extra;assert(!(manifest>>extra));
    output.seekp(0);output<<copies<<' '<<setw(20)<<rows<<'\n';assert(output);
    cout<<"complete_factored_mark "<<str(target)<<" copies "<<copies<<" native_spectator_types "<<types.size()
        <<" native_spectator_copies 202 rows "<<rows<<'\n';
}

struct InverseSpectator {
    Type type;const SmallRows& seed;const QT& scalar;int copies;
    map<SmallKey,QT> value_cache;set<SmallKey> visiting;
    InverseSpectator(Type type,const SmallRows& seed,const QT& scalar,int copies)
        :type(type),seed(seed),scalar(scalar),copies(copies){}
    const QT& value(SmallKey key) {
        auto saved=value_cache.find(key);if(saved!=value_cache.end())return saved->second;
        assert(!visiting.count(key));visiting.insert(key);QT output;
        auto top=seed.find(key);
        if(top!=seed.end()) {
            for(auto& [second,row]:scalar)for(int copy=0;copy<type.copies;++copy)if(row[copy]!=0) {
                VQ coefficients(copies);for(int j=0;j<copies;++j)coefficients[j]=top->second[copy*copies+j];
                plusq(output[second],coefficients,row[copy]);
            }
        } else {
            auto [mark,pair]=key;W weight=w[mark];FOR_MASK(pair,a)weight=weight+w[a];
            int denominator=c2(type.wt)-c2(fixed_output-weight);
            if(denominator>0)for(int root=0;root<24;++root) {
                int raising_root=pos[root],lowering_root=neg[root];
                for(auto [previous,coefficient]:reversed_actions[root][mark])
                    exciteq(output,value({previous,pair}),QQ(-coefficient*D[raising_root][lowering_root])/denominator,lowering_root);
                FOR_MASK(pair,b)for(auto [a,coefficient]:reversed_actions[root][b])
                    if(!((pair^bit(b))&bit(a))) {
                        M rest=pair^bit(b),previous=rest|bit(a);
                        QQ scale=QQ(-coefficient*sg(pair,b)*sg(rest,a)*D[raising_root][lowering_root])/denominator;
                        exciteq(output,value({mark,previous}),scale,lowering_root);
                    }
            }
        }
        clean(output);visiting.erase(key);return value_cache.emplace(key,move(output)).first->second;
    }
};

void reconstruct(int copies,const string& prefix) {
    ifstream input(prefix+"/marked-factored.txt");int columns;long long rows;input>>columns>>rows;assert(input&&columns==copies);
    vector<SmallRows> factors(types.size());
    for(long long i=0;i<rows;++i) {
        int type_index,copy,mark;M pair;input>>type_index>>copy>>mark>>pair;
        assert(input&&type_index>=0&&type_index<int(types.size())&&copy>=0&&copy<types[type_index].copies&&mark>=0&&mark<52&&pop(pair)==2);
        VQ row(copies);for(auto& value:row){input>>value;value.canonicalize();}assert(input);
        plusq(factors[type_index][{mark,pair}],row,1,copies*types[type_index].copies,copy*copies);
    }
    MarkedRows full;vector<M> pairs;
    for(int a=0;a<52;++a)for(int b=a+1;b<52;++b)pairs.push_back(bit(a)|bit(b));
    for(int index=0;index<int(types.size());++index)if(!factors[index].empty()) {
        auto scalar=sq(types[index]);
        for(int branch=0;branch<5;++branch)if(!scalar[branch].empty()) {
            InverseSpectator inverse(types[index],factors[index],scalar[branch],copies);
            for(int mark=0;mark<52;++mark)for(M pair:pairs)
                for(auto& [second,row]:inverse.value({mark,pair}))plusq(full[{branch,mark,second,pair}],row,1);
            cerr<<"inverse_complete_spectator "<<str(types[index].wt)<<' '<<branch<<' '<<full.size()<<' '<<clock()/CLOCKS_PER_SEC<<endl;
        }
    }
    for(auto i=full.begin();i!=full.end();)
        if(any_of(i->second.begin(),i->second.end(),[](const QQ& x){return x!=0;}))++i;
        else i=full.erase(i);
    ofstream output(prefix+"/marked-reconstructed.txt");output<<copies<<' '<<full.size()<<'\n';
    for(auto& [key,row]:full) {
        auto [branch,mark,second,pair]=key;output<<branch<<' '<<mark<<' '<<second<<' '<<pair;
        for(auto& value:row)output<<' '<<value;output<<'\n';
    }
    assert(output);cout<<"complete_native_reconstruction rows "<<full.size()<<'\n';
}

int main(int argc,char** argv) {
    assert(argc==8);startq();string mode=argv[1],prefix=argv[7];W target;
    for(int i=0;i<4;++i)target[i]=atoi(argv[i+2]);int copies=atoi(argv[6]);
    assert(types.size()==53);int all_copies=0;for(auto& type:types)all_copies+=type.copies;assert(all_copies==202);
    for(int root=0;root<24;++root)for(int a=0;a<52;++a)for(auto [b,value]:Lie[pos[root]][a])
        reversed_actions[root][b].emplace_back(a,value);
    if(mode=="factor")factor(target,copies,prefix);
    else if(mode=="reconstruct")reconstruct(copies,prefix);
    else assert(false);
}
