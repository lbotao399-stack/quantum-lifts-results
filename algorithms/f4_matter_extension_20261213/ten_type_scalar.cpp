// Complete scalar generation through S_(222) tensor exterior cube.
// Sparse native equations are merged by coordinate; every column is retained.
#define main inherited_complete_scalar_pilot_main
#include "scalar_pilot.cpp"
#undef main
#include <filesystem>

struct ScalarPlan {
    Type type;int offset=0,couplings=0,width=0;
    map<M,VQ> seeds;
};
vector<M> all_cubes;
unordered_map<M,W> cube_weights;
Op reverse_lie[52][52];

vector<ScalarPlan> scalar_plans(W target,int& width) {
    vector<ScalarPlan> plans;width=0;
    for(Type type:types) {
        auto found=weights.find(target-type.wt);if(found==weights.end())continue;
        auto& words=found->second;auto kernel=kq(words,type.wt);
        int count=kernel.empty()?0:kernel[0].size();if(!count)continue;
        ScalarPlan plan;plan.type=type;plan.offset=width;plan.couplings=count;
        plan.width=count*type.copies;width+=plan.width;
        for(int i=0;i<int(words.size());++i)
            if(any_of(kernel[i].begin(),kernel[i].end(),[](const QQ& x){return x!=0;}))
                plan.seeds[words[i]]=kernel[i];
        plans.push_back(move(plan));
    }
    return plans;
}

struct CompleteThirdCoupling {
    W target;const ScalarPlan& plan;const QT& scalar;
    unordered_map<M,QT> values;unordered_set<M> seen,visiting;
    CompleteThirdCoupling(W target,const ScalarPlan& plan,const QT& scalar)
        :target(target),plan(plan),scalar(scalar){}
    const QT& value(M word) {
        if(seen.count(word))return values.at(word);
        assert(!visiting.count(word));visiting.insert(word);
        QT& output=values[word];
        auto top=plan.seeds.find(word);
        if(top!=plan.seeds.end()) {
            for(auto& [second,row]:scalar)for(int seed=0;seed<plan.couplings;++seed)
                if(top->second[seed]!=0)
                    plusq(output[second],row,top->second[seed],plan.width,seed*plan.type.copies);
        } else {
            int denominator=c2(plan.type.wt)-c2(target-cube_weights.at(word));
            if(denominator>0)for(int root=0;root<24;++root) {
                int raising_root=pos[root],lowering_root=neg[root];
                FOR_MASK(word,b)for(auto [a,coefficient]:reverse_lie[raising_root][b]) {
                    M rest=word^bit(b);if(rest&bit(a))continue;
                    M previous=rest|bit(a);
                    QQ factor=QQ(-coefficient*sg(word,b)*sg(rest,a)*D[raising_root][lowering_root])/denominator;
                    exciteq(output,value(previous),factor,lowering_root);
                }
            }
        }
        clean(output);visiting.erase(word);seen.insert(word);return output;
    }
};

string path_for(const string& prefix,const string& kind,int plan,int branch) {
    return prefix+"/"+kind+"-"+to_string(plan)+"-"+to_string(branch)+".txt";
}

void write_pair_rows(const string& filename,const PairPoly& rows,const ScalarPlan& plan) {
    ofstream out(filename);assert(out);
    out<<rows.size()<<' '<<plan.width<<' '<<plan.offset<<'\n';
    for(auto& [key,row]:rows) {
        out<<key.first<<' '<<key.second;for(auto& value:row)out<<' '<<value;out<<'\n';
    }
    assert(out);
}

void generate(W target,int expected,const vector<ScalarPlan>& plans,int width,const string& prefix) {
    filesystem::create_directories(prefix);
    ofstream manifest(prefix+"/plans.txt");manifest<<plans.size()<<' '<<width<<' '<<expected<<'\n';
    for(int index=0;index<int(plans.size());++index) {
        const auto& plan=plans[index];
        manifest<<index<<' '<<str(plan.type.wt)<<' '<<plan.type.copies<<' '
                <<plan.couplings<<' '<<plan.offset<<' '<<plan.width<<'\n';manifest.flush();
        auto two_columns=sq(plan.type);
        for(int branch=0;branch<5;++branch) {
            PairPoly transferred;
            if(two_columns[branch].empty()) {
                write_pair_rows(path_for(prefix,"candidate",index,branch),{},plan);
                write_pair_rows(path_for(prefix,"transfer",index,branch),{},plan);
                continue;
            }
            CompleteThirdCoupling coupled(target,plan,two_columns[branch]);
            for(M third:all_cubes)coupled.value(third);
            vector<pair<Pair,const VQ*>> candidates;
            for(auto& [third,value]:coupled.values)for(auto& [second,row]:value) {
                candidates.push_back({{second,third},&row});
                FOR_MASK(second,a)if(!(third&bit(a)))
                    plusq(transferred[{second^bit(a),third|bit(a)}],row,sg(second,a)*sg(third,a));
            }
            tidy(transferred);
            sort(candidates.begin(),candidates.end(),[](auto& a,auto& b){return a.first<b.first;});
            ofstream out(path_for(prefix,"candidate",index,branch));assert(out);
            out<<candidates.size()<<' '<<plan.width<<' '<<plan.offset<<'\n';
            for(auto& entry:candidates) {
                out<<entry.first.first<<' '<<entry.first.second;
                for(auto& value:*entry.second)out<<' '<<value;out<<'\n';
            }
            assert(out);
            write_pair_rows(path_for(prefix,"transfer",index,branch),transferred,plan);
            cerr<<"generated "<<str(target)<<" "<<index<<" "<<branch<<" "<<candidates.size()
                <<" "<<transferred.size()<<" "<<plan.width<<" "<<clock()/CLOCKS_PER_SEC<<endl;
        }
    }
}

struct NativeRows {
    ifstream input;long long remaining;int width,offset;Pair key;VQ row;bool available=false;
    NativeRows(const string& filename,const ScalarPlan& plan):input(filename) {
        input>>remaining>>width>>offset;assert(input&&width==plan.width&&offset==plan.offset);
        advance();
    }
    void advance() {
        if(!remaining){available=false;return;}
        input>>key.first>>key.second;row.resize(width);
        for(auto& x:row){input>>x;x.canonicalize();}
        assert(input);--remaining;available=true;
    }
};

template<class Callback>void merged_rows(const string& prefix,const string& kind,int branch,
                                         const vector<ScalarPlan>& plans,Callback callback) {
    vector<unique_ptr<NativeRows>> readers;
    using Entry=pair<Pair,int>;
    priority_queue<Entry,vector<Entry>,greater<Entry>> queue;
    for(int i=0;i<int(plans.size());++i) {
        readers.emplace_back(new NativeRows(path_for(prefix,kind,i,branch),plans[i]));
        if(readers.back()->available)queue.push({readers.back()->key,i});
    }
    while(!queue.empty()) {
        Pair key=queue.top().first;vector<pair<int,VQ>> contributions;
        do {
            int i=queue.top().second;queue.pop();
            contributions.emplace_back(i,move(readers[i]->row));readers[i]->advance();
            if(readers[i]->available)queue.push({readers[i]->key,i});
        }while(!queue.empty()&&queue.top().first==key);
        callback(key,contributions);
    }
}

int residue(const QQ& value) {
    int numerator=mpz_fdiv_ui(value.get_num_mpz_t(),P);
    int denominator=mpz_fdiv_ui(value.get_den_mpz_t(),P);assert(denominator);
    return red((int64_t)numerator*inv(denominator));
}

void select_rows(int expected,const vector<ScalarPlan>& plans,int width,const string& prefix) {
    P=1000003;Elim independent(width);long long rows=0;
    ofstream selected(prefix+"/selected.txt");selected<<width<<' '<<width-expected<<' '<<expected<<'\n';
    for(int branch=0;branch<5;++branch) {
        merged_rows(prefix,"transfer",branch,plans,[&](Pair key,const vector<pair<int,VQ>>& contributions) {
            VQ row(width);for(auto& [index,part]:contributions)plusq(row,part,1,width,plans[index].offset);
            sparse modular;for(int i=0;i<width;++i)if(row[i]!=0) {
                int value=residue(row[i]);if(value)modular.emplace_back(i,value);
            }
            int before=independent.r;independent.step(modular);
            if(independent.r>before) {
                selected<<branch<<' '<<key.first<<' '<<key.second;
                for(auto& value:row)selected<<' '<<value;selected<<'\n';
            }
            ++rows;
        });
        cerr<<"selected_branch "<<branch<<" rank "<<independent.r<<" rows "<<rows<<endl;
    }
    assert(independent.r==width-expected&&selected);
    ofstream summary(prefix+"/selection.txt");
    summary<<"prime "<<P<<" columns "<<width<<" selected_rank "<<independent.r<<" all_rows "<<rows<<'\n';
}

vector<PairPoly> assemble(int expected,const vector<ScalarPlan>& plans,int width,const string& prefix) {
    ifstream input(prefix+"/kernel.txt");int rows,columns;input>>rows>>columns;
    assert(input&&rows==width&&columns==expected);
    vector<VR> kernel(width,VR(expected));
    for(auto& row:kernel)for(auto& value:row)input>>value;
    assert(input);
    vector<PairPoly> scalar(5);
    for(int branch=0;branch<5;++branch) {
        merged_rows(prefix,"candidate",branch,plans,[&](Pair key,const vector<pair<int,VQ>>& contributions) {
            VQ result(expected);
            for(auto& [index,part]:contributions) {
                ZZ denominator=1;for(auto& value:part)denominator=lcm2(denominator,value.get_den());
                VR numerator(expected);
                for(int i=0;i<int(part.size());++i)if(part[i]!=0) {
                    ZZ coefficient=part[i].get_num()*(denominator/part[i].get_den());
                    for(int j=0;j<expected;++j)if(kernel[plans[index].offset+i][j]!=0)
                        numerator[j]+=coefficient*kernel[plans[index].offset+i][j];
                }
                for(int j=0;j<expected;++j)if(numerator[j]!=0)result[j]+=QQ(numerator[j])/denominator;
            }
            if(any_of(result.begin(),result.end(),[](const QQ& value){return value!=0;}))
                scalar[branch][key]=move(result);
        });
        // Direct native transfer is the full unsampled equation on the
        // reconstructed tensor, with every output colour retained.
        PairPoly transfer;
        for(auto& [word,row]:scalar[branch])FOR_MASK(word.first,a)if(!(word.second&bit(a)))
            plusq(transfer[{word.first^bit(a),word.second|bit(a)}],row,sg(word.first,a)*sg(word.second,a));
        tidy(transfer);assert(transfer.empty());
        for(int simple=0;simple<4;++simple) {
            PairPoly value=scalar[branch];
            for(int power=0;power<q3[branch].wt[simple]+1;++power) {
                PairPoly next;pair_excite(next,value,1,E[simple]);tidy(next);value=move(next);
            }
            assert(value.empty());
        }
        cerr<<"assembled_branch "<<branch<<" rows "<<scalar[branch].size()<<endl;
    }
    ofstream output(prefix+"/scalar.txt");output<<expected<<'\n';
    for(int branch=0;branch<5;++branch)for(auto& [word,row]:scalar[branch]) {
        output<<branch<<' '<<word.first<<' '<<word.second;
        for(auto& value:row)output<<' '<<value;output<<'\n';
    }
    assert(output);return scalar;
}

void mark(W target,int expected,const string& prefix) {
    ifstream input(prefix+"/scalar.txt");int count;input>>count;assert(input&&count==expected);
    vector<PairPoly> scalar(5);int branch;M a,b;
    while(input>>branch>>a>>b) {
        VQ row(expected);for(auto& value:row){input>>value;value.canonicalize();}
        assert(input&&branch>=0&&branch<5);scalar[branch][{a,b}]=move(row);
    }
    Cq coupled(target,W{1,0,0,6});assert(coupled.nc==1);
    auto marked=marked_scalar(coupled,scalar,expected);
    ofstream output(prefix+"/marked.txt");output<<expected<<' '<<marked.size()<<'\n';
    for(auto& [key,row]:marked) {
        auto [branch,colour,first,second]=key;output<<branch<<' '<<colour<<' '<<first<<' '<<second;
        for(auto& value:row)output<<' '<<value;output<<'\n';
    }
    assert(output);cerr<<"marked_complete "<<str(target)<<" "<<expected<<" "<<marked.size()<<endl;
}

int main(int argc,char** argv) {
    assert(argc==8);string stage=argv[1],prefix=argv[7];W target;
    for(int i=0;i<4;++i)target[i]=atoi(argv[i+2]);int expected=atoi(argv[6]);
    startq();
    for(auto& [weight,words]:weights)for(M word:words){all_cubes.push_back(word);cube_weights[word]=weight;}
    for(int root:pos)for(int a=0;a<52;++a)for(auto [b,value]:Lie[root][a])reverse_lie[root][b].emplace_back(a,value);
    int width;auto plans=scalar_plans(target,width);
    if(stage=="generate")generate(target,expected,plans,width,prefix);
    else if(stage=="select")select_rows(expected,plans,width,prefix);
    else if(stage=="assemble")assemble(expected,plans,width,prefix);
    else if(stage=="mark")mark(target,expected,prefix);
    else assert(false);
}
