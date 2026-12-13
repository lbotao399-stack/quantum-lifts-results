// Complete three-column scalar highest vectors and their native marked maps.
#include "../f4_seventh_extension_20261212/core.h"
#include "../f4_seventh_extension_20261212/big.h"
#include "../f4_seventh_extension_20261212/exactscalar.h"

using Pair=pair<M,M>;
using PairPoly=map<Pair,VQ>;
using PairIntegral=map<Pair,int>;

void tidy(PairPoly& value) {
    for(auto p=value.begin();p!=value.end();)
        if(!any_of(p->second.begin(),p->second.end(),[](const QQ& x){return x!=0;}))p=value.erase(p);
        else ++p;
}

template<class Func>void pair_action(Pair word,int root,const Func& emit) {
    raising(word.first,root,[&](M changed,int coefficient){emit(Pair{changed,word.second},coefficient);});
    raising(word.second,root,[&](M changed,int coefficient){emit(Pair{word.first,changed},coefficient);});
}

void pair_power(Pair word,int root,int power,int coefficient,PairIntegral& out) {
    if(!power){out[word]+=coefficient;return;}
    pair_action(word,root,[&](Pair changed,int value){pair_power(changed,root,power-1,coefficient*value,out);});
}

void pair_excite(PairPoly& out,const PairPoly& value,const QQ& coefficient,int root) {
    for(auto& [word,row]:value)
        pair_action(word,root,[&](Pair changed,int value){plusq(out[changed],row,coefficient*value);});
}

PairPoly multiply_columns(const PairPoly& value,const MQ& matrix) {
    PairPoly output;
    int columns=matrix.empty()?0:matrix[0].size();
    for(auto& [word,row]:value) {
        VQ result(columns);
        for(int i=0;i<int(row.size());++i)if(row[i]!=0)plusq(result,matrix[i],row[i]);
        output[word]=move(result);
    }
    tidy(output);return output;
}

vector<Pair> pair_words(W weight) {
    vector<Pair> output;
    for(auto& [first,words]:weights) {
        auto second=weights.find(weight-first);if(second==weights.end())continue;
        for(M a:words)for(M b:second->second)output.emplace_back(a,b);
    }
    return output;
}

PairPoly complete_pair_seed(W total,int branch,int& raw,int& after_powers,int& after_right) {
    W first=q3[branch].wt;
    auto words=pair_words(total-first);raw=words.size();
    if(words.empty()){after_powers=after_right=0;return {};}
    map<tuple<int,M,M>,sparse> equations;
    for(int column=0;column<raw;++column)for(int simple=0;simple<4;++simple) {
        PairIntegral output;
        pair_power(words[column],E[simple],first[simple]+1,1,output);
        for(auto& [word,value]:output)if(value)
            equations[{simple,word.first,word.second}].emplace_back(column,value);
    }
    QS highest(raw);
    for(auto& [key,row]:equations) {
        VQ dense(raw);for(auto [column,value]:row)dense[column]+=value;
        highest.push(dense);
    }
    MQ kernel=highest.kernel();integerbasis(kernel);after_powers=highest.free();
    PairPoly seed;for(int i=0;i<raw;++i)seed[words[i]]=kernel[i];tidy(seed);

    // Adjacent transfer on the second and third scalar columns.
    PairPoly right;
    for(auto& [word,row]:seed)FOR_MASK(word.first,a)if(!(word.second&bit(a)))
        plusq(right[{word.first^bit(a),word.second|bit(a)}],row,sg(word.first,a)*sg(word.second,a));
    tidy(right);QS transfer(after_powers);for(auto& [word,row]:right)transfer.push(row);
    kernel=transfer.kernel();integerbasis(kernel);after_right=transfer.free();
    return multiply_columns(seed,kernel);
}

// One extremal metric coefficient, not an operation on a cochain space.
QQ extremal_coefficient(const IQ& complete_branch,const IQ& two_branch,int colour) {
    ZZ numerator=0;
    for(auto [low_word,low_value]:two_branch.lo)if(!(low_word&bit(colour)))
        for(auto [high_word,high_value]:complete_branch.hi)
            numerator+=ZZ(low_value)*high_value*sg(low_word,colour)*metric(low_word|bit(colour),high_word);
    return QQ(numerator)/complete_branch.norm;
}

using TransferRows=map<tuple<int,M,M>,VQ>;
TransferRows left_transfer(const vector<PairPoly>& input,int width) {
    TransferRows output;
    for(int branch=0;branch<5;++branch) {
        if(input[branch].empty())continue;
        for(int lower=0;lower<2;++lower) {
            PairPoly tower[52];bool seen[52]={};
            function<void(int)> build=[&](int a) {
                if(seen[a])return;seen[a]=true;
                W source=q2[lower].wt-w[a];int denominator=c2(q3[branch].wt)-c2(source);
                if(denominator<0)return;
                if(!denominator) {
                    if(source!=q3[branch].wt)return;
                    QQ coefficient=extremal_coefficient(q3[branch],q2[lower],a);
                    if(coefficient!=0)for(auto& [word,row]:input[branch])plusq(tower[a][word],row,coefficient);
                    return;
                }
                for(int root=0;root<24;++root)for(auto [b,coefficient]:Lie[neg[root]][a]) {
                    build(b);
                    pair_excite(tower[a],tower[b],QQ(coefficient*D[pos[root]][neg[root]])/denominator,pos[root]);
                }
                tidy(tower[a]);
            };
            for(int a=0;a<52;++a) {
                build(a);
                for(auto& [word,row]:tower[a])for(auto [b,twice_inverse]:du[a])if(!(word.first&bit(b)))
                    plusq(output[{lower,word.first|bit(b),word.second}],row,
                          QQ(sg(word.first,b)*twice_inverse)/2,width);
            }
        }
    }
    for(auto p=output.begin();p!=output.end();)
        if(!any_of(p->second.begin(),p->second.end(),[](const QQ& x){return x!=0;}))p=output.erase(p);
        else ++p;
    return output;
}

using MarkedRows=map<tuple<int,int,M,M>,VQ>;
MarkedRows marked_scalar(Cq& coupled,const vector<PairPoly>& input,int copies) {
    MarkedRows output;int width=copies*coupled.nc;
    for(int branch=0;branch<5;++branch) {
        if(input[branch].empty())continue;
        PairPoly tower[52];bool seen[52]={};
        function<void(int)> build=[&](int i) {
            if(seen[i])return;seen[i]=true;
            if(coupled.s[i].size()) {
                for(auto& [word,row]:input[branch])for(int seed=0;seed<coupled.nc;++seed)
                    if(coupled.s[i][seed]!=0)plusq(tower[i][word],row,coupled.s[i][seed],width,seed*copies);
            } else for(auto& step:coupled.st[i]) {
                build(step.j);pair_excite(tower[i],tower[step.j],step.d,step.f);
            }
            tidy(tower[i]);
        };
        for(int i=0;i<52;++i)if(coupled.at[i]) {
            build(i);
            for(auto& [word,row]:tower[i])FOR_MASK(word.second,a)
                for(auto [mark,coefficient]:Lie[i][a])
                    plusq(output[{branch,mark,word.first,word.second^bit(a)}],row,
                          coefficient*sg(word.second,a),width);
        }
    }
    for(auto p=output.begin();p!=output.end();)
        if(!any_of(p->second.begin(),p->second.end(),[](const QQ& x){return x!=0;}))p=output.erase(p);
        else ++p;
    return output;
}

int main(int argc,char** argv) {
    assert(argc==7);startq();W total;for(int i=0;i<4;++i)total[i]=atoi(argv[i+1]);
    int expected=atoi(argv[5]);string prefix=argv[6];
    vector<PairPoly> scalar(5);int raw[5],powers[5],right[5],width=0;
    for(int branch=0;branch<5;++branch) {
        scalar[branch]=complete_pair_seed(total,branch,raw[branch],powers[branch],right[branch]);
        width+=right[branch];
        cerr<<"branch "<<branch<<" raw "<<raw[branch]<<" powers "<<powers[branch]
            <<" right_transfer "<<right[branch]<<endl;
    }
    int offset=0;
    for(int branch=0;branch<5;++branch) {
        for(auto& [word,row]:scalar[branch]){VQ extended(width);plusq(extended,row,1,width,offset);row=move(extended);}
        offset+=right[branch];
    }
    auto left=left_transfer(scalar,width);QS equations(width);
    for(auto& [key,row]:left)equations.push(row);
    auto kernel=equations.kernel();integerbasis(kernel);
    assert(equations.free()==expected);
    for(auto& [key,row]:left)for(int column=0;column<expected;++column) {
        QQ sum=0;for(int i=0;i<width;++i)sum+=row[i]*kernel[i][column];assert(sum==0);
    }
    for(auto& value:scalar)value=multiply_columns(value,kernel);
    QS independence(expected);
    ofstream out(prefix+"-scalar.txt");out<<expected<<'\n';
    for(int branch=0;branch<5;++branch)for(auto& [word,row]:scalar[branch]) {
        independence.push(row);out<<branch<<' '<<word.first<<' '<<word.second;
        for(auto& value:row)out<<' '<<value;out<<'\n';
    }
    assert(independence.free()==0&&out);
    ofstream summary(prefix+"-summary.txt");
    summary<<"highest_weight "<<str(total)<<" scalar_copies "<<expected<<'\n';
    for(int i=0;i<5;++i)summary<<"branch "<<i<<" raw "<<raw[i]<<" powers "<<powers[i]<<" right "<<right[i]<<'\n';
    summary<<"left_input "<<width<<" left_rank "<<equations.basis.size()<<" left_rows "<<left.size()<<'\n';
    for(W mu:next_weights(total)) {
        Cq coupled(total,mu);if(!coupled.nc)continue;
        auto marked=marked_scalar(coupled,scalar,expected);
        QS rank(expected*coupled.nc);for(auto& [key,row]:marked)rank.push(row);
        summary<<"marked "<<str(mu)<<" adjoint_copies "<<coupled.nc<<" rows "<<marked.size()
               <<" rank "<<rank.basis.size()<<'\n';
        ofstream factor(prefix+"-marked-"+str(mu)+".txt");
        factor<<expected<<' '<<coupled.nc<<' '<<marked.size()<<'\n';
        for(auto& [key,row]:marked) {
            auto [branch,colour,first,second]=key;
            factor<<branch<<' '<<colour<<' '<<first<<' '<<second;
            for(auto& value:row)factor<<' '<<value;factor<<'\n';
        }
        assert(factor);
    }
    cerr<<"complete_scalar_pilot "<<str(total)<<" copies "<<expected<<endl;
}
