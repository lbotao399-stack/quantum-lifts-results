// Exact checks of EVERY native remaining-transfer coordinate on the
// complete scalar kernel. Sparse rows are merged across all spectator
// types and multiplicities before any equation is tested.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <memory>
#include <queue>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Pair=pair<uint64_t,uint64_t>;using Rat=mpq_class;using Int=mpz_class;
struct Plan{int width,offset;};
struct Reader {
    ifstream stream;long long remaining;int width,offset;Pair key,previous;bool available=false,first=true;vector<Rat> row;
    Reader(const string& path,Plan plan):stream(path) {
        stream>>remaining>>width>>offset;assert(stream&&width==plan.width&&offset==plan.offset);advance();
    }
    void advance() {
        if(!remaining){available=false;string extra;assert(!(stream>>extra));return;}
        stream>>key.first>>key.second;assert(first||previous<key);previous=key;first=false;row.resize(width);
        for(auto& value:row){stream>>value;value.canonicalize();}assert(stream);--remaining;available=true;
    }
};

int main(int argc,char** argv) {
    assert(argc==2);string prefix=argv[1];ifstream manifest(prefix+"/plans.txt");int count,width,copies;
    manifest>>count>>width>>copies;assert(manifest);vector<Plan> plans;int total=0;
    for(int i=0;i<count;++i) {
        int index,type_copies,couplings,offset,plan_width;string label;
        manifest>>index>>label>>type_copies>>couplings>>offset>>plan_width;
        assert(manifest&&index==i&&offset==total&&plan_width==type_copies*couplings);
        plans.push_back({plan_width,offset});total+=plan_width;
    }
    assert(total==width);ifstream input(prefix+"/kernel.txt");int rows,columns;input>>rows>>columns;
    assert(input&&rows==width&&columns==copies);vector<vector<Int>> kernel(width,vector<Int>(copies));
    for(auto& row:kernel)for(auto& value:row){input>>value;assert(input);}
    long long all_rows=0;
    for(int branch=0;branch<5;++branch) {
        vector<unique_ptr<Reader>> readers;using Entry=pair<Pair,int>;
        priority_queue<Entry,vector<Entry>,greater<Entry>> queue;
        for(int i=0;i<count;++i) {
            readers.emplace_back(new Reader(prefix+"/transfer-"+to_string(i)+"-"+to_string(branch)+".txt",plans[i]));
            if(readers.back()->available)queue.push({readers.back()->key,i});
        }
        long long branch_rows=0;
        while(!queue.empty()) {
            Pair key=queue.top().first;vector<Rat> residual(copies);
            do {
                int index=queue.top().second;queue.pop();auto& row=readers[index]->row;
                Int denominator=1;for(auto& value:row)mpz_lcm(denominator.get_mpz_t(),denominator.get_mpz_t(),value.get_den_mpz_t());
                vector<Int> numerator(copies);
                for(int i=0;i<int(row.size());++i)if(row[i]!=0) {
                    Int coefficient=row[i].get_num()*(denominator/row[i].get_den());
                    for(int j=0;j<copies;++j)if(kernel[plans[index].offset+i][j]!=0)
                        mpz_addmul(numerator[j].get_mpz_t(),coefficient.get_mpz_t(),kernel[plans[index].offset+i][j].get_mpz_t());
                }
                for(int j=0;j<copies;++j)if(numerator[j]!=0)residual[j]+=Rat(numerator[j])/denominator;
                readers[index]->advance();if(readers[index]->available)queue.push({readers[index]->key,index});
            }while(!queue.empty()&&queue.top().first==key);
            for(auto& value:residual)assert(value==0);
            ++branch_rows;
        }
        all_rows+=branch_rows;cout<<"complete_native_transfer_branch "<<branch<<" rows "<<branch_rows<<" scalar_copies "<<copies<<endl;
    }
    cout<<"complete_native_transfer_verified rows "<<all_rows<<" highest_input_columns "<<width<<" scalar_copies "<<copies<<endl;
}
