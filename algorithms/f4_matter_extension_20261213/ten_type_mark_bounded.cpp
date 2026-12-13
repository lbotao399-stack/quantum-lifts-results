// Same complete native map, evaluated in bounded column batches.
// Each input copy and each output row is retained. Only one first-cube
// branch and one batch of adjoint descendant coefficients coexist.
#define main inherited_complete_scalar_pilot_main
#include "scalar_pilot.cpp"
#undef main
#include <iomanip>

int main(int argc,char** argv) {
    assert(argc==9);startq();W target;
    for(int i=0;i<4;++i)target[i]=atoi(argv[i+1]);
    int expected=atoi(argv[5]),batch=atoi(argv[6]);assert(batch>0&&batch<=expected);
    ifstream input(argv[7]);ofstream output(argv[8]);assert(input&&output);
    int count;input>>count;assert(count==expected);
    Cq coupled(target,W{1,0,0,6});assert(coupled.nc==1);
    output<<expected<<' '<<setw(20)<<0<<'\n';
    long long all_rows=0;int current=-1;PairPoly branch_rows;
    auto process=[&]() {
        if(current<0)return;
        MarkedRows marked;
        for(int offset=0;offset<expected;offset+=batch) {
            int width=min(batch,expected-offset);vector<PairPoly> sliced(5);
            for(auto& [word,row]:branch_rows) {
                VQ part(row.begin()+offset,row.begin()+offset+width);
                if(any_of(part.begin(),part.end(),[](const QQ& x){return x!=0;}))
                    sliced[current][word]=move(part);
            }
            auto values=marked_scalar(coupled,sliced,width);
            for(auto& [key,row]:values)plusq(marked[key],row,1,expected,offset);
            cerr<<"marked_batch "<<str(target)<<' '<<current<<' '<<offset<<' '<<width<<' '
                <<values.size()<<' '<<clock()/CLOCKS_PER_SEC<<endl;
        }
        for(auto& [key,row]:marked) {
            auto [branch,colour,first,second]=key;
            output<<branch<<' '<<colour<<' '<<first<<' '<<second;
            for(auto& value:row)output<<' '<<value;output<<'\n';
        }
        assert(output);all_rows+=marked.size();branch_rows.clear();
        cerr<<"marked_branch_complete "<<str(target)<<' '<<current<<' '<<marked.size()<<endl;
    };
    int branch;M first,second;
    while(input>>branch>>first>>second) {
        assert(branch>=0&&branch<5&&branch>=current);
        VQ row(expected);for(auto& value:row){input>>value;value.canonicalize();}
        assert(input);
        if(branch!=current){process();current=branch;}
        assert(!branch_rows.count({first,second}));branch_rows[{first,second}]=move(row);
    }
    assert(input.eof());process();
    output.seekp(0);output<<expected<<' '<<setw(20)<<all_rows<<'\n';assert(output);
    cerr<<"complete_bounded_mark "<<str(target)<<' '<<expected<<' '<<all_rows<<endl;
}
