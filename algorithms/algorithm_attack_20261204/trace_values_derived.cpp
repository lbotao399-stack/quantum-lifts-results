// Exact trace evaluation by caching both halves of each requested necklace.
// Generic parity-labelled matrices; there is no Q0 rule or projector here.
// The caller supplies literal Q0 letter matrices computed independently.
#include <algorithm>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr std::int64_t prime=1000003;
thread_local std::string error_message;
using Word=std::vector<std::uint8_t>;
struct Value { int degree=0; std::vector<std::int64_t> entries; };
struct Pair { int left,right,sign; };

void combinations(int k,int count,int next,int mask,std::vector<int>& out) {
    if(!count){out.push_back(mask);return;}
    for(int j=next;j<=k-count;++j)combinations(k,count-1,j+1,mask|(1<<j),out);
}
std::int64_t residue(std::int64_t value){value%=prime;return value<0?value+prime:value;}

Value multiply(const Value& left,int letter,int begin,int points,int k,
               const int* parities,const std::int64_t* offsets,const std::int64_t* matrices,
               const std::vector<std::vector<int>>& masks,
               const std::vector<std::vector<int>>& indices) {
    int odd=parities[letter],degree=left.degree+odd;
    if(degree>k)throw std::runtime_error("exterior degree exceeds frame");
    int old_components=masks[left.degree].size(),components=masks[degree].size();
    const auto* right=matrices+offsets[letter]+(std::size_t)begin*(odd?k:1)*49;
    Value result;result.degree=degree;result.entries.resize((std::size_t)points*components*49);
    for(int point=0;point<points;++point)for(int component=0;component<components;++component){
        auto* out=result.entries.data()+((std::size_t)point*components+component)*49;
        for(int row=0;row<7;++row)for(int column=0;column<7;++column){
            std::int64_t total=0;
            if(!odd){
                const auto* a=left.entries.data()+((std::size_t)point*old_components+component)*49;
                const auto* b=right+(std::size_t)point*49;
                for(int inner=0;inner<7;++inner)total+=a[row*7+inner]*b[inner*7+column];
            }else{
                int mask=masks[degree][component];
                for(int generator=0;generator<k;++generator){
                    if(!(mask&(1<<generator)))continue;
                    int previous=indices[left.degree][mask^(1<<generator)];
                    const auto* a=left.entries.data()+((std::size_t)point*old_components+previous)*49;
                    const auto* b=right+((std::size_t)point*k+generator)*49;
                    std::int64_t term=0;
                    for(int inner=0;inner<7;++inner)term+=a[row*7+inner]*b[inner*7+column];
                    total+=(__builtin_popcount((unsigned)mask>>(generator+1))&1)?-term:term;
                }
            }
            out[row*7+column]=residue(total);
        }
    }
    return result;
}
}

extern "C" const char* derived_trace_error(){return error_message.c_str();}
extern "C" int derived_trace_values(int points,int k,int count,int alphabet,const int* parities,
    const std::int64_t* letter_offsets,const std::int64_t* matrices,
    const std::int64_t* word_offsets,const std::uint8_t* encoded,
    const std::int64_t* output_offsets,std::int64_t* output){
    try{
        if(points<1||k<0||k>12||count<0||alphabet<1)throw std::runtime_error("invalid dimensions");
        static_assert(49LL*924*(prime-1)*(prime-1)<INT64_MAX);
        std::vector<std::vector<int>> masks(k+1),indices(k+1);
        for(int degree=0;degree<=k;++degree){
            combinations(k,degree,0,0,masks[degree]);indices[degree].assign(1<<k,-1);
            for(int i=0;i<(int)masks[degree].size();++i)indices[degree][masks[degree][i]]=i;
        }
        std::vector<Word> words;std::map<Word,int> half_index;
        for(int i=0;i<count;++i){
            Word word(encoded+word_offsets[i],encoded+word_offsets[i+1]);
            if(word.size()<2)throw std::runtime_error("necklace must have at least two letters");
            for(int letter:word)if(letter>=alphabet)throw std::runtime_error("unknown letter");
            auto middle=word.begin()+word.size()/2;
            half_index.emplace(Word(word.begin(),middle),0);half_index.emplace(Word(middle,word.end()),0);
            words.push_back(std::move(word));
        }
        std::vector<Word> halves;std::size_t bytes_per_point=0;
        for(auto& item:half_index){
            item.second=halves.size();halves.push_back(item.first);
            int degree=0;for(int letter:item.first)degree+=parities[letter];
            if(degree>k)throw std::runtime_error("half degree exceeds frame");
            bytes_per_point+=masks[degree].size()*49*sizeof(std::int64_t);
        }
        int chunk=std::max(1,std::min(16,(int)((32ULL<<20)/std::max(std::size_t(1),bytes_per_point))));
        std::vector<int> left_index(count),right_index(count);
        for(int i=0;i<count;++i){
            auto middle=words[i].begin()+words[i].size()/2;
            left_index[i]=half_index.at(Word(words[i].begin(),middle));right_index[i]=half_index.at(Word(middle,words[i].end()));
        }
        std::map<std::pair<int,int>,std::vector<std::vector<Pair>>> tables;
        auto table=[&](int ld,int rd)->const std::vector<std::vector<Pair>>&{
            auto key=std::make_pair(ld,rd);auto found=tables.find(key);if(found!=tables.end())return found->second;
            int degree=ld+rd;if(degree>k)throw std::runtime_error("trace degree exceeds frame");
            std::vector<std::vector<Pair>> pairs(masks[degree].size());
            for(int component=0;component<(int)masks[degree].size();++component){
                int mask=masks[degree][component],left=mask;
                while(true){
                    if(__builtin_popcount((unsigned)left)==ld){
                        int right=mask^left,inversions=0;
                        for(int bit=0;bit<k;++bit)if(left&(1<<bit))inversions+=__builtin_popcount((unsigned)(right&((1<<bit)-1)));
                        pairs[component].push_back({indices[ld][left],indices[rd][right],inversions%2?-1:1});
                    }
                    if(!left)break;left=(left-1)&mask;
                }
            }
            return tables.emplace(key,std::move(pairs)).first->second;
        };
        for(int begin=0;begin<points;begin+=chunk){
            int number=std::min(chunk,points-begin);std::vector<Value> values(halves.size()),stack;Word previous;
            for(int index=0;index<(int)halves.size();++index){
                const Word& word=halves[index];int common=0;
                while(common<(int)word.size()&&common<(int)previous.size()&&word[common]==previous[common])++common;
                stack.resize(common);
                if(stack.empty()){
                    int letter=word[0],odd=parities[letter];Value value;value.degree=odd;
                    std::size_t size=(std::size_t)number*(odd?k:1)*49;
                    const auto* first=matrices+letter_offsets[letter]+(std::size_t)begin*(odd?k:1)*49;
                    value.entries.assign(first,first+size);stack.push_back(std::move(value));
                }
                for(int position=stack.size();position<(int)word.size();++position)
                    stack.push_back(multiply(stack.back(),word[position],begin,number,k,parities,letter_offsets,matrices,masks,indices));
                values[index]=stack.back();previous=word;
            }
            for(int index=0;index<count;++index){
                const auto& left=values[left_index[index]];const auto& right=values[right_index[index]];
                const auto& pairs=table(left.degree,right.degree);
                int components=pairs.size(),lc=masks[left.degree].size(),rc=masks[right.degree].size();
                if(output_offsets[index+1]-output_offsets[index]!=(std::int64_t)points*components)throw std::runtime_error("output layout mismatch");
                for(int point=0;point<number;++point)for(int component=0;component<components;++component){
                    std::int64_t total=0;
                    for(const auto& pair:pairs[component]){
                        const auto* a=left.entries.data()+((std::size_t)point*lc+pair.left)*49;
                        const auto* b=right.entries.data()+((std::size_t)point*rc+pair.right)*49;
                        std::int64_t term=0;
                        for(int row=0;row<7;++row)for(int inner=0;inner<7;++inner)term+=a[row*7+inner]*b[inner*7+row];
                        total+=pair.sign*term;
                    }
                    output[output_offsets[index]+(std::size_t)(begin+point)*components+component]=residue(total);
                }
            }
        }
        return 0;
    }catch(const std::exception& error){error_message=error.what();return 1;}
}
