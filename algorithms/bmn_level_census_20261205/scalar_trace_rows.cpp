// Common half-word evaluation on integral seven-dimensional G2 matrix assignments.
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace {
constexpr int size = 7;
constexpr int batch = 16;
constexpr unsigned prime = 251;
using Lane = std::array<uint16_t,batch>;
using Matrix = std::array<Lane,size*size>;

Matrix multiply(const Matrix& left, const Matrix& right) {
    Matrix output;
    for (int i=0; i<size; ++i) {
        for (int j=0; j<size; ++j) {
            std::array<unsigned,batch> acc{};
            for (int k=0; k<size; ++k) {
                const auto& a = left[i*size+k];
                const auto& b = right[k*size+j];
                for (int s=0; s<batch; ++s) acc[s] += unsigned(a[s])*b[s];
            }
            for (int s=0; s<batch; ++s) output[i*size+j][s] = acc[s] % prime;
        }
    }
    return output;
}
}

extern "C" int scalar_values(int points, const uint16_t* input, int nodes, const int* parent,
        const int* letter, int traces, const int* first, const int* second, const int* signs,
        int words, const int* offsets, const int* factors, uint16_t* output) {
    if (points<1 || nodes<1 || traces<1 || words<1 || offsets[0]!=0) return 1;
    for (int i=1; i<nodes; ++i)
        if (parent[i]<0 || parent[i]>=i || letter[i]<0 || letter[i]>=3) return 2;
    for (int i=0; i<traces; ++i)
        if (first[i]<0 || first[i]>=nodes || second[i]<0 || second[i]>=nodes
                || (signs[i]!=1 && signs[i]!=-1)) return 3;
    for (int i=0; i<words; ++i) {
        if (offsets[i+1]<=offsets[i]) return 4;
        for (int j=offsets[i]; j<offsets[i+1]; ++j) if (factors[j]<0 || factors[j]>=traces) return 5;
    }
    std::vector<Matrix> prefix(nodes);
    std::vector<Lane> values(traces);
    for (int i=0; i<size; ++i) prefix[0][i*size+i].fill(1);
    for (int start=0; start<points; start+=batch) {
        const int count=std::min(batch,points-start);
        std::array<Matrix,3> letters{};
        for (int s=0; s<count; ++s)
            for (int l=0; l<3; ++l)
                for (int j=0; j<size*size; ++j)
                    letters[l][j][s]=input[((start+s)*3+l)*size*size+j];
        for (int i=1; i<nodes; ++i)
            prefix[i] = parent[i] ? multiply(prefix[parent[i]],letters[letter[i]]) : letters[letter[i]];
        for (int i=0; i<traces; ++i) {
            const auto& a=prefix[first[i]];
            const auto& b=prefix[second[i]];
            std::array<unsigned,batch> acc{};
            for (int k=0; k<size*size; ++k)
                for (int s=0; s<batch; ++s) acc[s] += unsigned(a[k][s])*b[k][s];
            for (int s=0; s<batch; ++s) {
                unsigned v=acc[s]%prime;
                values[i][s]=signs[i]>0 || !v ? v : prime-v;
            }
        }
        for (int i=0; i<words; ++i) {
            Lane result=values[factors[offsets[i]]];
            for (int j=offsets[i]+1; j<offsets[i+1]; ++j)
                for (int s=0; s<batch; ++s) result[s]=unsigned(result[s])*values[factors[j]][s]%prime;
            std::copy_n(result.begin(),count,output+size_t(i)*points+start);
        }
    }
    return 0;
}
