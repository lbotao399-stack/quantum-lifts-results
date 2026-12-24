// Independent exact verification by inverse exterior-transfer preimages.
// No producer, native arithmetic header, or forward-transfer implementation
// is included. Every possible output row is reconstructed from its at most
// four input preimages, with exterior signs derived from occupied positions.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <zlib.h>

#ifdef NDEBUG
#error Exact verification requires assertions
#endif

using Mask = std::uint64_t;
using Coordinate = std::pair<Mask,Mask>;
using RationalRow = std::vector<mpq_class>;

class Lines {
    gzFile stream;
public:
    explicit Lines(const char* path):stream(gzopen(path,"rb")) {
        if (!stream) throw std::runtime_error("Cannot open exact input");
    }
    ~Lines() { gzclose(stream); }
    bool next(std::string& line) {
        line.clear(); char buffer[65536];
        while (gzgets(stream,buffer,sizeof(buffer))) {
            line += buffer;
            if (!line.empty() && line.back() == '\n') {
                line.pop_back(); return true;
            }
        }
        int error; gzerror(stream,&error);
        if (error != Z_OK && error != Z_STREAM_END) throw std::runtime_error("Invalid compressed exact input");
        return !line.empty();
    }
};

struct Input {
    long long count;
    int width,offset;
    std::map<Coordinate,RationalRow> rows;
    Input(const char* path, int first_degree, int second_degree) {
        Lines input(path); std::string line,extra;
        assert(input.next(line)); std::istringstream header(line);
        header >> count >> width >> offset;
        assert(header && count >= 0 && width > 0 && offset >= 0 && !(header >> extra));
        Coordinate previous{};
        for (long long number = 0; number < count; ++number) {
            assert(input.next(line)); std::istringstream fields(line); Coordinate key;
            fields >> key.first >> key.second;
            assert(fields && key.first < (Mask(1)<<52) && key.second < (Mask(1)<<52));
            assert(__builtin_popcountll(key.first) == first_degree);
            assert(__builtin_popcountll(key.second) == second_degree);
            assert(number == 0 || previous < key); previous = key;
            RationalRow coefficients(width);
            for (auto& value : coefficients) { fields >> value; value.canonicalize(); }
            assert(fields && !(fields >> extra));
            assert(std::any_of(coefficients.begin(),coefficients.end(),[](const auto& x){return x != 0;}));
            assert(rows.emplace(key,std::move(coefficients)).second);
        }
        assert(!input.next(line));
    }
};

int main(int argc,char** argv) {
    assert(argc == 3);
    Input candidates(argv[1],3,3),saved(argv[2],2,4);
    assert(candidates.width == saved.width && candidates.offset == saved.offset);
    std::set<Coordinate> possible;
    for (const auto& [key,unused] : candidates.rows) {
        for (int colour = 0; colour < 52; ++colour) {
            const Mask bit = Mask(1)<<colour;
            if ((key.first & bit) && !(key.second & bit))
                possible.emplace(key.first ^ bit,key.second | bit);
        }
    }
    long long nonzero_rows = 0,preimages = 0;
    for (const auto& key : possible) {
        RationalRow expected(candidates.width);
        for (int colour = 0; colour < 52; ++colour) {
            const Mask bit = Mask(1)<<colour;
            if (!(key.second & bit) || (key.first & bit)) continue;
            const Coordinate source{key.first | bit,key.second ^ bit};
            const auto found = candidates.rows.find(source);
            if (found == candidates.rows.end()) continue;
            ++preimages;
            const int sign = (__builtin_popcountll(source.first & (bit-1)) +
                              __builtin_popcountll(key.second & (bit-1))) % 2 ? -1 : 1;
            for (int column = 0; column < candidates.width; ++column)
                expected[column] += sign*found->second[column];
        }
        const bool nonzero = std::any_of(expected.begin(),expected.end(),[](const auto& x){return x != 0;});
        const auto found = saved.rows.find(key);
        if (nonzero) {
            assert(found != saved.rows.end() && found->second == expected);
            ++nonzero_rows;
        } else {
            assert(found == saved.rows.end());
        }
    }
    assert(nonzero_rows == saved.count);
    std::cout << "{\"passed\":true,\"candidate_rows\":" << candidates.count
              << ",\"possible_transfer_rows\":" << possible.size()
              << ",\"saved_nonzero_transfer_rows\":" << saved.count
              << ",\"literal_preimages_checked\":" << preimages
              << ",\"complete_plan_columns\":" << candidates.width
              << ",\"plan_offset\":" << candidates.offset << "}\n";
}
