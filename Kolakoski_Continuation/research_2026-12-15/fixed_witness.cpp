// g++ -O3 -std=c++17 -march=native fixed_witness.cpp -o fixed_witness
// ./fixed_witness 2211211221211212 54 35723829616077 > lag16.csv
//
// Independent check of a specific equal-phase witness. Expand the actual
// intervening word as a stream of bits at every level. There are no phase
// permutation tables here, just a 16-digit alternating run decoder.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <string>

using u64 = std::uint64_t;
using u32 = std::uint32_t;

struct Chunk { u32 data, size; };
struct Pipe { u64 data = 0, length = 0; u32 used = 0; };

struct Decoder {
    const int height;
    const u64 phases;
    std::array<Chunk,65536> dict{};
    std::array<Pipe,64> row{};

    Decoder(int h, u64 p) : height(h), phases(p) {
        for (u32 code = 0; code < dict.size(); ++code)
            dict[code] = decode(code,16);
    }

    static Chunk decode(u32 code, int n) {
        u32 data = 0, size = 0;
        for (int j = 0; j < n; ++j) {
            u32 width = 1 + ((code >> j) & 1);
            if (j & 1) data |= ((1u << width)-1) << size;
            size += width;
        }
        return {data,size};
    }

    // Every nonterminal input block has 16 digits. The entering color
    // for the next block is then unchanged. Only the last block can
    // have an odd width. Flush these blocks from top to bottom.
    void append(int j, Chunk part) {
        Pipe& a = row[j];
        a.length += part.size;
        if (j == height-1) return;
        a.data |= u64(part.data) << a.used;
        a.used += part.size;
        while (a.used >= 16) {
            Chunk out = dict[a.data & 65535];
            a.used -= 16;
            a.data >>= 16;
            if ((phases >> j) & 1) out.data ^= u32((u64(1) << out.size)-1);
            append(j+1,out);
        }
    }

    void run(const std::string& stem, bool final_odd) {
        for (char digit : stem) append(0,{u32(digit-'1'),1});
        std::puts("level,intervening_length,entering_color,exit_color");
        for (int j = 0; j < height; ++j) {
            const auto& a = row[j];
            const u32 c = (phases >> j) & 1;
            std::printf("%d,%lu,%u,%u\n",j,a.length,1+c,1+(c ^ u32(a.length&1)));
            assert((a.length & 1) == (final_odd && j+1==height));
            if (a.used && j+1 < height) {
                Chunk out = decode(a.data, a.used);
                if (c) out.data ^= u32((u64(1) << out.size)-1);
                append(j+1,out);
            }
        }
    }
};

int main(int argc, char** argv) {
    const bool odd=argc==5 && std::string(argv[4])=="--odd";
    if (!odd && argc != 4) return 2;
    const std::string stem(argv[1]);
    const int height = std::stoi(argv[2]);
    const u64 phases = std::stoull(argv[3]);
    if (!stem.size() || stem.size() > 512 || stem.find_first_not_of("12") != std::string::npos ||
        height < 1 || height > 63 || (phases >> height)) return 2;
    Decoder(height,phases).run(stem,odd);
}
