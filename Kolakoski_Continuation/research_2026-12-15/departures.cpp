// ./departures 15 32029 > prefix_records.csv
// All signed backwards records outside 1/(2Q) of half for each word.
// Numerators are signed excess = #2 - #1. Comparisons are exact.
#include "stream.hpp"
#include <array>
#include <cstdio>
#include <string>

#ifdef NDEBUG
#error Keep assertions enabled.
#endif

int main(int argc,char** argv) {
    using namespace kola;
    if (argc!=3) return 2;
    const int band=std::stoi(argv[1]), q=std::stoi(argv[2]);
    if (band<1 || band>18 || q<1 || q>100000000) return 2;
    const u64 n=size_at(band);
    ByteStream word;
    std::vector<u64> blocks;
    long end=0;
    for (u64 i=0;i<n;i+=64) {
        const auto b=word.chunk(i);
        blocks.push_back(b);
        const int width=int(std::min<u64>(64,n-i));
        end+=2*__builtin_popcountll(b&(~u64(0)>>(64-width)))-width;
    }
    std::puts("word,side,length,excess");
    for (int offset=0;offset<=1;++offset) {
        long value=end-offset;
        std::array<long,2> best{1,1},length{q,q};
        for (long j=long(n);j>=1-offset;--j) {
            const int index=value>0;
            const int sign=2*index-1;
            const long m=j+offset;
            if (sign*value*length[index]>m*best[index]) {
                std::printf("%c,%d,%ld,%ld\n",offset?'K':'W',sign,m,value);
                best[index]=sign*value;
                length[index]=m;
            }
            if (j) value-=((blocks[(j-1)>>6]>>((j-1)&63))&1)?1:-1;
        }
        assert(value==-offset);
    }
}
