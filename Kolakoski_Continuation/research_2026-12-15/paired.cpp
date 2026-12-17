// g++ -std=c++17 -O3 -march=native paired.cpp -o paired
// ./paired /tmp/all24 18 /tmp/pairs24 > paired24.csv
//
// Pair counts of complete tiles in J_N, excluding the terminal partial
// N-tile. The binary input is from global.cpp. At height h>=1, the last
// phase bit is omitted in the pair key. Only additions are needed to
// transfer these counts to the next lower height. Optional binary output
// is an array of native uint64 counts, for weighted.py.
// With just a second argument, write the paired counts at every
// height below N as a binary stream for the length-moment audit.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

using namespace kola;

namespace {
using Wide = std::vector<u64>;
using Thin = std::vector<std::uint16_t>;

// On the remaining phases move past the first of two equal digits.
u32 outgoing(const Table& table, int h, u32 k) {
    if (h == table.depth) return table.lookup(k).next;
    const u32 child = k >> 1;
    u32 next = outgoing(table,h-1,child);
    if (k&1) next = outgoing(table,h-1,next | (child&1));
    return (next << 1) | ((~k)&2);
}

template<class Out, class In>
Out descend(const In& parents, int h) {
    assert(h >= 1 && parents.size() == (u64(2)<<h));
    const Table table(std::min(h-1,26));
    const u32 m = 1u << h;
    Out children(m);
    for (u32 k=0; k<m; ++k) {
        const u64 a = parents[2*k], b = parents[2*k+1];
        children[k] += a+b;
        if (b) {
            const u32 j = outgoing(table,h-1,k) | (k&1);
            assert(j<m);
            children[j] += b;
        }
    }
    return children;
}

struct Report {
    int n=0, save;
    u64 sites=0, expected=0;
    const char *path;
    std::string series;
    template<class Counts>
    u64 row(const Counts& c, int h) {
        u64 lo = ~u64(0), hi = 0, zero = 0, ilo = 0, ihi = 0;
        u64 total = 0, next = 0;
        for (u64 i=0; i<c.size(); ++i) {
            const u64 m = c[i];
            if (lo>m) { lo=m; ilo=i; }
            if (hi<m) { hi=m; ihi=i; }
            zero += !m;
            total += m;
            next += m*(1+(i&1));
        }
        if (h==n) expected = total;
        assert(c.size()==(u64(1)<<h) && expected==total);
        expected = next;
        std::printf("%d,%lu,%d,%lu,%lu,%lu,%lu,%lu,%lu\n",
                    n,sites,h,total,zero,lo,ilo,hi,ihi);
        std::fflush(stdout);
        if (h==save) {
            std::ofstream file(path,std::ios::binary);
            file.exceptions(std::ios::failbit | std::ios::badbit);
            for (u64 x : c) file.write(reinterpret_cast<const char*>(&x),sizeof(x));
            file.close();
        }
        if (!series.empty() && h<n) {
            std::ofstream f(series+std::to_string(h),std::ios::binary);
            f.exceptions(std::ios::failbit | std::ios::badbit);
            f<<n<<' '<<h<<' '<<sites<<' '<<sizeof(c[0])<<'\n';
            f.write(reinterpret_cast<const char*>(c.data()),sizeof(c[0])*c.size());
            f.close();
        }
        return hi;
    }

    void run(const char* input) {
        std::ifstream f(input,std::ios::binary);
        f.exceptions(std::ios::badbit | std::ios::failbit);
        u64 last, tail;
        f >> n >> last >> tail;
        if (n<2 || n>31 || f.get()!='\n' || save>n || save<0)
            throw std::runtime_error("invalid height or input");
        assert(last<(u64(2)<<n) && tail<size_at(n));
        sites = size_at(n)-tail;
        constexpr u64 chunk = 65536;
        std::array<unsigned char,chunk> buf{};
        Thin pairs(u64(1)<<n);
        for (int b=0; b<2; ++b) {
            for (u64 start=0; start<pairs.size(); start+=chunk) {
                u64 count = std::min<u64>(chunk,pairs.size()-start);
                f.read(reinterpret_cast<char*>(buf.data()),count);
                for (u64 j=0; j<count; ++j) pairs[start+j] += buf[j];
            }
        }
        f.close();
        std::puts("N,sites,h,tiles,missing,min_count,min_key,max_count,max_key");
        int h=n;
        u64 maximum=row(pairs,h);
        // Every oriented pair of children has two first-child sources
        // and just one second-child source, by phase bijectivity.
        while (h>1 && 3*maximum<=std::numeric_limits<std::uint16_t>::max()) {
            pairs=descend<Thin>(pairs,--h);
            maximum=row(pairs,h);
        }
        if (h>1) {
            Wide counts=descend<Wide>(pairs,--h);
            Thin().swap(pairs);
            row(counts,h);
            while (h>1) {
                counts=descend<Wide>(counts,--h);
                row(counts,h);
            }
        }
        assert(expected==sites);
    }
};
}

int main(int argc, char** argv) {
    if (argc!=2 && argc!=3 && argc!=4) return 2;
    Report r;
    r.save = argc==4 ? std::stoi(argv[2]) : 0;
    r.path = argc==4 ? argv[3] : nullptr;
    if (argc==3) r.series=argv[2];
    r.run(argv[1]);
}
