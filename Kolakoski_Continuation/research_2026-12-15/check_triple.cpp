// Compare eight-way compression with an uncompressed dictionary at every key.
// At larger sizes, replay selected keys through a smaller dictionary.
#include "three_flips.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <string>
#ifdef NDEBUG
#error Assertions required
#endif

namespace {
using namespace kola;
Entry reference(const Table& t, int h, u32 key) {
    if (h == t.depth) return t.lookup(key);
    const u32 first = key >> 1;
    auto x = reference(t,h-1,first);
    if (key & 1) {
        const auto y = reference(t,h-1,x.next | (first & 1));
        x.length += y.length;
        x.next = y.next;
    }
    return {x.length,(x.next << 1) | ((~key) & 2u)};
}
void check(int h) {
    TripleDictionary test(h);
    Table simple(std::min(h,20));
    const u32 count = 1u << (h-2);
    const u32 sample = h <= 20 ? count : 32768;
    u64 total = 0;
    u32 largest = 0;
    for (u32 i=0; i<sample; ++i) {
        u32 r = i;
        if (h>20 && i>=2) r = (i*2654435761u) & (count-1);
        if (h>20 && i==1) r = count-1;
        for (u32 j=0; j<8; ++j) {
            const u32 key = r | (j << (h-2));
            const auto x = test.get(key), y = reference(simple,h,key);
            assert(x.next == y.next && x.length == y.length);
            total += x.length;
            largest = std::max(largest,x.length);
        }
    }
    if (sample==count) assert(total==size_at(h));
    std::printf("%d,%u,%llu,%u\n",h,sample*8,(unsigned long long)total,largest);
}
}

int main(int argc,char** argv) {
    if (argc<2) return 2;
    std::puts("height,keys,total,max_length");
    for (int i=1; i<argc; ++i) {
        const int h=std::stoi(argv[i]);
        if (h<10 || h>31) return 2;
        check(h);
    }
}
