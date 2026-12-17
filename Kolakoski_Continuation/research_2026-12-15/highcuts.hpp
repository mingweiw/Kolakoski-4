#pragma once
// Emit selected (key, physical cut) pairs above a scan of depth base.
// The event S^j(p) in the scanned row corresponds to S^(base+j)(p)
// in the physical row. Files are local binary intermediates, no header.
#include "tile.hpp"
#include <algorithm>
#include <fstream>
#include <string>

namespace kola {
struct Marker { u64 key, position; };

struct HighCuts {
    struct Level {
        const u64 cap;
        Table table;
        u64 p=0, next=0;
        u32 phase;
        std::ofstream out;
        Level(int j,int n,const std::string& stem)
            :cap(24ull<<(n/2)),table(j),phase((2u<<j)-2) {
            out.exceptions(std::ios::badbit|std::ios::failbit);
            out.open(stem+std::to_string(n)+".marks",std::ios::binary);
        }
        void visit(Driver& word,u64 key,u64 position) {
            const int j=table.depth;
            const u32 seed=word[p];
            assert(p<cap && (key&1)==(j ? phase>>j : seed));
            assert(((key>>1)&1)==1-next%2);
            const Marker m{((key&~1ull)<<j)|phase|seed,position};
            out.write(reinterpret_cast<const char*>(&m),sizeof(m));
            const auto e=table.lookup(phase|seed);
            next+=e.length;
            phase=e.next;
            ++p;
            if (p==cap) out.close();
        }
    };
    std::vector<Level> levels;
    Driver word;
    size_t first=0;
    u64 next=~u64(0);

    HighCuts(int base,int last,const std::string& stem) {
        if (!last) return;
        assert(last>=base && last<=60 && last-base<=20);
        levels.reserve(last-base+1);
        for (int j=0;j<=last-base;++j) levels.emplace_back(j,base+j,stem);
        next=0;
    }

    void visit(u64 ordinal,u64 key,u64 position) {
        assert(ordinal==next);
        // S^(j+1)(N) is a subset of S^j(N). The next pending event
        // is at the least depth whose initial list is still open.
        for (size_t i=first;i<levels.size() && levels[i].next==ordinal;++i) {
            auto& v=levels[i];
            v.visit(word,key,position);
            if (v.p==v.cap) {
                assert(i==first);
                ++first;
            }
        }
        next=first<levels.size()?levels[first].next:~u64(0);
        assert(next>ordinal);
    }

    void finish() {
        for (auto& level:levels)
            if (level.out.is_open()) level.out.close();
    }
};
} // namespace kola
