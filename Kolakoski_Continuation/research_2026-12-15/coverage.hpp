#pragma once

#include "tile.hpp"
#include <algorithm>

// Base ranges for all words sharing a derivative history of entering
// colors. See coverage.md. No observed word or prefix is used here.
namespace kola {
inline u32 phases(int h) { return u32((u64(2) << h)-2); }

struct Range {
    u32 minimum, left, right;
    u32 maximum() const { return minimum + left + right; }
};

struct Pile {
    std::vector<Table> tables;
    const int cutoff;

    explicit Pile(int h, int limit=20) : cutoff(std::min(h,limit)) {
        tables.emplace_back(0);
        for (int i=1; i<=cutoff; ++i) {
            Table t = tables.back();
            t.grow();
            tables.push_back(std::move(t));
        }
    }

    Entry step(int h, u32 key) const {
        if (h <= cutoff) return tables[h].lookup(key);
        const u32 z = key>>1;
        auto a = step(h-1,z);
        if (key&1) {
            const auto b = step(h-1,a.next|(z&1));
            a.length += b.length;
            a.next = b.next;
        }
        return {a.length,(a.next<<1)|((~key)&2)};
    }

    // Traverse the reversed tile. At each row the first color for
    // reverse reading is the opposite of the next forward color.
    Entry back(int h, u32 key) const {
        const auto a = step(h,key^phases(h));
        return {a.length, a.next^phases(h)};
    }

    // lengths added on one side exclusively. The first or last bit
    // of the current word decides whether a unit flank is compulsory.
    u32 flank(int h, u64 cut, int bit, bool left, bool maximum) const {
        u32 length = 0;
        for (int j=h-1; j>=0; --j) {
            const u32 core = ((cut>>1)&1) ^ (!left);
            cut = (cut>>1)&~u32(1);
            if (maximum || bit==0) {
                bit = 1-core;
                auto guard = left ? back(j,cut|bit) : step(j,cut|bit);
                cut = guard.next;
                length += guard.length;
            } else bit = core;
        }
        return length;
    }

    // seed=0 means terminal empty, seed=1 or 2 a terminal digit.
    // The extra phase bit at height 32 is needed only on entry.
    // After consuming one layer all remaining phases fit in 32 bits.
    Range get_wide(int h, u64 phase, int seed) const {
        if(h<=31)return get(h,u32(phase),seed);
        assert(h==32 && phase<(2ull<<h) && !(phase&1) && seed>=0 && seed<=2);
        u64 exit=phase;
        u32 size=0;
        if(seed) {
            const u32 z=u32(phase>>1);
            Entry a=step(h-1,z);
            size=a.length;
            if(seed==2) {
                a=step(h-1,a.next|(z&1));
                size+=a.length;
            }
            exit=(u64(a.next)<<1)|((~phase)&2);
        }
        const int bit=seed==2;
        auto l=flank(h,phase,bit,true,false),r=flank(h,exit,bit,false,false);
        auto a=flank(h,phase,bit,true,true),b=flank(h,exit,bit,false,true);
        assert(l<=a && r<=b && size+l+r>=2);
        return {size+l+r,a-l,b-r};
    }

    Range get(int h, u32 phase, int seed) const {
        assert(h>=1 && h<=31 && (phase&phases(h))==phase && seed>=0 && seed<=2);
        const auto mid = seed ? step(h,phase|(seed-1)) : Entry{0,phase};
        const int bit = seed==2;
        const auto l = flank(h,phase,bit,true,false);
        const auto r = flank(h,mid.next,bit,false,false);
        const auto ll = flank(h,phase,bit,true,true);
        const auto rr = flank(h,mid.next,bit,false,true);
        assert(l<=ll && r<=rr && mid.length+l+r>=2);
        return {mid.length+l+r,ll-l,rr-r};
    }
};
} // namespace kola
