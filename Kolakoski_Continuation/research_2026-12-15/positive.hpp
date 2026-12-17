#pragma once

// Shared smooth-driver recognizer and per-range statistics.
#include "packed.hpp"
#include <iostream>
#include <limits>
#include <stdexcept>
#ifdef NDEBUG
#error Leave assertions enabled for this computation
#endif

namespace bound {
struct Links {
    u32 digit[2];
    // Zero denotes an illegal extension. Legal nonzero states have
    // their final digit minus 1 as the low bit.
};

// Deterministic recognizer for passing the first 'depth' triple tests.
// Read the word left to right. A singleton at the left edge is dropped.
// A pending singleton after the first run contributes 1 at the next
// change. A second equal digit immediately contributes a 2.
struct Language {
    std::vector<Links> links{{2,3},{0,0},{2,3},{2,3}};
    void grow() {
        const u32 n=links.size()-1; // excludes slot 1, includes empty (0)
        std::vector<Links> next(3*n+3);
        next[0]={2,3};
        auto pending=[](u32 digit,u32 upper){
            return 4+2*(upper?upper-1:0)+digit;
        };
        auto doubled=[n](u32 digit,u32 upper){
            assert((upper&1) && upper>=3);
            return 4+2*n+(upper-3)+digit;
        };
        for (u32 i=0;i<2;++i) {
            next[2+i].digit[i]=doubled(i,links[0].digit[1]);
            next[2+i].digit[i^1]=pending(i^1,0);
        }
        for (u32 a=0;a<links.size();++a) {
            if (a==1) continue;
            const u32 x=links[a].digit[0], y=links[a].digit[1];
            for (u32 i=0;i<2;++i) {
                auto& entry=next[pending(i,a)];
                if (x) entry.digit[i^1]=pending(i^1,x);
                if (y) entry.digit[i]=doubled(i,y);
                if (a&1) next[doubled(i,a)].digit[i^1]=pending(i^1,a);
            }
        }
        links.swap(next);
    }
    explicit Language(int depth) {
        for (int i=0; i<depth; ++i) grow();
        for (u32 i=0;i<links.size();++i) {
            if (i==1) continue;
            auto& a=links[i].digit;
            assert((a[0]||a[1]) && a[0]<links.size() && a[1]<links.size());
            assert(!(a[0]&1) && (!a[1] || (a[1]&1)));
        }
    }
};

struct Task {
    u32 key, state;
    i64 credit;
};

constexpr int limit=8192;
struct Stats {
    u64 visits=0, positives=0;
    i64 peak=0;
    int longest=0;
    std::array<u64,limit+1> hist{};

    void write(int h,int d,int q,u64 first,u64 end,bool finish=true) const {
        u64 total=0;
        for (int j=1; j<=longest; ++j) {
            total+=hist[j];
            if (j>1) assert(hist[j]<=2*hist[j-1]);
        }
        assert(total==positives && visits>=2*(end-first)+total);
        std::cout<<h<<','<<d<<','<<q<<','<<first<<','<<end<<','<<visits<<','
                 <<positives<<','<<peak<<','<<longest<<',';
        for (int j=1;j<=longest;++j) std::cout<<(j==1?"":" ")<<hist[j];
        if (finish) std::cout<<std::endl;
    }
};

} // namespace bound
