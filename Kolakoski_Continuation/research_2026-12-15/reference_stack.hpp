#pragma once
#include "reference.hpp"

// Table for a separate check of the stacked score. As in reference.hpp
// the first color has the most significant position. Here the two
// orientations are explicitly stored. Count all twos in all rows.
namespace reference {
struct StackBlocks {
    int depth=0;
    LargeTable<u64> map;
    Part get(int symbol,u32 state) const {
        if (!depth) return {0,1,u32(symbol-1)};
        return Part(map[(u32(symbol-1)<<depth)+state]);
    }
    explicit StackBlocks(int h) {
        assert(h<=26);
        for (;depth<h;++depth) {
            const u32 n=1u<<(depth+1);
            LargeTable<u64> next(2*n);
            for (u32 i=0;i<n;++i) {
                const u32 first=i>>depth;
                const u32 dest=(1-first)<<depth;
                Part a=get(first+1,i&((n>>1)-1));
                Part b=get(first+1,a.state);
                next[i]=Part(dest+a.state,1+a.size,a.twos).pack();
                next[i+n]=Part(dest+b.state,1+a.size+b.size,1+a.twos+b.twos).pack();
            }
            map.swap(next);
        }
    }
};
}
