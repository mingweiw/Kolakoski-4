#pragma once
#include "tile.hpp"
#include "table_memory.hpp"

namespace kola {
// For h >= 2 the top two phase bits in the packed integer pass
// through by independent flips, so only the remaining bits index a row.
struct DriverPhase {
    u32 mask=1;
    LargeTable<u32> step{2,2};
    u32 after(u32 k) const {
        return step[k&mask]^(k&~mask);
    }
    explicit DriverPhase(int h) {
        for(int j=1;j<h;j++) {
            const u32 n=1u<<j;
            LargeTable<u32> t(n);
            for(u32 i=0;i<n;i+=2) {
                const u32 start=i>>1;
                u32 x=after(start);
                t[i]=(x<<1)|((~i)&2);
                t[i+1]=(after(x|(start&1))<<1)|((~i)&2);
            }
            step.swap(t);
            mask=n-1;
        }
    }
};
} // namespace kola
