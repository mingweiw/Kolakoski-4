#pragma once

// A one-letter phase action up through height 32, with 2^(h-3)
// 32-bit entries. Bit zero of a full key is the driver digit minus one.
#include "driver_phase.hpp"
#include <cassert>

namespace kola {
struct PhasePair {
    int h;
    u32 low;
    LargeTable<u32> row;

    // The last flip changes by the preceding flip when the entering
    // color two rows earlier is exchanged. The table holds its value
    // with that color set to zero. The first flip is always one.
    u32 short_delta(u32 k,u32 t) const {
        const u32 diff=(t>>(h-2))&(k>>(h-3))&1;
        return (t|2u)^(diff<<(h-1));
    }
    u32 upto(u32 k) const {
        return (k&~1u) ^ (short_delta(k,row[k&low])&~1u);
    }
    u64 after(u64 k) const {
        const u32 key=u32(k);
        const u32 t=row[key&low];
        const u32 a=short_delta(key,t);
        const u32 b=(t>>((key>>(h-3))&1)) ^ ((a>>(h-1))&(key>>(h-2)));
        return (k&~1ull) ^ (a&~1u) ^ (u64(b&1)<<h);
    }
    explicit PhasePair(int height):h(height),low(0) {
        assert(h>=6 && h<=32);
        DriverPhase base(h-2);
        low=base.mask;
        row.swap(base.step);
        assert(low+1u==(1u<<(h-3)));
        const u32 last=u32(1)<<(h-2);
        for(u32 i=0;i<=low;++i)row[i]^=i&~1u;
        // Add the penultimate flip for low keys. Ignore the new bit
        // during this pass so it is safe to update entries in place.
        auto old=[&](u32 v) {return (v&~1u)^(row[v&low]&(2*last-2));};
        for(u32 i=0;i<=low;++i) {
            const u32 z=i>>1;
            u32 y=old(z);
            if(i&1)y=old(y|(z&1));
            row[i]|=(y&last)<<1;
        }
        // Positions 0 and 1 are free. Store the two final flip bits.
        for(u32 i=0;i<=low;++i) {
            u32 pair=0;
            for(u32 c=0;c<2;++c) {
                const u32 z=(i|(c<<(h-3)))>>1;
                u32 y=upto(z);
                if(i&1)y=upto(y|(z&1));
                pair|=(y>>(h-1))<<c;
            }
            row[i]=(row[i]&~3u)|pair;
        }
    }
};
} // namespace kola
