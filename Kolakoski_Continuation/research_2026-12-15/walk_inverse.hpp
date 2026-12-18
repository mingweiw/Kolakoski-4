#pragma once
#include <array>
#include <cassert>
#include <vector>
#include <cstdint>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

using U=std::uint64_t;
using I=std::uint32_t;
using Row=std::array<I,2>;

// The element sending (0,0,0) to t=(a,b,c) maps a pattern
// (x,y,z) to (x+a,y+b,z+c+ay), with addition modulo two.
constexpr unsigned act(unsigned t,unsigned r) {
    return (t^r)^((t&(r>>1)&1)<<2);
}
inline U permute(U m,unsigned t) {
    if (t&1) {
        const U tgl=(m^(m>>32))&0xffff0000ull;
        m^=tgl^(tgl<<32);
        m=((m&0xff00ff00ff00ff00ull)>>8)|((m&0x00ff00ff00ff00ffull)<<8);
    }
    if (t&2) m=((m&0xffff0000ffff0000ull)>>16)|((m&0x0000ffff0000ffffull)<<16);
    if (t&4) m=(m>>32)|(m<<32);
    return m;
}

// Advance by the input digit in the given direction. For an inverse
// step, use the recovered leading color to act on the suffix.
template<int cap=28,bool forward=false>
struct PhaseMaps {
    static_assert(cap>=3 && cap<=31);
    std::array<std::vector<Row>,cap+1> table;
    PhaseMaps() {
        std::vector<Row> prior(1);
        for (I h=1; h<=3; ++h) {
            std::vector<Row> next(2*prior.size());
            for (I i=0;i<next.size();++i) {
                const I b=1-(i&1),c=forward ? 1-b : b,j=prior[i>>1][c];
                next[i]={2*j+b,2*prior[j][c]+b};
            }
            prior.swap(next);
        }
        table[3].push_back(prior[0]);
        for (I t=0;t<8;++t) for (I r=0;r<8;++r) {
            for (I a=0;a<2;++a)
                assert(prior[act(t,r)][a]==act(t,prior[r][a]));
            assert(permute(255ull<<(8*r),t)==(255ull<<(8*act(t,r))));
        }
        for (int h=4;h<=cap;++h) {
            auto& v=table[h];
            v.resize(1u<<(h-3));
            for (I i=0;i<v.size();++i) {
                const I b=1-(i&1),c=forward ? 1-b : b,j=apply(i>>1,c,h-1);
                v[i]={2*j+b,I(2*apply(j,c,h-1)+b)};
            }
        }
    }
    inline U apply(U i,unsigned a,int h) const {
        if (h<=cap) {
            const int s=h-3;
            const I mask=(1u<<s)-1;
            const I r=table[h][i&mask][a];
            return (r&mask)|(act(i>>s,r>>s)<<s);
        }
        const unsigned b=1-(i&1),c=forward ? 1-b : b;
        const U j=apply(i>>1,c,h-1);
        return 2*(a ? apply(j,c,h-1) : j) + b;
    }
};
