#pragma once
#include "stack.hpp"

// The first nine exit bits depend only on the digit and nine entering
// bits. A tiny second table recovers them. The saved bits allow each
// 64-bit record to describe BOTH choices of the last color, including
// their different sums of excesses. The full layout remains available
// as an independent representation in stack.hpp.
namespace stacked {
struct Compact {
    struct Item {
        u32 next,length;
        int delta, prior;
        // delta is the bottom excess; prior sums all excesses above it.
    };
    LargeTable<u64> data;
    std::array<u32,1024> head{};
    int h=0,peak=1;
    u32 longest=1,flip=1,mask=0;
    static u64 pack(u32 next,u32 len,int d,int s) {
        assert(!(next&1) && next<(1u<<31) && len>0 && len<(1u<<19));
        assert(d>=-1024 && d<1024 && u32(std::abs(d))<=len && !(u32(d-len)&1));
        assert(s>=-4096 && s<4096);
        return u64(next>>10) | (u64(len)<<21) | (u64(u32(d)&2047)<<40) | (u64(s)<<51);
    }
    Item read(u32 key) const {
        const u32 rep=key&mask;
        const u64 v=data[rep];
        const u32 after=(((u32(v)<<10)&0x7ffffc00u)|head[rep&1023])^(key&flip);
        const u32 length=(v>>21)&0x7ffffu;
        int d=int(((v>>40)&2047)^1024)-1024;
        if (key&flip) d=-d;
        const int s=int((v>>51)^4096)-4096;
        return {after,length,d,s};
    }
    Entry lookup(u32 key) const {
        const auto a=read(key);
        // sum_{i<h} D_i = 2(L_h-1) - sum_{i<h} L_i
        return {a.next,u32(int(3*a.length)-2-a.prior),a.delta+a.prior};
    }
    void grow() {
        assert(h<30);
        const u32 n=1u<<h;
        LargeTable<u64> buffer(2*n);
        int maxabs=0;
        u32 mx=0;
        u64 length=0,total=0;
        i64 prior=0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:total,length,prior) reduction(max:mx,maxabs) if(h>=17)
        #endif
        for (u32 i=0;i<n;++i) {
            const u32 color=i&1u, toggle=(1-color)<<1;
            const Item a=h?read(i):Item{0,1,-1,0};
            const Item b=h?read(a.next|color):Item{0,1,-1,0};
            const int s=a.prior-1,t=a.prior+b.prior+1;
            const int d=a.delta,e=a.delta+b.delta;
            const u32 l=a.length,r=a.length+b.length;
            buffer[2*i]=pack((a.next<<1)|toggle,l,d,s);
            buffer[2*i+1]=pack((b.next<<1)|toggle,r,e,t);
            const int ln=int(3*l)-2-s,rn=int(3*r)-2-t;
            assert(ln>=int(l) && rn>=int(r));
            maxabs=std::max({maxabs,std::abs(s)+std::abs(d),std::abs(t)+std::abs(e)});
            mx=std::max({mx,u32(ln),u32(rn)});
            prior+=s+t;
            length+=l+r;
            total+=ln+rn;
        }
        ++h;
        flip=1u<<h;
        mask=flip-1;
        // At depth nine the highest entry of the short table must
        // include the flipped representative as well, for later use.
        if (h<=9) {
            kola::Table small(h);
            for (u32 key=0;key<2*flip;++key) head[key]=small.lookup(key).next;
        }
        assert(prior==0 && 2*length==size_at(h) && 2*total==size_at(h+1)-(u64(4)<<h));
        peak=maxabs;
        longest=mx;
        data.swap(buffer);
        std::fprintf(stderr,"depth %d, maximum stack length %u, maximum |sum| %d\n",h,mx,maxabs);
    }
};
}
