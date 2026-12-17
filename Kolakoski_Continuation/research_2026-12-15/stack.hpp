#pragma once
// Decoder for all the successive rows from the input digit (level 0)
// to its physical expansion (level h), inclusive. Both bottom colors
// are stored. Their TOTAL excesses need not be negatives of each other.
#include "positive.hpp"
namespace stacked {
using namespace bound;
struct Entry {
    u32 next, length;
    int excess;
};
struct Dictionary {
    LargeTable<u64> data;
    int h=0,peak=1;
    u32 longest=1;
    static u64 pack(u32 next,u32 length,int excess) {
        assert((next&1)==0 && next<(1u<<31));
        assert(length>0 && length<(1u<<21) && ((excess-int(length))%2==0));
        assert(-4096<=excess && excess<4096 && u32(std::abs(excess))<=length);
        return (next>>1)|(u64(length)<<30)|(u64(excess)<<51);
    }
    static Entry unpack(u64 x) {
        return {u32(x<<1)&0x7ffffffeu,u32(x>>30)&0x1fffffu,int((x>>51)^4096)-4096};
    }
    Dictionary() : data{pack(0,1,-1),pack(0,1,1)} {}
    Entry lookup(u32 key) const { return unpack(data[key]); }
    void grow() {
        assert(h<30);
        const u32 n=2u<<h;
        LargeTable<u64> buffer(2*n);
        int maxabs=0;
        u32 mx=0;
        u64 total=0;
        i64 charge=0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:total,charge) reduction(max:mx,maxabs) if(h>=17)
        #endif
        for (u32 i=0;i<n;++i) {
            const u32 digit=i&1u, flip=(1-digit)<<1;
            const auto a=unpack(data[i]);
            const auto b=unpack(data[a.next|digit]);
            const int left=a.excess-1,both=a.excess+b.excess+1;
            const u32 l=a.length+1,r=a.length+b.length+1;
            buffer[2*i]=pack((a.next<<1)|flip,l,left);
            buffer[2*i+1]=pack((b.next<<1)|flip,r,both);
            maxabs=std::max({maxabs,std::abs(left),std::abs(both)});
            mx=std::max(mx,r);
            charge+=left+both;
            total+=l+r;
        }
        ++h;
        // Sum, for j=0..h, of 2^(h-j) times D_j, and the signed sum.
        assert(total==size_at(h+1)-(u64(4)<<h) && charge==0);
        data.swap(buffer);
        peak=maxabs;
        longest=mx;
        std::fprintf(stderr,"depth %d, maximum stack length %u, maximum |sum| %d\n",h,mx,maxabs);
    }
};

struct Pattern {
    u32 next=0, length=0;
    int excess=0;
    std::vector<u32> word;
    // Expand the top levels literally. Include the upper tiles' digits
    // down to, and excluding, the row passed to the lower dictionary.
    Pattern(u32 key,int depth) {
        word.push_back(key&1u);
        for (int i=1;i<=depth;++i) {
            u32 color=(key>>i)&1u;
            std::vector<u32> out;
            length+=word.size();
            for (u32 a:word) {
                excess+=a?1:-1;
                out.push_back(color);
                if (a) out.push_back(color);
                color^=1;
            }
            next|=color<<i;
            word.swap(out);
        }
    }
};
}
