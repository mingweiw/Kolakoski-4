#pragma once
// Tile traversal and increasing-position access shared by sum_queries
// and the paired-color search.
#include "tile.hpp"
#include <utility>

namespace kola {
struct Part { u64 length,sum,next; };

struct Decoder {
    const int d;
    std::vector<Table> levels;
    explicit Decoder(int depth):d(depth) {
        assert(1<=d && d<=26);
        for (int j=0;j<=d+1;++j) levels.emplace_back(j);
    }
    std::pair<u64,u64> step(int h,u64 key) const {
        if (h<=d+1) {
            auto a=levels[h].lookup(key);
            return {a.length,a.next};
        }
        const u64 child=key>>1;
        auto [length,phase]=step(h-1,child);
        if (key&1) {
            auto b=step(h-1,phase|(child&1));
            length+=b.first;
            phase=b.second;
        }
        return {length,(phase<<1)|((~key)&2)};
    }
    // Input bit 0 is the seed, bits 1..h+1 the run colors.
    Part whole(int h,u64 key) const {
        if (h<=d) {
            const auto a=levels[h].lookup(key&((2ull<<h)-1));
            const auto b=levels[h+1].lookup(key);
            assert(a.next==(b.next&((2ull<<h)-2)));
            return {a.length,b.length,b.next};
        }
        const u64 child=key>>1;
        auto a=whole(h-1,child);
        if (key&1) {
            auto b=whole(h-1,a.next|(child&1));
            a.length+=b.length;
            a.sum+=b.sum;
            a.next=b.next;
        }
        a.next=(a.next<<1)|((~key)&2);
        return a;
    }
    u64 rank(int h,u64 key,u64 n) const {
        if (!n) return 0;
        if (!h) {
            assert(n==1);
            return 1+(key&1);
        }
        u64 child=key>>1;
        auto a=whole(h-1,child);
        if (n<=a.length) return rank(h-1,child,n);
        assert(key&1);
        return a.sum+rank(h-1,a.next|(child&1),n-a.length);
    }
};

// Read W at increasing ordinals, using complete tiles to skip large gaps.
struct Jump {
    int h;
    Table blocks;
    Driver row;
    u32 phase;
    u64 index=0, start=0, last=0;
    std::vector<unsigned char> buffer,tmp;
    explicit Jump(int depth):h(depth),blocks(h),phase((2u<<h)-2) {
        assert(h>=1 && h<=22);
    }
    u32 get(u64 i) {
        assert(i>=last);
        last=i;
        while (i>=start+buffer.size()) {
            start+=buffer.size();
            buffer.clear();
            const u32 seed=row[index++];
            auto a=blocks.lookup(phase|seed);
            if (i<start+a.length) {
                buffer.push_back(seed);
                u32 check=phase;
                for (int j=1;j<=h;++j) {
                    tmp.clear();
                    unsigned col=(phase>>j)&1;
                    check^=u32(buffer.size()&1)<<j;
                    for (auto s:buffer) {
                        tmp.push_back(col);
                        if (s) tmp.push_back(col);
                        col^=1;
                    }
                    buffer.swap(tmp);
                }
                assert(buffer.size()==a.length && check==a.next);
            } else start+=a.length;
            phase=a.next;
        }
        assert(i>=start);
        return buffer[i-start];
    }
};
} // namespace kola
