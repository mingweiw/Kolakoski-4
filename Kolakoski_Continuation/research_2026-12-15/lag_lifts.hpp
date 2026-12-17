#pragma once
// While verifying the first-arrival walk at height h, save *every*
// identical-key pair at lag 16. Continue recording the second endpoint
// b along b, S(b), S^2(b), ... until we leave the walk. The h bits
// at each successive orbit point then supply one fresh parity at b.
#include "tile.hpp"
#include <array>
#include <fstream>
#include <map>
#include <numeric>
#include <string>

namespace kola {
struct LagLifts {
    static constexpr int gap=16;
    struct Query { u64 b; int j; u32 previous; };
    int height=0;
    std::ofstream output;
    std::array<u32,gap> tail{};
    std::multimap<u64,Query> todo;
    u64 integral=0;
    void enable(int h,const std::string& path) {
        height=h;
        assert(h>=2 && h<=31);
        output.exceptions(std::ios::failbit|std::ios::badbit);
        output.open(path);
        output<<"height,second,j,index,key,next,word\n";
    }
    template<class Segment>
    void consume(Segment& seg) {
        auto* a=seg.keys.data();
        const auto* digits=seg.letters.data();
        std::copy(tail.begin(),tail.end(),a);
        const u64 start=seg.start.ordinal;
        const u32 n=seg.end.ordinal-start;
        auto at=[&](u32 i) {
            return integral+i+std::accumulate(digits,digits+i,0u);
        };
        for (u32 i=0;i<n;++i) {
            const u32 k=a[i+gap];
            if (a[i]!=k || start+i<gap) continue;
            const u64 b=start+i, next=at(i);
            assert(next>b);
            output<<height<<','<<b<<",0,"<<b<<','<<k<<','<<next<<',';
            for (int j=0;j<=gap;++j) output<<(1+(a[i+j]&1));
            output<<'\n';
            todo.emplace(next,Query{b,1,k});
        }
        while (!todo.empty() && todo.begin()->first<seg.end.ordinal) {
            auto it=todo.begin();
            const auto p=it->first;
            const auto [b,j,old]=it->second;
            todo.erase(it);
            assert(p>=start);
            const u32 i=p-start, k=a[i+gap];
            const auto next=at(i);
            // New seed and all but the last orientation were known.
            assert(next>p && (old>>1)==(k&((1u<<height)-1)));
            output<<height<<','<<b<<','<<j<<','<<p<<','<<k<<','<<next<<",\n";
            todo.emplace(next,Query{b,j+1,k});
        }
        integral=at(n);
        std::copy_n(a+n,gap,tail.begin());
    }
    void finish(u64 end) {
        if (height) {
            output<<height<<",0,0,"<<end<<",0,"<<integral<<",\n";
            output.close();
        }
    }
};
}
