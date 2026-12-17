#pragma once
#include "tile.hpp"
#include <algorithm>
#include <utility>

namespace kola {
// A closed path traversing each digit edge from each phase once.
// The root phase is the all-1 list. The edge key also records the tail.
inline std::vector<u32> phase_circuit(int d, bool reverse) {
    const Table transitions(d);
    const u32 n=1u<<d;
    std::vector<unsigned char> used(n,0);
    std::vector<u32> stack, path;
    u32 at=0;
    for (;;) {
        auto &k=used[at>>1];
        if (k<2) {
            const u32 edge=at|(u32(reverse)^k++);
            stack.push_back(edge);
            at=transitions.lookup(edge).next;
        } else {
            if (stack.empty()) break;
            const u32 edge=stack.back();
            stack.pop_back();
            path.push_back(edge);
            at=edge&~1u;
        }
    }
    std::reverse(path.begin(),path.end());
    assert(path.size()==2*n && at==0);
    for (u32 edge:path) {
        assert(at==(edge&~1u));
        at=transitions.lookup(edge).next;
    }
    assert(at==0);
    return path;
}

// Expand a closed path by recursive descent, retaining one bit per site.
inline std::vector<u64> exact_circle(int d, bool reverse) {
    assert(1<=d && d<=20);
    auto path=phase_circuit(d,reverse);
    std::vector<Table> tables;
    for (int k=0; k<d; ++k) tables.emplace_back(k);
    std::vector<u64> bits((size_at(d)+63)/64);
    u64 i=0;
    const u64 n=size_at(d);
    auto visit=[&](auto&& self, int k, u32 edge) -> void {
        if (!k) {
            assert(edge<2 && i<n);
            bits[i/64] |= u64(edge)<<(i%64);
            ++i;
            return;
        }
        const u32 first=edge>>1;
        self(self,k-1,first);
        if (edge&1)
            self(self,k-1,tables[k-1].lookup(first).next | (first&1));
    };
    for (u32 edge:path) visit(visit,d,edge);
    assert(i==size_at(d));
    return bits;
}
} // namespace kola
