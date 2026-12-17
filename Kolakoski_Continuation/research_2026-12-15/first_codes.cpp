// For each h,phase,seed,left_gap, locate the first compatible cut of W.
// Input and output are whitespace-separated, in the same order.
// Phase has bit zero clear. A zero seed accepts either driver digit.
#include "tile.hpp"
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <iostream>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
struct Query {
    int h;
    u32 phase, seed, left;
    u64 position=0, cut=0;
    bool done=false;
};
struct Link { int id, next; };

void locate(int h,std::vector<Query>& q,u64 limit) {
    const u32 M=1u<<(h+1);
    std::vector<int> index(M,-1);
    std::vector<Link> links;
    int left=0;
    for (int k=0;k<int(q.size());++k) if (q[k].h==h) {
        auto& r=q[k];
        assert(r.phase<M && r.phase%2==0 && r.seed<=2);
        ++left;
        for (u32 s=1;s<=2;++s) if (!r.seed || r.seed==s) {
            int& v=index[r.phase|(s-1)];
            links.push_back({k,v});
            v=links.size()-1;
        }
    }
    if (!left) return;
    Table t(h);
    Driver w;
    u64 i=0,cut=0;
    u32 phase=M-2;
    while (left && i<limit) {
        u32 key=phase|w[i];
        assert(key<M);
        int v=index[key];
        if (v!=-1) {
            bool ready=true;
            for (;v!=-1;v=links[v].next) {
                Query& r=q[links[v].id];
                if (r.done) continue;
                if (cut<r.left) {
                    ready=false;
                    continue;
                }
                r.position=i;
                r.cut=cut;
                r.done=true;
                --left;
            }
            if (ready) index[key]=-1;
        }
        Entry e=t.lookup(key);
        phase=e.next;
        cut+=e.length;
        ++i;
    }
    std::fprintf(stderr,"h=%d sites=%llu missing=%d CPU %.3f\n",h,
                 static_cast<unsigned long long>(i),left,double(std::clock())/CLOCKS_PER_SEC);
    assert(!left);
}
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    const u64 limit=std::stoull(argv[1]);
    assert(limit>0 && limit<=(1ull<<35));
    Query r{};
    std::vector<Query> q;
    while (std::cin>>r.h>>r.phase>>r.seed>>r.left) {
        assert(0<=r.h && r.h<=26);
        q.push_back(r);
    }
    if (!std::cin.eof() || q.empty()) return 2;
    for (int h=0;h<=26;++h) locate(h,q,limit);
    for (auto& c:q) {
        assert(c.done && c.cut>=c.left);
        std::cout<<c.position<<' '<<c.cut<<' '<<c.cut-c.left<<'\n';
    }
    std::cout.flush();
    return std::cout?0:1;
}
