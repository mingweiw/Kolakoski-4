// Independent lower bound. For each rotation compute a symmetric
// fingerprint of the projected *set of lists*, without encoding a tree.
// All fingerprints being different is sufficient for distinctness.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using u64=std::uint64_t;
using u16=std::uint16_t;
constexpr unsigned R=6, K=1u<<R, Q=K*K;
using Word=std::vector<unsigned char>;

u16 move_by[3][Q];
u64 weight[Q];
void prepare() {
    for (unsigned h=1;h<=2*R;++h) {
        // Move the first letter, and apply the current color x times
        // to the shorter list. Previous entries are needed at depth h-1.
        u16 t[3][Q];
        for (unsigned v=0;v<(1u<<h);++v) {
            unsigned color=1+(v&1), tail=v>>1;
            for (int x=1;x<=2;++x) {
                tail=move_by[color][tail];
                t[x][v]=2*tail+(2-color);
            }
        }
        for (int x=1;x<=2;++x) std::copy_n(t[x],1u<<h,move_by[x]);
    }
    // Deterministic SplitMix64 constants. No randomness assumption.
    for (unsigned v=0;v<Q;++v) {
        u64 z=v+0x9e3779b97f4a7c15ull;
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;
        z=(z^(z>>27))*0x94d049bb133111ebull;
        weight[v]=z^(z>>31);
    }
}

void run(unsigned j) {
    Word w(1u<<j,1);
    for (unsigned i=0;i<2*j;++i) {
        Word out;
        out.reserve(2*w.size());
        unsigned color=1;
        assert(w.size()%2==0);
        for (auto x:w) {
            for (unsigned k=0;k<x;++k) out.push_back(color);
            color=3-color;
        }
        w.swap(out);
    }
    std::array<u16,K> phase;
    u16 p=0;
    for (unsigned i=0;i<K;++i) {
        phase[i]=p;
        for (auto x:w) p=move_by[x][p];
        assert(i==K-1 || p!=0);
    }
    assert(!p);
    std::vector<u64> sums;
    sums.reserve(w.size());
    for (auto x:w) {
        u64 total=0;
        for (auto& v:phase) {
            total+=weight[v]; // intentional sum modulo 2^64
            v=move_by[x][v];
        }
        sums.push_back(total);
    }
    std::sort(sums.begin(),sums.end());
    auto d=std::unique(sums.begin(),sums.end())-sums.begin();
    std::printf("%u,%zu,%zu\n",j,w.size(),size_t(d));
    std::fflush(stdout);
}
}
int main(int argc,char** argv) {
    if (argc!=2 || std::stoi(argv[1])<0 || std::stoi(argv[1])>13) {
        std::fprintf(stderr,"usage: rotation_replay max_j (0..13)\n");
        return 2;
    }
    prepare();
    std::puts("j,length,lower_bound");
    for (unsigned j=0;j<=unsigned(std::stoi(argv[1]));++j) run(j);
}
