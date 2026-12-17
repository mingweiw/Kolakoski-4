// g++ -std=c++17 -O3 -march=native alternating_blocks.cpp -o alternating_blocks
// ./alternating_blocks 18 26 1 > residues.csv
//
// Extend alternating.cpp to higher enclosing levels for a small fixed
// address depth. Every entry holds a histogram at cuts in one complete
// lower tile, classified by local type, parity and residue modulo eight.
// With AVX-512 available one permutation translates a bucket of 16.
// The portable version implements the same permutation one cell at a time.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>
#ifdef NDEBUG
#error Leave assertions enabled
#endif
#if defined(__AVX512F__) && defined(__AVX512BW__) && !defined(KOLA_PORTABLE)
#include <immintrin.h>
#define KOLA_VECTOR 1
#endif
namespace {
using namespace kola;
using u16=std::uint16_t;
using Word=std::vector<std::uint8_t>;
using Perm=std::array<u32,16>;

Word expand(u32 key,int h) {
    Word s{std::uint8_t(key&1)};
    for (int i=1;i<=h;++i) {
        u32 b=(key>>i)&1;
        Word t;
        t.reserve(s.size()*2);
        for (auto a:s) {
            t.push_back(b);
            if (a) t.push_back(b);
            b^=1;
        }
        s.swap(t);
    }
    return s;
}

// Packed action of concatenation on (parity, alternating sum).
u32 act(u32 u,u32 v) {
    return ((u^v)&8) | ((u+((u&8)?-v:v))&7);
}
struct Permutations {
    std::array<Perm,16> inverse{};
    Permutations() {
        for (u32 u=0;u<16;++u) {
            u32 mask=0;
            for (u32 v=0;v<16;++v) {
                u32 to=act(u,v);
                inverse[u][to]=v;
                mask|=1u<<to;
            }
            assert(mask==65535);
        }
    }
};
const Permutations maps;

template<int K>
struct Tile {
    static constexpr int keys=(2<<K);
    u32 next, length, code;
    std::array<u16,keys*16> cells;
};
struct Result {
    u64 mass=0,t2=0,t4=0,t8=0;
    void emit(int h,int k) const {
        assert(mass==size_at(h) && t2<=mass && t4<=mass && t8<=mass);
        std::printf("%d,%d,%lu,%lu,%lu,%lu\n",h,k,mass,t2,t4,t8);
        std::fflush(stdout);
    }
};

template<int K>
struct Dictionary {
    using Block=Tile<K>;
    static constexpr int keys=Block::keys;
    std::vector<Block> table;
    u32 sizes[keys];
    int low;
    explicit Dictionary(int depth):table(keys),low(depth) {
        assert(K<=depth && depth<=21);
        Table cuts(K);
        for (u32 i=0;i<keys;++i) {
            auto& v=table[i];
            auto s=expand(i,K);
            auto e=cuts.lookup(i);
            u32 code=0;
            for (auto a:s) code=act(code,9u+a);
            assert(e.length==s.size() && ((code>>3)==(e.length&1)));
            v.next=e.next;
            v.length=sizes[i]=e.length;
            v.code=code;
            v.cells[16*i]=1;
        }
        for (int h=K;h<low;++h) {
            const auto count=table.size();
            std::vector<Block> data(2*count);
            u64 total=0;
            for (u32 i=0;i<count;++i) {
                const Block& a=table[i];
                const Block& b=table[a.next|(i&1)];
                const u32 toggle=2u*(1-(i&1));
                data[2*i]=a;
                data[2*i].next=(a.next<<1)|toggle;
                auto& r=data[2*i+1];
                r.next=(b.next<<1)|toggle;
                r.length=a.length+b.length;
                r.code=act(a.code,b.code);
                assert(r.length<65536 && ((r.code>>3)==(r.length&1)));
                const auto& perm=maps.inverse[a.code];
                for (int u=0;u<keys;++u)
                    for (int j=0;j<16;++j)
                        r.cells[16*u+j]=a.cells[16*u+j]+b.cells[16*u+perm[j]];
                total+=a.length+r.length;
            }
            assert(total==size_at(h+1));
            table.swap(data);
        }
    }

    template<class T>
    void score(const T* counts,u32 length,u32 multiplicity,Result& r) const {
        u32 n=0,m2=0,m4=0,m8=0;
        for (int i=0;i<keys*2;++i) {
            const T* v=counts+8*i;
            const int a=v[0]+v[4],b=v[1]+v[5],c=v[2]+v[6],d=v[3]+v[7];
            const auto l=sizes[i/2];
            n+=l*(a+b+c+d);
            m2+=l*std::abs(a+c-b-d);
            m4+=l*(std::abs(a-c)+std::abs(b-d));
            for (int j=0;j<4;++j) m8+=l*std::abs(int(v[j])-int(v[j+4]));
        }
        assert(n==length && m2<=n && m4<=n && m8<=n);
        r.mass+=u64(multiplicity)*n;
        r.t2+=u64(multiplicity)*m2;
        r.t4+=u64(multiplicity)*m4;
        r.t8+=u64(multiplicity)*m8;
    }

    void run(int high) const {
        Result r;
        for (const auto& a:table) score(a.cells.data(),a.length,1,r);
        r.emit(low,K);
        for (int h=low+1;h<=high;++h) {
            // Seed 1 produces exactly the complete list from h-1.
            // For seed 2 fix the bottom color and double the result.
            for (u32 upper=1;upper<(2u<<(h-low));upper+=2) {
                const Word w=expand(upper,h-low);
                for (u32 start=0;start<(1u<<low);start+=2) {
                    alignas(64) u32 counts[keys*16]={};
                    u32 phase=start,code=0,n=0;
                    for (u32 a:w) {
                        const auto& v=table[phase|a];
                        const auto& p=maps.inverse[code];
#ifdef KOLA_VECTOR
                        const auto idx=_mm512_loadu_si512(p.data());
                        for (int u=0;u<keys;++u) {
                            const auto src=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(
                                               &v.cells[16*u]));
                            auto b=_mm512_maskz_cvtepu16_epi32(65535,src);
                            auto delta=_mm512_maskz_permutexvar_epi32(65535,idx,b);
                            auto old=_mm512_load_si512(counts+16*u);
                            _mm512_store_si512(counts+16*u,_mm512_add_epi32(old,delta));
                        }
#else
                        for (int u=0;u<keys;++u)
                            for (int j=0;j<16;++j) counts[16*u+j]+=v.cells[16*u+p[j]];
#endif
                        n+=v.length;
                        phase=v.next;
                        code=act(code,v.code);
                    }
                    assert((code>>3)==(n&1));
                    score(counts,n,2,r);
                }
            }
            r.emit(h,K);
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc!=4) return 2;
    const int low=std::stoi(argv[1]), high=std::stoi(argv[2]), k=std::stoi(argv[3]);
    if (low<1 || k<0 || k>3 || k>low || low>21 || high<low || high>30 || high-low>14)
        return 2;
    std::puts("h,k,mass,mod2,mod4,mod8");
    switch (k) {
        case 0: Dictionary<0>(low).run(high); break;
        case 1: Dictionary<1>(low).run(high); break;
        case 2: Dictionary<2>(low).run(high); break;
        case 3: Dictionary<3>(low).run(high); break;
    }
}
