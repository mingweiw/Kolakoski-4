// gzip -cd data/missing.csv.gz | ./verify_ranges
//
// Independent four-endpoint replay. No guards are converted to adjacent
// tile lengths, and there is no identity about reversal in this check.
#include "tile.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstring>
#include <string>

#ifdef NDEBUG
#error Keep assertions in the verifier.
#endif

namespace {
using namespace kola;
using Digit=std::uint8_t; // digit minus 1
using Window=std::array<Digit,6>;

struct Replay {
    int limit;
    std::vector<Table> tables;
    std::vector<std::vector<u32>> inverse;
    std::vector<Digit> w, v;
    std::vector<u32> sums;

    explicit Replay(int k):limit(k) {
        for (int j=0; j<=k; ++j) {
            tables.emplace_back(j);
            const auto count=2u<<j;
            inverse.emplace_back(count,~0u);
            for (u32 x=0; x<count; ++x) {
                const auto e=tables[j].lookup(x);
                auto& slot=inverse[j][e.next|(x&1)];
                assert(slot==~0u);
                slot=x&~1u;
            }
        }
    }

    // Follow a cut in the literal word using only three neighbors
    // on either side. Discard complete prefixes at the new left end
    // and add their *final* lengths by forward evaluation.
    u64 endpoint(int d,u32 phase,u64 pos,Window a,int j) const {
        while (d) {
            Digit b[12];
            int used=0, mid=0;
            Digit c=(phase>>1)&1;
            for (int k=0;k<6;++k) {
                if (k==3) mid=used;
                b[used++]=c;
                if (a[k]) b[used++]=c;
                c^=1;
            }
            if (j==0 || (j==1 && !a[3])) --mid;
            if (j==3 || (j==2 && !a[2])) ++mid;
            assert(mid>=3 && used>=mid+3);
            phase=(phase>>1)&~1u;
            --d;
            for (int k=0;k<mid-3;++k) {
                const auto e=tables[d].lookup(phase|b[k]);
                pos+=e.length;
                phase=e.next;
            }
            std::copy_n(b+mid-3,6,a.begin());
        }
        return pos+3;
    }

    void check(int h,u64 phase,int seed,u32 size,u32 left,u32 right,bool offsets) {
        const u64 original=phase;
        assert(0<h && h<=32 && !(phase&1) && phase<(u64(2)<<h));
        assert(seed>=0 && seed<=2);
        // A fixed smooth neighborhood. W begins 221121221.
        w={1,1,0,0,1,0,1,1,0};
        u32 pivot=seed==1 ? 3 : 4;
        u32 end=pivot+(seed!=0);
        std::array<u32,4> cut{pivot,pivot,end,end};
        const int d=std::min(h-1,limit);
        for (int step=0; step<h-d; ++step) {
            v.clear();
            sums.clear();
            sums.push_back(0);
            Digit c=((phase>>1)^pivot)&1;
            for (auto a:w) {
                v.push_back(c);
                if (a) v.push_back(c);
                sums.push_back(v.size());
                c^=1;
            }
            const bool empty=cut[1]==cut[2];
            cut={sums[cut[0]]-1,
                 sums[cut[1]]-(empty || !w[cut[1]]),
                 sums[cut[2]]+(empty || !w[cut[2]-1]),
                 sums[cut[3]]+1};
            pivot=sums[pivot];
            end=sums[end];
            phase=(phase>>1)&~1u;
            w.swap(v);
            assert(cut[0]>=3 && cut[3]+3<=w.size() &&
                   cut[0]<=cut[1] && cut[1]<=pivot && pivot<=cut[2] && cut[2]<=cut[3]);
        }
        // Recover the suffix colors at the first window by inverting
        // a finite permutation, then read one common tape forward.
        u32 offset=cut[0]-3;
        for (u32 i=pivot; i>offset; --i)
            phase=inverse[d][phase|w[i-1]];
        u64 origin=0,tail=0;
        if (offsets) {
            u32 current=phase;
            for (u32 i=offset;i<end;++i) {
                if (i==pivot) assert(current==((original>>(h-d))&~1u));
                const auto e=tables[d].lookup(current|w[i]);
                current=e.next;
                if (i<pivot) origin+=e.length;
                tail+=e.length;
            }
        }
        std::array<u64,4> final{};
        u64 pos=0;
        for (int j=0; j<4; ++j) {
            for (; offset<cut[j]-3; ++offset) {
                const auto e=tables[d].lookup(phase|w[offset]);
                pos+=e.length;
                phase=e.next;
            }
            Window a{};
            std::copy_n(w.data()+offset,6,a.begin());
            final[j]=endpoint(d,phase,pos,a,j);
        }
        assert(final[1]-final[0]==left && final[2]-final[1]==size &&
               final[3]-final[2]==right);
        if (offsets) {
            assert(final[1]<=origin && origin<=tail && tail<=final[2]);
            std::printf("%d,%lu,%d,%lu,%lu\n",h,original,seed,origin-final[1],tail-origin);
        }
    }
};
} // namespace

int main(int argc,char** argv) {
    const bool offsets=argc>=2 && std::string(argv[argc-1])=="--offsets";
    if (offsets) --argc;
    if (argc>2) return 2;
    const int k=argc==2 ? std::stoi(argv[1]) : 19;
    if (k<0 || k>22) return 2;
    Replay replay(k);
    char input[256];
    assert(std::fgets(input,sizeof input,stdin) &&
           std::strcmp(input,"N,height,phase,seed,minimum,left,right\n")==0);
    int n,h,seed;
    if (offsets) std::puts("height,phase,seed,margin,width");
    unsigned long phase;
    unsigned m,l,r;
    unsigned long count=0;
    while (std::fgets(input,sizeof input,stdin)) {
        int used=0;
        assert(std::sscanf(input,"%d,%d,%lu,%d,%u,%u,%u%n",
                           &n,&h,&phase,&seed,&m,&l,&r,&used)==7);
        assert(input[used]=='\n' && h<=n && n<=34);
        replay.check(h,phase,seed,m,l,r,offsets);
        ++count;
    }
    assert(std::feof(stdin) && !std::ferror(stdin) && count>0);
    std::fprintf(offsets?stderr:stdout,"Checked all four endpoints in %lu missing classes\n",count);
}
