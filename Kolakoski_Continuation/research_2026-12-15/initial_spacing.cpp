// Distance between two seed-2 keys with all entering colors 2.
// Extend exactly the smooth driver prefixes using a stack of trimmed
// derivatives. See initial_spacing.md. Keep assertions enabled.
#include "sum_index.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <string>
#include <memory>
#ifdef NDEBUG
#error Assertions are needed.
#endif

namespace {
using namespace kola;
constexpr int max_lag=8192, max_deriv=40, max_h=60;
struct Results {
    u64 words=0,equal=0,deep=0;
    int best=-1;
    std::string witness;
    u64 count=0,hash=0;
};
struct Search {
    const int last, start, limit, depth, delta;
    const Decoder dec;
    const u32 initial;
    u32 words[max_deriv+1][max_lag+2]{};
    int length[max_deriv+1]{};
    Results rows[max_lag+2];
    u64 leaves=0;

    Search(int n,int s,int h,int d,int u):
        last(n),start(s),limit(h),depth(d),delta(u),dec(d),
        initial((2u<<s)-2) {}

    // Digit 1 is stored as 0, digit 2 as 1. New internal singletons
    // or retained doubles are the only additions to the derivative.
    int append(int j,u32 x) {
        assert(j<=max_deriv);
        u32 *w=words[j];
        const int n=length[j];
        int end=j;
        if (n && w[n-1]==x) {
            if (n>1 && w[n-2]==x) return -1;
            end=append(j+1,1);
        } else if (n>1 && w[n-2]!=w[n-1]) end=append(j+1,0);
        if (end<0) return -1;
        w[n]=x;
        ++length[j];
        return end;
    }
    int further(int n) const {
        for (int h=std::min(limit,start+delta);;h=std::min(limit,h+delta)) {
            const u64 mask=(2ull<<h)-2;
            u64 phase=mask;
            for (int i=0;i<n;++i) phase=dec.step(h,phase|words[0][i]).second;
            assert((phase&initial)==initial);
            if (phase!=mask) return __builtin_ctzll(phase^mask)-1;
            if (h==limit) return h;
        }
    }
    void record(int n,int h) {
        auto& r=rows[n];
        if (h<r.best) return;
        if (h>r.best) {
            r.best=h;
            r.witness.clear();
            for (int j=0;j<n;++j) r.witness+=char('1'+words[0][j]);
            r.count=r.hash=0;
        }
        ++r.count;
        // Hash the ordered ties, sampling each word by its final
        // 24 letters. The witness is always the full first word.
        u32 sig=0;
        for (int j=std::max(0,n-24);j<n;++j) sig=2*sig+words[0][j];
        r.hash=r.hash*1000000007+sig;
    }
    void visit(int n,u32 phase) {
        if (n==last+1) {
            ++leaves;
            if (leaves%1048576==0)
                std::fprintf(stderr,"%llu leaves, CPU %.2f\n",
                      (unsigned long long)leaves,double(clock())/CLOCKS_PER_SEC);
            return;
        }
        for (u32 x:{0u,1u}) {
            const int end=append(0,x);
            if (end<0) continue;
            if (!(n&1)) {
                auto& r=rows[n];
                ++r.words;
                if (x==1) {
                    ++r.equal;
                    if (phase==initial) {
                        ++r.deep;
                        record(n,further(n));
                    } else {
                        int h=__builtin_ctz(phase^initial)-1;
                        if (h>=r.best) record(n,h);
                    }
                }
            }
            visit(n+1,dec.levels[start].lookup(phase|x).next);
            for (int j=0;j<=end;++j) --length[j];
        }
    }
    void run() {
        int first=append(0,1);
        assert(first==0);
        visit(1,dec.levels[start].lookup(initial|1).next);
        assert(leaves==rows[last].words);
        std::cout<<"lag,starts2,ends2,deep,max_h,ties,hash,driver\n";
        for (int n=2;n<=last;n+=2) {
            auto& r=rows[n];
            assert(r.equal && r.best>=1 && r.count);
            std::cout<<n<<','<<r.words<<','<<r.equal<<','<<r.deep<<','
                     <<r.best<<','<<r.count<<','<<r.hash<<','<<r.witness<<'\n';
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc!=6) {
        std::fprintf(stderr,"usage: initial_spacing LAST_LAG FIRST_BITS MAX_BITS DEPTH STEP\n");
        return 2;
    }
    int n=std::stoi(argv[1]),s=std::stoi(argv[2]),h=std::stoi(argv[3]);
    int d=std::stoi(argv[4]),delta=std::stoi(argv[5]);
    if (n<2 || n>max_lag || n%2 || h>max_h || s<1 || s>h ||
        d<s || d>25 || delta<1 || delta>max_h) return 2;
    std::make_unique<Search>(n,s,h,d,delta)->run();
}
