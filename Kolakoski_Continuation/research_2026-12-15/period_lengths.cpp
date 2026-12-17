// Longest smooth periodic factor at each lag up to a limit.
// Read prefixes in lexicographic order. Keep only the half starting with 1.
// Each accepted prefix is tested by continuing it periodically to failure.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using Byte=unsigned char;
using u64=std::uint64_t;
constexpr int depth=48, width=8194;

struct Saved {
    u64 count=0, hits=0, squares=0, overlaps=0;
    int best=-1;
    std::string witness;
};

struct Search {
    int end;
    int lag=0, at_least=0;
    bool thirds=false;
    // With --peaks, read (lag, match) for every lag 1..end in order.
    std::vector<int> peaks;
    std::vector<Saved> out;
    std::array<int,depth> n{};
    Byte x[depth][width]{}, trail[width]{};
    u64 visits=0;
    explicit Search(int m):end(m),out(m+1) {}
    int add(int j,Byte a) {
        assert(j<depth && n[j]<width);
        const int k=n[j];
        Byte* w=x[j];
        int z=j;
        if (k && w[k-1]==a) {
            if (k>1 && w[k-2]==a) return -1;
            z=add(j+1,2);
        } else if (k>1 && w[k-2]!=w[k-1]) z=add(j+1,1);
        if (z<0) return -1;
        w[k]=a;
        ++n[j];
        return z;
    }
    void undo(int k) {
        for (;k>=0;--k) --n[k];
    }
    void test(int p) {
        Saved& r=out[p];
        r.count+=2;
        int j=0;
        for (;;) {
            // Once j>=p we have written x[0][j] in an earlier iteration.
            int z=add(0,x[0][j]);
            if (z<0) break;
            trail[j++]=Byte(z);
        }
        if (!peaks.empty()) assert(j<=peaks[p]);
        if ((p==lag && j>=at_least) || (!peaks.empty() && j==peaks[p])
            || (thirds && p>=154 && !(p%2) && 25*(j+6)>7*p)) {
            for (int i=0;i<p;++i) std::putchar('0'+x[0][i]);
            std::printf(" %d\n",j);
        }
        if (j>=p) r.squares+=2;
        if (j>p) r.overlaps+=2;
        if (j>=r.best) {
            if (j>r.best) {
                r.hits=0;
                r.best=j;
                r.witness.clear();
                for (int i=0;i<p;++i) r.witness.push_back('0'+x[0][i]);
            }
            r.hits+=2;
        }
        while (j>0) undo(trail[--j]);
        assert(n[0]==p);
    }
    void visit(int p) {
        if (p) test(p);
        if (p==end) {
            if (!(++visits%262144))
                std::fprintf(stderr,"%llu leaves, CPU %.3f\n",
                        static_cast<unsigned long long>(visits),double(std::clock())/CLOCKS_PER_SEC);
            return;
        }
        for (Byte a=1;a<=(p?2:1);++a) {
            int k=add(0,a);
            if (k<0) continue;
            visit(p+1);
            undo(k);
        }
    }
    void run() {
        visit(0);
        for (int l:n) assert(!l);
        if (lag || thirds) return;
        if (!peaks.empty()) {
            for (int i=1;i<=end;++i) assert(out[i].best==peaks[i]);
            return;
        }
        std::puts("lag,roots,max_match,root,squares,overlaps,attaining");
        for (int i=1;i<=end;++i) {
            auto& r=out[i];
            assert(r.count && r.best>0 && r.hits>0);
            std::printf("%d,%llu,%d,%s,%llu,%llu,%llu\n",i,
                         static_cast<unsigned long long>(r.count),r.best,r.witness.c_str(),
                         static_cast<unsigned long long>(r.squares),
                         static_cast<unsigned long long>(r.overlaps),
                         static_cast<unsigned long long>(r.hits));
        }
    }
};
}

int main(int argc,char** argv) {
    if (argc!=2 && argc!=3) return 2;
    int end=std::stoi(argv[1]);
    if (end<1 || end>2048) return 2;
    Search s(end);
    if (argc==3 && std::string(argv[2])=="--peaks") {
        s.peaks.push_back(0);
        for (int i=1;i<=end;++i) {
            int p,m;
            if (std::scanf("%d %d",&p,&m)!=2 || p!=i || m<1) return 2;
            s.peaks.push_back(m);
        }
    } else if (argc==3 && std::string(argv[2])=="--thirds") {
        if(end!=256) return 2;
        s.thirds=true;
    } else if (argc==3) {
        s.lag=end;
        s.at_least=std::stoi(argv[2]);
        if (s.at_least<0) return 2;
    }
    s.run();
    return std::fflush(stdout)?1:0;
}
