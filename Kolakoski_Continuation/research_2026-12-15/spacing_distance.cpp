// Actual distances between copies of the initial word in any smooth row.
// Use an independent finite-state driver. See initial_spacing.md.
#include "positive.hpp"
#include "sum_index.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <ctime>
#ifdef NDEBUG
#error Assertions required.
#endif

namespace {
constexpr int max_gap=1024, max_depth=38;
struct Result {
    u64 count=0, least=0, ties=0;
    int gap=0;
    std::string driver;
};
struct Scan {
    int stop, top, base;
    bound::Language lang;
    kola::Decoder dec;
    std::array<Result,max_depth+1> data;
    u32 v[max_gap+1]{};
    u64 lengths[max_gap+1][max_depth+1]{};
    u64 words[max_gap+1]{}, both[max_gap+1]{};

    Scan(int n,int d,int h,int a,int e):
        stop(n),top(h),base(a),lang(d),dec(e) {}

    static u64 mask(int h) { return (2ull<<h)-2; }

    void test(int j,u32 phase) {
        for (int h=1;h<=top;++h) {
            u64 size;
            if (h<=base) {
                if ((phase&mask(h))!=mask(h)) break;
                size=lengths[j][h];
            } else {
                u64 p=mask(h);
                size=0;
                for (int i=0;i<j;++i) {
                    auto t=dec.step(h,p|v[i]);
                    size+=t.first;
                    p=t.second;
                }
                if (p!=mask(h)) break;
            }
            auto& x=data[h];
            ++x.count;
            if (!x.least || size<x.least) {
                x.least=size; x.gap=j; x.ties=0; x.driver.clear();
                for (int i=0;i<j;++i) x.driver+=char('1'+v[i]);
            }
            if (size==x.least) ++x.ties;
        }
    }
    void visit(int j,u32 state,u32 phase) {
        assert(j<=stop && state<lang.links.size());
        const auto link=lang.links[state];
        if (j>0 && j%2==0) {
            words[j]+=(link.digit[0]!=0)+(link.digit[1]!=0);
            if (link.digit[1]) {
                ++both[j];
                test(j,phase);
            }
        }
        if (j==stop) return;
        for (u32 c=(j==0);c<2;++c) {
            if (!link.digit[c]) continue;
            v[j]=c;
            u32 key=phase|c;
            for (int h=1;h<=base;++h) {
                u32 k=key&u32(mask(h)|1);
                lengths[j+1][h]=lengths[j][h]+dec.levels[h].lookup(k).length;
            }
            visit(j+1,link.digit[c],dec.levels[base].lookup(key).next);
        }
    }
    void run() {
        visit(0,0,u32(mask(base)));
        std::cout<<"h,through,count,minimum,lag,ties,driver\n";
        for (int h=1;h<=top;++h) {
            const auto& x=data[h];
            assert(x.count && x.ties && x.least);
            std::cout<<h<<','<<stop<<','<<x.count<<','<<x.least<<','
                     <<x.gap<<','<<x.ties<<','<<x.driver<<'\n';
        }
        std::cerr<<"lag,starts2,ends2\n";
        for (int j=2;j<=stop;j+=2)
            std::cerr<<j<<','<<words[j]<<','<<both[j]<<'\n';
    }
};
}
int main(int argc,char** argv) {
    if (argc!=6) {
        std::cerr<<"usage: spacing_distance LAST_LAG DRIVER_DEPTH MAX_H BASIC_DEPTH TABLE_DEPTH\n";
        return 2;
    }
    const int n=std::stoi(argv[1]),d=std::stoi(argv[2]),h=std::stoi(argv[3]);
    const int a=std::stoi(argv[4]),e=std::stoi(argv[5]);
    if (n<2 || n>max_gap || n%2 || d<1 || d>15 || h<1 || h>max_depth ||
        a<1 || a>h || a>e || e>23) return 2;
    Scan(n,d,h,a,e).run();
}
