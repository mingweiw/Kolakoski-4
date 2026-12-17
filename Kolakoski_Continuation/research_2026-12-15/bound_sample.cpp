// g++ -O3 -std=c++17 -march=native bound_sample.cpp -o bound_sample
// ./bound_sample 12 8 240 10 0 256 256 512 > independent.csv
//
// Independent depth-first check for selected ranges of smooth_bound.cpp.
// State order, length representation and driver tests differ. The
// independent implementation examines BOTH bottom colors explicitly.
// With -DKOLA_STACK, instead test stack_bound.cpp with a table of
// total twos over all rows and explicit searches for BOTH score signs.
// An optional positive toll before the pairs of endpoints selects the
// constant cost per driver digit used in charged.cpp, in either mode.
#include "reference.hpp"
#ifdef KOLA_STACK
#include "reference_stack.hpp"
#endif
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions on
#endif

namespace {
using namespace reference;
using i64 = std::int64_t;

// At each derivative retain the last digit (low bit of tag-1), with
// tags 1,2 for a first singleton, 3,4 for a later singleton, and 5,6
// for a completed double. The stack is truncated at the test depth.
u64 push(u64 history, u32 digit) {
    const u32 tag=history&7;
    if (!tag) return 1+digit;
    const bool again=((tag-1)&1)==digit;
    if (again && tag>=5) return 0;
    u64 higher=history>>3;
    if (again || (tag>=3 && tag<=4)) {
        higher=push(higher,again?1:0);
        if (!higher) return 0;
    }
    return (higher<<3)+(again?5:3)+digit;
}

u64 reversed(u64 x,int h) {
    u64 y=0;
    for (int j=0;j<h;++j) y=(y<<1)|((x>>j)&1);
    return y;
}

struct Report {
    u64 count=0, positive=0;
    i64 peak=0;
    u64 best_phase=0, long_phase=0;
    std::string stem, best_stem, longest;
    std::vector<u64> hist;

    void write(int h,int d,int q,u64 from,u64 to,int toll) const {
        std::cout<<h<<','<<d<<','<<q<<','<<from<<','<<to<<','<<count<<','<<positive<<','
                 <<peak<<','<<longest.size()<<',';
        for (unsigned j=0;j<hist.size();++j) std::cout<<(j?" ":"")<<hist[j];
        std::cout<<','<<best_phase<<','<<best_stem<<','<<long_phase<<','<<longest;
        if (toll) std::cout<<','<<toll;
        std::cout<<std::endl;
    }
};

struct Test {
    const int h,d,q,toll;
    const u64 mask;
#ifdef KOLA_STACK
    const StackBlocks blocks;
#else
    const Blocks blocks;
#endif
    Test(int height,int tests,int scale,int cut,int cost) :
        h(height), d(tests), q(scale), toll(cost), mask((u64(1)<<(3*tests))-1), blocks(cut) {}

    // The lookup table uses at most 28 bits, but the upper recursion
    // can handle phases longer than 32 bits.
    struct Decoded {
        u64 state, size, twos;
    };
    Decoded read(int n,u32 digit,u64 state) const {
        if (n==blocks.depth) {
            const Part p=blocks.get(1+digit,u32(state));
            return {p.state,p.size,p.twos};
        }
        const u64 high=u64(1)<<(n-1);
        const u32 top=state/high;
        Decoded out=read(n-1,top,state%high);
        if (digit) {
            const Decoded second=read(n-1,top,out.state);
            out={second.state,out.size+second.size,out.twos+second.twos};
        }
        out.state+=(1-top)*high;
#ifdef KOLA_STACK
        ++out.size;
        out.twos+=digit;
#endif
        return out;
    }

    void visit(u64 initial,u64 at,u64 history,i64 credit,Report& r,int sign) const {
        assert(r.stem.size()<8192);
        for (u32 a=0;a<2;++a) {
            const u64 next=push(history,a)&mask;
            if (!next) continue;
#ifdef KOLA_STACK
            if (history || sign>0) ++r.count;
#else
            if (history || !(initial>>(h-1))) ++r.count;
#endif
            const Decoded block=read(h,a,at);
            i64 gain=credit+i64(sign)*q*(2*i64(block.twos)-i64(block.size))
                    -(toll ? toll : i64(block.size));
            if (gain<=0) continue;
            ++r.positive;
            if (r.hist.size()==r.stem.size()) r.hist.push_back(0);
            ++r.hist[r.stem.size()];
            r.stem.push_back('1'+a);
            if (gain>r.peak) {
                r.peak=gain;
                r.best_phase=initial;
                r.best_stem=r.stem;
            }
            if (r.stem.size()>r.longest.size()) {
                r.long_phase=initial;
                r.longest=r.stem;
            }
            visit(initial,block.state,next,gain,r,sign);
            r.stem.pop_back();
        }
    }

    void run(u64 from,u64 to) const {
        assert(from<to);
#ifdef KOLA_STACK
        assert(to<=(u64(1)<<h));
#else
        assert(to<=(u64(1)<<(h-1)));
#endif
        Report r;
        for (u64 i=from;i<to;++i) {
#ifdef KOLA_STACK
            for (int sign:{1,-1}) visit(i,reversed(i,h),0,0,r,sign);
#else
            for (u64 color=0;color<2;++color) {
                u64 p=i|(color<<(h-1));
                visit(p,reversed(p,h),0,0,r,1);
            }
#endif
        }
        r.write(h,d,q,from,to,toll);
    }
};
}

int main(int argc,char** argv) {
    if (argc<7) return 2;
    const int h=std::stoi(argv[1]),d=std::stoi(argv[2]),q=std::stoi(argv[3]),k=std::stoi(argv[4]);
    if (h<1 || h>38 || d<1 || d>14 || q<1 || q>1000000 || k<1 || k>std::min(h,28)) return 2;
    const bool priced=!(argc%2);
    const int toll=priced?std::stoi(argv[5]):0;
    if (priced && (toll<1 || toll>1000000000)) return 2;
#ifdef KOLA_STACK
    if (k>26) return 2;
#endif
    // Each bottom table call contributes fewer than 2^18 symbols.
    // Even in stack mode there are fewer than 2^(h-k) upper symbols
    // in addition to at most 2^(h-k) bottom calls.
    const u64 symbols=std::min(u64(1)<<(h+1),u64(262145)<<(h-k));
    if (__int128_t(8192)*((q+1)*symbols+toll)>=(u64(1)<<63)) return 2;
    std::cout<<"h,driver_depth,q,begin,end,visits,positive,max_charge,longest,count_by_length,"
               "peak_phase,peak_driver,long_phase,long_driver"<<(priced?",toll":"")<<std::endl;
    const Test test(h,d,q,k,toll);
    for (int i=5+priced;i<argc;i+=2) test.run(std::stoull(argv[i]),std::stoull(argv[i+1]));
}
