// Count distinct intrinsic center addresses at positive base-power blocks.
// OMP_NUM_THREADS=3 ./automaton_blocks cuts33.csv 22 11118121133111046 131072 177147 100000
// A separate bit for every (key, offset) at each requested block length.
// Optional environment BLOCK_SAMPLE_BITS limits the bit tables for small tests.
#include "checkpoints.hpp"
#include "table_memory.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <omp.h>

#ifdef NDEBUG
#error Assertions are required.
#endif
#ifndef MARK_LANES
#define MARK_LANES 10
#endif

namespace {
using namespace kola;
constexpr unsigned lanes=MARK_LANES;
constexpr unsigned chunk=512;
constexpr unsigned pending=64;

struct Marks {
    u64 width, offset, bins, mask, count, last;
    LargeTable<u64> bits;
    Marks(u64 block, u64 end, u64 size, u64 cap):
          width(block),offset(width/2),bins(std::min(size,cap)),mask(cap-1),
          count(end/width),last(count*width),
          bits(((bins+63)/64+262143)/262144*262144,0) {
        assert(count>=2);
    }
    u64 next(u64 start) const {
        const u64 i=start<=width+offset ? 1 : (start-offset+width-1)/width;
        assert(i>=1 && i*width+offset>=start);
        return i<count? i*width+offset : ~u64(0);
    }
    u64 advance(u64 current) const {
        return current+width<last ? current+width : ~u64(0);
    }
};

struct Pending {
    Marks* target[pending];
    const u64* key[pending];
    u32 offset[pending];
    unsigned active=0;
    u64* addr[pending];
    u64 value[pending];
    unsigned total=0;
    void commit() {
        for (unsigned j=0;j<total;++j)
            __atomic_fetch_or(addr[j],value[j],__ATOMIC_RELAXED);
        total=0;
    }
    void assign(Marks& m,u64 rank) {
        rank&=m.mask;
        assert(rank<m.bins);
        addr[total]=m.bits.data()+(rank>>6);
        __builtin_prefetch(addr[total],1,3);
        value[total]=u64(1)<<(rank&63);
        ++total;
    }
    void forward() {
        for (unsigned j=0;j<active;++j)
            assign(*target[j],*key[j]+offset[j]);
        active=0;
    }
    void record(Marks& m,const u64* base,u32 within) {
        __builtin_prefetch(base,0,2);
        target[active]=&m;
        key[active]=base;
        offset[active]=within;
        if (++active==pending) {
            commit();
            forward();
        }
    }
    void flush() { commit(); forward(); commit(); }
};

// The high cuts give independent ranges. Explicitly check both the low and
// high entering phases, along with the physical offset, at every range end.
struct Input {
    const Index& index;
    const Macros& macro;
    u64 ord=0, end=0, mask=0, tail=0;
    u32 left=0, phase=0, pos=0, remain=0;
    Input(const Index& i,const Macros& m):index(i),macro(m){}
    void init(const Cut& a,const Cut& b) {
        ord=a.ordinal;
        end=b.ordinal;
        phase=a.phase&(macro.flip*2-2);
        left=remain=0;
        tail=0;
    }
    u32 fill(u64* tape) {
        for (u32 i=0;i<chunk/64;++i) {
            u64 bits=tail;
            u32 used=left;
            left=0;
            tail=0;
            while (used<64) {
                if (!remain) {
                    if (ord==end) {
                        tape[i]=bits;
                        std::fill(tape+i+1,tape+chunk/64,0);
                        return 64*i+used;
                    }
                    const u32 digit=(index.word[ord/64]>>(ord&63))&1;
                    const u32 key=phase|digit;
                    ++ord;
                    const auto& h=macro.header[key&(macro.flip-1)];
                    pos=h.first;
                    remain=h.width;
                    mask=key&macro.flip ? ~u64(0) : 0;
                    phase=h.next^(key&macro.flip);
                }
                const u32 take=std::min(remain,64u);
                remain-=take;
                u64 part=macro.tape[pos++]^mask;
                if (take<64) part&=(u64(1)<<take)-1;
                bits|=part<<used;
                used+=take;
                if (used>64) {
                    left=used-64;
                    tail=part>>(take-left);
                }
            }
            tape[i]=bits;
        }
        return chunk;
    }
};

struct Item { u32 key, length; };

struct Plan {
    Index idx;
    Macros macro;
    int height;
    LargeTable<Entry> lookup;
    LargeTable<u64> rank;
    std::vector<Marks> marks;
    u32 maxwidth=0, flip;
    Plan(const char* file, int height,u64 end,const std::vector<u64>& widths,u64 cap):
        idx(file,end),macro(idx.height-height),height(height),
        rank(2u<<height),flip(1u<<height) {
        const Table tab(height);
        lookup.assign(tab.entries.begin(),tab.entries.end());
        u64 size=0;
        for (u32 k=0;k<rank.size();++k) {
            rank[k]=size;
            const u32 w=tab.lookup(k).length;
            size+=w;
            maxwidth=std::max(maxwidth,w);
        }
        assert(size==size_at(height));
        for (auto w:widths) {
            // Same physical site in W and in K=1W, one place further right in K.
            assert(w/2>=3*maxwidth && w-w/2>=3*maxwidth+2);
            marks.emplace_back(w,end,size,cap);
        }
    }
};

template<unsigned N> struct Cursor {
    u64 pos=0, next=0;
    std::array<u64,N> requested{};
    std::array<u64,N> seen{};
    void init(Plan& p, u64 start) {
        pos=start;
        next=~u64(0);
        for (unsigned j=0;j<N;++j) {
            requested[j]=p.marks[j].next(pos);
            next=std::min(next,requested[j]);
        }
    }
    void process(Plan& p, const Item* data, u32 n, Pending& queue) {
        const auto* last=data+n;
        while (data<last) {
            u64 x=pos;
            do { x+=data->length; ++data; } while (data<last && x<=next);
            pos=x;
            if (x<=next) break;
            const auto a=data[-1];
            const u64 start=x-a.length;
            next=~u64(0);
            for (unsigned j=0;j<N;++j) {
                auto& u=requested[j];
                if (u<x) {
                    assert(start<=u);
                    queue.record(p.marks[j],p.rank.data()+a.key,u-start);
                    u=p.marks[j].advance(u);
                    ++seen[j];
                }
                next=std::min(next,u);
            }
        }
    }
};

template<unsigned N> void run(Plan& p, u64 end) {
    const unsigned upper=p.macro.depth;
    const u64 jobs=p.idx.cuts.size()-1;
    const Entry* table=p.lookup.data();
    const u32 flip=p.flip;
    std::array<u64,N> seen{};
    u64 done=0, driver=0;
    #pragma omp parallel reduction(+:driver)
    {
        Pending queue;
        std::vector<Input> reader(lanes,Input(p.idx,p.macro));
        Cursor<N> cursor[lanes]{};
        alignas(64) Item decoded[lanes][chunk];
        alignas(64) u64 source[lanes][chunk/64];
        alignas(64) u32 phase[lanes]{}, used[lanes]{}, stop[lanes]{};
        #pragma omp for schedule(dynamic)
        for (u64 start=0;start<jobs;start+=lanes) {
            const unsigned count=std::min<u64>(jobs-start,lanes);
            for (unsigned i=0;i<count;++i) {
                const auto a=p.idx.cuts[start+i];
                const auto b=p.idx.cuts[start+i+1];
                reader[i].init(a,b);
                cursor[i].init(p,a.position);
                phase[i]=(a.phase>>upper)&~u32(1);
                stop[i]=phase[i];
            }
            bool more;
            do {
                more=false;
                for (unsigned i=0;i<lanes;++i) {
                    if (i<count) used[i]=reader[i].fill(source[i]);
                    else { std::fill_n(source[i],chunk/64,0); used[i]=0; }
                    more|=used[i]==chunk;
                    driver+=used[i];
                }
                for (u32 w=0;w<chunk/64;++w) {
                    u64 bits[lanes];
                    for (unsigned i=0;i<lanes;++i) bits[i]=source[i][w];
                    for (u32 b=0;b<64;++b) {
                        #pragma GCC unroll 16
                        for (unsigned i=0;i<lanes;++i) {
                            const u32 key=phase[i]|(bits[i]&1);
                            bits[i]>>=1;
                            const Entry e=table[key&(flip-1)];
                            phase[i]=e.next^(key&flip);
                            decoded[i][64*w+b]={key,e.length};
                        }
                    }
                }
                for (unsigned i=0;i<count;++i) {
                    cursor[i].process(p,decoded[i],used[i],queue);
                    if (used[i]==chunk) stop[i]=phase[i];
                    else if (used[i]) {
                        const auto k=decoded[i][used[i]-1].key;
                        stop[i]=table[k&(flip-1)].next^(k&flip);
                    }
                }
            } while (more);
            for (unsigned i=0;i<count;++i) {
                const auto b=p.idx.cuts[start+i+1];
                assert(cursor[i].pos==b.position);
                assert(stop[i]==((b.phase>>upper)&~u32(1)));
                assert(reader[i].phase==(b.phase&(2*p.macro.flip-2)));
            }
            const u64 n=__atomic_add_fetch(&done,u64(count),__ATOMIC_RELAXED);
            if (n/10000!=(n-count)/10000 || n==jobs)
                std::fprintf(stderr,"%lu / %lu ranges, CPU %.1fs\n",n,jobs,
                                double(std::clock())/CLOCKS_PER_SEC);
        }
        queue.flush();
        #pragma omp critical
        for (unsigned i=0;i<lanes;++i)
            for (unsigned j=0;j<N;++j) seen[j]+=cursor[i].seen[j];
    }
    std::puts("prefix,height,driver_through_cut,max_tile,block,offset,markers,bins,occupied,sum_ranks_mod_2p64");
    for (unsigned j=0;j<N;++j) {
        const auto& m=p.marks[j];
        assert(seen[j]+1==m.count);
        u64 total=0, sum=0;
        #pragma omp parallel for reduction(+:total,sum)
        for (u64 k=0;k<(m.bins+63)/64;++k) {
            u64 v=m.bits[k];
            total+=__builtin_popcountll(v);
            // Sum of occupied ranks, as an independent checksum on the bitmap.
            u64 contribution=64*k*__builtin_popcountll(v);
            for (unsigned b=0;b<6;++b) {
                const u64 step=u64(1)<<b;
                const u64 ones=~u64(0)/((u64(1)<<step)+1);
                contribution+=step*__builtin_popcountll(v&~ones);
            }
            sum+=contribution;
        }
        assert(total<=seen[j]);
        std::printf("%lu,%d,%lu,%u,%lu,%lu,%lu,%lu,%lu,%lu\n",end,p.height,driver,
                    p.maxwidth,m.width,m.offset,seen[j],m.bins,total,sum);
    }
}
} // namespace

int main(int argc,char** argv) {
    if (argc<5 || argc>7) {
        std::fprintf(stderr,"usage: automaton_blocks cuts.csv height end width [width [width]]\n");
        return 2;
    }
    const int height=std::stoi(argv[2]);
    const u64 end=std::stoull(argv[3]);
    std::vector<u64> widths;
    for (int i=4;i<argc;++i) widths.push_back(std::stoull(argv[i]));
    assert(height>=1 && height<=28 && end<size_at(36));
    std::ifstream f(argv[1]);
    std::string line;
    int upper=0;
    assert(std::getline(f,line) && (f>>upper) && height<upper && upper-height<=16);
    u64 cap=u64(1)<<60;
    if (const char* val=std::getenv("BLOCK_SAMPLE_BITS")) {
        const int bits=std::stoi(val);
        assert(bits>=1 && bits<=60);
        cap=u64(1)<<bits;
    }
    Plan p(argv[1],height,end,widths,cap);
    switch(widths.size()) {
        case 1: run<1>(p,end); break;
        case 2: run<2>(p,end); break;
        case 3: run<3>(p,end); break;
    }
}
