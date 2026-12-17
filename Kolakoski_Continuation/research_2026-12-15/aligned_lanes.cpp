// Interleave independent intervals of the high cut list to hide latency.
// ./aligned_lanes N cuts.csv [first_job past_job] [--after-even] >interval.csv
#include "checkpoints.hpp"
#include <algorithm>
#include <array>
#include <ctime>
#include <cstdio>
#include <memory>
#include <vector>
#include <omp.h>

#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#ifndef KOLA_LANES
#define KOLA_LANES 4
#endif

namespace {
using namespace kola;
constexpr unsigned lanes=KOLA_LANES;
constexpr unsigned tape_length=256;
constexpr unsigned key_bits=17;
constexpr u32 key_mask=(1u<<key_bits)-1;
constexpr u64 inf=~u64(0);


struct Stats {
    u64 hist[256]{};
    u64 blocks=0, good=0, single=inf, best=0, clipped=0, driver=0;
    u64 min_types=inf, worst=inf, max_types=0, pairs=0;

    void add(const Stats& a) {
        for (int i=0;i<256;++i) hist[i]+=a.hist[i];
        blocks+=a.blocks; good+=a.good; clipped+=a.clipped; driver+=a.driver;
        single=std::min(single,a.single); best=std::max(best,a.best);
        if (a.min_types<min_types || (a.min_types==min_types && a.worst<worst)) {
            min_types=a.min_types;
            worst=a.worst;
        }
        max_types=std::max(max_types,a.max_types);
        pairs=std::max(pairs,a.pairs);
    }

    void write(int n,u64 start,u64 end,u64 first,u64 past,u32 width,u32 cutoff) const {
        u64 total=0;
        unsigned top=0;
        for (unsigned m=1;m<=255;++m) {
            assert(hist[m]%m==0);
            if (hist[m]) top=m;
            total+=hist[m];
        }
        assert(total==blocks*width && blocks==past-first);
        std::puts("job0,job1,block0,block1,N,h,sites,blocks,block_size,threshold,good_sites,"
                  "min_good_per_block,max_good_per_block,max_m,blocks_with_clip,"
                  "complete_driver_count,min_distinct,worst_index,max_distinct,"
                  "max_collision_numerator,site_histogram");
        std::printf("%lu,%lu,%lu,%lu,%d,%d,%lu,%lu,%u,%u,%lu,%lu,%lu,%u,%lu,%lu,%lu,%lu,%lu,%lu,",
             start,end,first,past,n,n/2,total,blocks,width,cutoff,good,single,best,top,
             clipped,driver,min_types,worst,max_types,pairs);
        for (unsigned i=1;i<=top;++i) std::printf("%s%lu",i>1?" ":"",hist[i]);
        std::puts("");
    }
};

struct Reader {
    const Index& index;
    const Macros& macro;
    const u64 word_base;
    u32 phase=0, head=0, count=0, tail=0;
    u64 mask=0, pending=0, ordinal=0;

    Reader(const Index& x, const Macros& m, u64 base) : index(x),macro(m),word_base(base) {}
    void reset(const Cut& c) {
        phase=c.phase&(2*macro.flip-2);
        tail=count=head=0;
        ordinal=c.ordinal;
    }

    // The final partial group may be padded, only beyond all available
    // driver digits. Its true length is checked by the consumer.
    template <bool Last>
    u32 get(u64* out) {
        u32 j=0;
        for (unsigned w=0;w<tape_length/64;++w) {
            unsigned used=tail;
            u64 r=tail ? pending : 0;
            tail=0;
            while (used<64) {
                if (!count) {
                    if (Last && ordinal>=index.cuts.back().ordinal) {
                        out[w]=r;
                        std::fill(out+w+1,out+tape_length/64,u64(0));
                        return j+used;
                    }
                    assert(ordinal<index.cuts.back().ordinal);
                    const u64 slot=ordinal/64-word_base;
                    assert(slot<index.word.size());
                    const u32 top=phase|((index.word[slot]>>(ordinal%64))&1);
                    ++ordinal;
                    const auto a=macro.header[top&(macro.flip-1)];
                    head=a.first;
                    count=a.width;
                    mask=top&macro.flip ? inf : 0;
                    phase=a.next^(top&macro.flip);
                }
                unsigned take=std::min(count,64u);
                count-=take;
                u64 z=macro.tape[head++]^mask;
                if (take<64) z&=(u64(1)<<take)-1;
                r|=z<<used;
                used+=take;
                if (used>64) {
                    tail=used-64;
                    pending=z>>(take-tail);
                }
            }
            out[w]=r;
            j+=64;
        }
        return j;
    }
};

struct Plan {
    const u32 k, size, cutoff, step;
    const u64 stop, skip;
    u64 word_base=0;
    Index index;
    Macros macro;
    std::vector<u32> table;
    Plan(int n,const char* path,bool more):k(n/2),size(size_at(k)),
          cutoff((size_at(2*k)/2)>>(3*k)),step(2u<<k),
          stop(size_at(n)/size),skip(more ? stop/3 : 0),
          index(path,size_at(n),false,false),macro(index.height-k),table(step) {
        const Table lower(k);
        for (u32 j=0;j<step;++j) {
            auto x=lower.lookup(j);
            assert(x.length<(1u<<(32-key_bits)) && x.next<step && !(x.next&1));
            table[j]=(x.length<<key_bits)|x.next;
        }
    }
    u64 block(u64 i) const {
        return std::max(skip,std::min(stop,(index.cuts[i].position+size-1)/size));
    }
    void prepare(u64 first,u64 end) {
        // Select entire aligned blocks by their left endpoints. When extending
        // an even height, the first checkpoint may lie just before the seam.
        // After the last checkpoint at most one extra block and one buffer
        // are needed. Every top letter produces at least one driver digit.
        word_base=index.cuts[first].ordinal/64;
        const u64 past=std::min(index.cuts.back().ordinal,
                                index.cuts[end].ordinal+size+2*tape_length);
        index.word.reserve((past+63)/64-word_base);
        ByteStream stream;
        for (u64 i=0;i<past;i+=64) {
            u64 w=stream.chunk(i);
            if (i/64>=word_base) index.word.push_back(w);
        }
    }
};

struct Cell {
    const Plan& p;
    Reader src;
    std::vector<std::uint8_t> counts;
    // Index j records mass covered at least j times. A wrap of an
    // eight-bit counter gives a positive bin zero and is rejected.
    alignas(64) u32 bins[256];
    u64 pos=0, block=0, limit=0;
    u32 left=0, prev=0, copies=0;
    Stats acc;
    bool last=false;
    explicit Cell(const Plan& q):p(q),src(p.index,p.macro,p.word_base),counts(p.step) {}
    void clear() {
        std::fill(counts.begin(),counts.end(),0);
        std::fill_n(bins,256,0);
        left=prev=copies=0;
    }
    void start(u64 i) {
        block=p.block(i);
        limit=p.block(i+1);
        last=(p.index.cuts.back().position-p.index.cuts[i+1].position
            <p.size+u64(32768)*tape_length);
        pos=p.index.cuts[i].position;
        src.reset(p.index.cuts[i]);
        clear();
    }
    void finish(u32 key,u32 right) {
        assert(!bins[0] && left<p.size && right<p.size);
        if (left) {
            const unsigned i=1+counts[prev];
            assert(i<=255);
            bins[i]+=left;
        }
        if (right) {
            const unsigned i=1+counts[key];
            const u32 len=p.table[key]>>key_bits;
            const u32 twice=left && prev==key && left+right>len ? left+right-len : 0;
            assert(i+(twice>0)<=255);
            bins[i]+=right-twice;
            if (twice) bins[i+1]+=twice;
        }
        u64 total=0, good=0, pairs=0;
        for (unsigned j=1;j<=255 && bins[j];++j) {
            const u32 a=bins[j], b=j<255?bins[j+1]:0;
            assert(a>=b);
            const u64 v=u64(j)*(a-b);
            pairs+=j*v;
            acc.hist[j]+=v;
            total+=v;
            if (j<=p.cutoff) good+=v;
        }
        assert(total==p.size);
        ++acc.blocks;
        acc.driver+=copies+(left>0);
        acc.clipped+=!!(left||right);
        acc.good+=good;
        acc.single=std::min(acc.single,good);
        acc.best=std::max(acc.best,good);
        acc.pairs=std::max(acc.pairs,pairs);
        if (bins[1]<acc.min_types || (bins[1]==acc.min_types && block<acc.worst)) {
            acc.worst=block;
            acc.min_types=bins[1];
        }
        acc.max_types=std::max(acc.max_types,u64(bins[1]));
        ++block;
        if (block<limit) clear();
    }
    // The interior loop works on distances bounded by one block.
    // For a crossing we account for both parts of the same tile.
    void consume(const u32* data,unsigned n) {
        const u32* const end=data+n;
        while (data!=end && block<limit) {
            u64 begin=p.size*block;
            while (pos<begin && data!=end) {
                const u32 item=*data++;
                pos+=item>>key_bits;
                if (pos>begin) {
                    prev=item&key_mask;
                    left=pos-begin;
                }
            }
            if (data==end) break;
            u32 avail=begin+p.size-pos;
            const u32* first=data;
            std::uint8_t* const counter=counts.data();
            while (data!=end) {
                const u32 item=*data;
                const u32 len=item>>key_bits;
                if (len>avail) break;
                ++data;
                avail-=len;
                const unsigned c=++counter[item&key_mask];
                bins[c]+=len;
            }
            copies+=data-first;
            pos=begin+p.size-avail;
            if (data==end && avail) break;
            if (!avail) finish(0,0);
            else {
                const u32 item=*data++;
                finish(item&key_mask,avail);
                pos+=item>>key_bits;
                prev=item&key_mask;
                left=(item>>key_bits)-avail;
            }
        }
        assert(n==tape_length || block==limit);
    }
};

struct Batch {
    const Plan& p;
    std::vector<Cell> a;

    explicit Batch(const Plan& q):p(q) {
        a.reserve(lanes);
        for (unsigned j=0;j<lanes;++j) a.emplace_back(p);
    }
    void run(u64 first,u64 end) {
        alignas(64) u32 phase[lanes]{}, valid[lanes];
        alignas(64) u32 tape[lanes][tape_length];
        alignas(64) u64 raw[lanes][tape_length/64];
        bool live=false;
        for (unsigned j=0;j<lanes;++j) {
            if (first+j>=end) {
                a[j].limit=a[j].block=0;
                continue;
            }
            a[j].start(first+j);
            phase[j]=(p.index.cuts[first+j].phase>>p.macro.depth)&~u32(1);
            live|=a[j].block<a[j].limit;
        }
        const u32* table=p.table.data();
        while (live) {
            live=false;
            for (unsigned j=0;j<lanes;++j) {
                auto& v=a[j];
                if (v.block<v.limit) valid[j]=v.last ? v.src.get<true>(raw[j]) : v.src.get<false>(raw[j]);
                else { std::fill_n(raw[j],tape_length/64,u64(0)); valid[j]=0; }
            }
            for (unsigned w=0;w<tape_length/64;++w) {
                u64 bits[lanes];
                for (unsigned j=0;j<lanes;++j) bits[j]=raw[j][w];
                for (unsigned i=0;i<64;++i) {
                    #pragma GCC unroll 32
                    for (unsigned j=0;j<lanes;++j) {
                        const u32 key=(phase[j]&key_mask)|(bits[j]&1);
                        const u32 entry=table[key];
                        bits[j]>>=1;
                        tape[j][64*w+i]=(entry&~key_mask)|key;
                        phase[j]=entry;
                    }
                }
            }
            for (unsigned j=0;j<lanes;++j) {
                auto& v=a[j];
                if (v.block<v.limit) {
                    v.consume(tape[j],valid[j]);
                    live|=v.block<v.limit;
                }
            }
        }
    }
};
} // namespace

int main(int argc,char** argv) {
    const bool more=argc>=4 && std::string(argv[argc-1])=="--after-even";
    if (more) --argc;
    if (argc!=3 && argc!=5) return 2;
    int n=std::stoi(argv[1]);
    if (n<4 || n>33 || (more && !(n%2))) return 2;
    Plan p(n,argv[2],more);
    const u64 jobs=p.index.cuts.size()-1;
    u64 first=argc>3 ? std::stoull(argv[3]):0;
    const u64 end=argc>3 ? std::stoull(argv[4]):jobs;
    if (first>=end || end>jobs || p.block(first)==p.block(end)) return 2;
    while (first+1<end && p.block(first+1)==p.skip) ++first;
    p.prepare(first,end);
    Stats result;
    u64 done=0;
    const double begin=omp_get_wtime();
    const auto tick=std::clock();
    std::fprintf(stderr,"Starting jobs %lu through %lu of %lu\n",first,end-1,jobs);
    #pragma omp parallel
    {
        Batch batch(p);
        #pragma omp for schedule(dynamic,1)
        for (u64 i=first;i<end;i+=lanes) {
            batch.run(i,end);
            u64 value;
            const u64 increment=std::min<u64>(lanes,end-i);
            #pragma omp atomic capture
            { done+=increment; value=done; }
            if (value/1000!=(value-increment)/1000 || value==end-first)
                std::fprintf(stderr,"%lu jobs completed, CPU %.3f s\n",value,
                             double(std::clock()-tick)/CLOCKS_PER_SEC);
        }
        #pragma omp critical
        for (const Cell& v:batch.a) result.add(v.acc);
    }
    assert(result.blocks==p.block(end)-p.block(first));
    result.write(n,first,end,p.block(first),p.block(end),p.size,p.cutoff);
    std::fprintf(stderr,"Wall %.3fs, driver letters %lu, lanes %u\n",
                 omp_get_wtime()-begin,result.driver,lanes);
}
