// ./wide_counts 33 29 cuts33.csv raw/all > double.csv
// Optional final argument K writes matches to the first K phases to
// raw/all{32,33}.starts. These cuts give lower bounds at all later depths.
// A further argument H emits selected cuts through height H for the
// first repeated block calculation (see highcuts.hpp).
// Independent pass over top cuts. Obtain the two highest count files in
// nibble format, and both marked histograms. No 32-bit limit on keys.
#include "checkpoints.hpp"
#include "two_flips.hpp"
#include "highcuts.hpp"

#include <algorithm>
#include <array>
#include <ctime>
#include <iostream>
#include <map>
#include <stdexcept>

#ifdef NDEBUG
#error Assertions are required for the nibble table and the independent replay.
#endif

namespace {
using namespace kola;
using Byte=std::uint8_t;

struct Counts {
    const u64 flip;
    LargeTable<Byte> packed;
    explicit Counts(int h):flip(u64(1)<<h),packed(flip) {}
    u32 read(u64 key) const { return (packed[key>>1]>>(4*(key&1)))&15; }
    void prepare(u64 key,bool two) const {
        __builtin_prefetch(&packed[key>>1],1,1);
        if (two) __builtin_prefetch(&packed[(key^flip)>>1],0,1);
    }
    void add(u64 key) {
        assert(read(key)<15);
        packed[key>>1]+=1u<<(4*(key&1));
    }
    void emit(int n,u64 last,u64 tail,const std::string& stem) const {
        const u64 count=u64(1)<<n;
        std::ofstream f(stem+std::to_string(n)+".nib",std::ios::binary);
        f.exceptions(std::ios::badbit|std::ios::failbit);
        f<<n<<' '<<last<<' '<<tail<<'\n';
        if (count==flip) {
            f.write(reinterpret_cast<const char*>(packed.data()),packed.size());
        } else {
            // The rows have the very same W driver. Drop only the last
            // phase bit, at the instant the smaller prefix ends.
            assert(flip==2*count);
            std::array<Byte,65536> bytes;
            for (u64 i=0;i<count;) {
                const auto m=std::min<u64>(bytes.size(),count-i);
                for (u64 j=0;j<m;++j) {
                    u32 x=packed[i+j],y=packed[count+i+j];
                    assert((x&15)+(y&15)<16 && (x>>4)+(y>>4)<16);
                    bytes[j]=x+y;
                }
                f.write(reinterpret_cast<const char*>(bytes.data()),m);
                i+=m;
            }
        }
        f.close();
    }
};

struct Matches {
    std::map<u64,u32> seen;
    std::array<Byte,65536> filter{};
    std::ofstream file;
    u32 targets=0;
    u32 prior_digit=0;

    void open(int h,const std::string& stem,u32 limit) {
        targets=limit;
        file.exceptions(std::ios::badbit|std::ios::failbit);
        file.open(stem+std::to_string(h)+".starts");
        file<<"height,ordinal,key,position,width,left,copy\n";
    }
    void take(int h,u64 p,u64 key,u64 position,u64 width,u32 prior) {
        const auto i=key&65535;
        if (p<targets) {
            filter[i]=filter[i^1]=1;
            seen.emplace(key,0);
            seen.emplace(key^1,0);
        }
        if (filter[i]) {
            auto it=seen.find(key);
            if (it!=seen.end()) {
                assert(it->second==prior);
                file<<h<<','<<p<<','<<key<<','<<position<<','<<width<<','
                    <<prior_digit<<','<<++it->second<<'\n';
            }
        }
        prior_digit=1+(key&1);
    }
};

struct Law {
    const int h;
    const u64 end;
    u64 pos=0;
    std::array<u64,16> bins{};
    Matches starts;
    bool done=false;
    explicit Law(int height):h(height),end(size_at(h)) { bins[0]=end; }

    void see(u64 key,u64 width,u32 prior,u64 ordinal,const Counts& counts,
             const std::string& stem) {
        assert(!done && key<(u64(2)<<h) && pos<=end && width);
        const u64 kept=std::min(end-pos,width);
        if (kept) {
            if (starts.targets) starts.take(h,ordinal,key,pos,width,prior);
            assert(prior<15 && bins[prior]>=kept);
            bins[prior]-=kept;
            bins[prior+1]+=kept;
        }
        pos+=width;
        if (kept==width) return;
        done=true;
        if (starts.targets) starts.file.close();
        counts.emit(h,key,kept,stem);
        u64 total=0,mass=0,pairs=0;
        u32 top=0;
        for (u32 j=0;j<bins.size();++j) {
            total+=bins[j]; mass+=j*bins[j]; pairs+=j*j*bins[j];
            if (bins[j]) top=j;
        }
        assert(total==end && mass==end);
        std::cout<<h<<','<<end<<','<<ordinal<<','<<key<<','<<kept<<','
                 <<end-bins[0]<<','<<pairs<<','<<top<<',';
        for (u32 j=0;j<=top;++j) std::cout<<(j?" ":"")<<bins[j];
        std::cout<<std::endl;
    }
};

constexpr u32 lanes=24;
struct Unit { u32 phase, length, before; };
struct Start { u32 top, index; };
struct Event { u64 key; u32 length,before; };
struct Batch {
    std::vector<Byte> digits;
    std::vector<Start> start;
    std::vector<Unit> small;
    u32 phase;

    void expand(const Macros& upper,ByteStream& word,const Cut& a,const Cut& b) {
        assert(a.ordinal<b.ordinal && b.ordinal-a.ordinal<=32768 && !(a.ordinal%64));
        const u32 mask=upper.flip*2-2;
        phase=u32(a.phase>>upper.depth)&~1u;
        u32 up=a.phase&mask;
        start.clear();
        digits.clear();
        u64 bits=0;
        for (u64 p=a.ordinal;p<b.ordinal;++p) {
            if (!(p%64)) bits=word.chunk(p);
            const u32 key=up|(bits&1);
            bits>>=1;
            start.push_back({key,u32(digits.size())});
            const auto& r=upper.header[key&(upper.flip-1)];
            const u32 flip=bool(key&upper.flip);
            for (u32 i=0;i<r.width;++i)
                digits.push_back(((upper.tape[r.first+i/64]>>(i%64))&1)^flip);
            // At depth zero flip is the input digit, not a phase.
            up=upper.depth ? r.next^(key&upper.flip) : 0;
        }
        assert(up==(b.phase&mask));
        start.push_back({0,u32(digits.size())});
        small.resize(digits.size());
        digits.push_back(0);
    }
};

struct Replay {
    const int h,low;
    const std::string stem;
    Dictionary table;
    Macros upper;
    Counts counts;
    Law small,large;
    HighCuts marks;
    ByteStream driver;
    Batch batch[lanes];
    std::vector<Event> events;

    Replay(int n,int d,const char* dir,u32 limit,int last):h(n),low(d),stem(dir),table(d),
        upper(n-d),counts(n),small(n-1),large(n),marks(n,last,stem) {
        if (limit) {
            small.starts.open(n-1,stem,limit);
            large.starts.open(n,stem,limit);
        }
    }

    Unit unit(u32 key,u32& after) const {
        const auto a=table.get(key);
        // Flipping the penultimate bit complements the word entering
        // the last integration. The two digit sums add to 3*its length.
        const u32 both=a.length+table.get(key^(1u<<(low-1))).length;
        assert(both%3==0);
        after=a.next;
        return {key&~1u,a.length,both/3};
    }

    void lower(u32 active) {
        u32 key[lanes],len=~0u;
        for (u32 j=0;j<active;++j) {
            auto& x=batch[j];
            len=std::min(len,u32(x.small.size()));
            key[j]=x.phase|x.digits[0];
            table.prepare(key[j]);
        }
        for (u32 i=0;i<len;++i) for (u32 j=0;j<active;++j) {
            auto& x=batch[j];
            u32 next;
            x.small[i]=unit(key[j],next);
            key[j]=next|x.digits[i+1];
            table.prepare(key[j]);
        }
        for (u32 j=0;j<active;++j) {
            auto& x=batch[j];
            x.phase=key[j]&~1u;
            for (u32 i=len;i<x.small.size();++i)
                x.small[i]=unit(x.phase|x.digits[i],x.phase);
        }
    }

    void collect(const Batch& x,const Cut& a,const Cut& b) {
        assert(x.phase==(u32(b.phase>>upper.depth)&~1u));
        assert(large.pos==a.position);
        events.clear();
        for (u32 j=0;j+1<x.start.size();++j) {
            auto start=x.start[j];
            const u64 key=(u64(x.small[start.index].phase)<<upper.depth)|start.top;
            u64 length=0,before=0;
            for (u32 k=start.index;k<x.start[j+1].index;++k) {
                length+=x.small[k].length;
                before+=x.small[k].before;
            }
            assert(length<(1ull<<32) && before<=length);
            events.push_back({key,u32(length),u32(before)});
        }
        assert(a.ordinal+events.size()==b.ordinal);
        for (u32 i=0;i<events.size();++i) {
            if (i+48<events.size()) counts.prepare(events[i+48].key,!small.done);
            const auto [key,len,prev]=events[i];
            if (a.ordinal+i==marks.next && large.pos<large.end)
                marks.visit(a.ordinal+i,key,large.pos);
            const u32 prior=counts.read(key);
            if (!small.done)
                small.see(key&(counts.flip-1),prev,prior+counts.read(key^counts.flip),
                          a.ordinal+i,counts,stem);
            large.see(key,len,prior,a.ordinal+i,counts,stem);
            if (!large.done) counts.add(key);
        }
        assert(large.pos==b.position);
    }

    void run(const char* path) {
        std::ifstream f(path);
        std::string header;
        if (!std::getline(f,header) || header!="height,ordinal,position,phase")
            throw std::runtime_error("missing checkpoint header");
        std::vector<Cut> cuts;
        int depth; char l,m,r; Cut c{};
        while (f>>depth>>l>>c.ordinal>>m>>c.position>>r>>c.phase) {
            assert(l==',' && m==',' && r==',' && depth==h && !(c.phase&1));
            assert(c.phase<(u64(2)<<h));
            cuts.push_back(c);
        }
        assert(f.eof() && cuts.size()>1 && !cuts[0].ordinal && !cuts[0].position);
        assert(cuts[0].phase==(u64(2)<<h)-2);
        std::cout<<"N,sites,complete_driver,tail_key,tail,distinct,collision_numerator,max_n,histogram\n";
        const u32 last=u32(cuts.size()-1);
        assert(last+1==cuts.size());
        u64 report=1ull<<29;
        for (u32 base=0;base<last;base+=lanes) {
            const u32 active=std::min(last-base,lanes);
            for (u32 i=0;i<active;++i)
                batch[i].expand(upper,driver,cuts[base+i],cuts[base+i+1]);
            lower(active);
            for (u32 i=0;i<active;++i)
                collect(batch[i],cuts[base+i],cuts[base+i+1]);
            const u64 p=cuts[base+active].ordinal;
            if (p>=report || base+active==last) {
                std::fprintf(stderr,"%lu letters, %lu sites, CPU %.1fs\n",
                             p,large.pos,double(std::clock())/CLOCKS_PER_SEC);
                report+=1ull<<29;
            }
        }
        assert(small.done && large.done);
        marks.finish();
    }
};
}  // namespace

int main(int argc,char** argv) {
    if (argc<5 || argc>7) return 2;
    const int n=std::stoi(argv[1]), low=std::stoi(argv[2]);
    if (n<3 || n>33 || low<2 || low>31 || low>n || n-low>8) return 2;
    const int last=argc==7?std::stoi(argv[6]):0;
    if (last && (last<n || last-n>20)) return 2;
    Replay(n,low,argv[4],argc>=6?std::stoul(argv[5]):0,last).run(argv[3]);
}
