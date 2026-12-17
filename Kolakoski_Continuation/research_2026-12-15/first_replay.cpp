// ./first_replay H hits.csv cuts.csv [dyadic.csv|- [repeat.csv]]
//
// Confirm each first arrival without the staged lookahead or the
// transposed table of first_after.cpp. Generate a second driver using
// blocks of 48 digits and recursively expanded groups of six runs.
#include "two_flips.hpp"
#include "coverage.hpp"
#include "dyadic.hpp"
#include "lag_lifts.hpp"

#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <string>
#include <tuple>
#ifdef NDEBUG
#error Keep assertions for the replay.
#endif

namespace {
using namespace kola;

struct Independent {
    struct Pack {
        u64 bits=0;
        int size=0;
        void add(u32 x) { bits|=u64(x)<<size++; }
        void push(Pack v) {
            assert(size+v.size<=64);
            bits|=v.bits<<size;
            size+=v.size;
        }
    };
    std::array<Pack,64> runs{};
    std::array<Pack,128> word{};
    Pack next;
    Independent() {
        std::vector<u32> a{2,2};
        for (u32 i=1;i<48;++i) a.insert(a.end(),a[i],2-i%2);
        Pack initial;
        for (size_t i=0;i<a.size();++i) (i<48?next:initial).add(a[i]-1);
        assert(initial.size>=6 && initial.size<=48);
        word.fill(initial);
        for (u32 i=0;i<64;++i) for (int j=0;j<6;++j) {
            runs[i].add(1-j%2);
            if ((i>>j)&1) runs[i].add(1-j%2);
        }
    }
    u32 six(u32 i) {
        assert(i<word.size());
        auto& v=word[i];
        if (v.size<6) v.push(runs[six(i+1)]);
        const u32 out=v.bits&63;
        v.bits>>=6;
        v.size-=6;
        return out;
    }
    u32 read() {
        if (!next.size) {
            for (int j=0;j<48;j+=6) next.bits|=u64(six(0))<<j;
            next.size=48;
        }
        const u32 b=next.bits&1;
        next.bits>>=1;
        --next.size;
        return b;
    }
};

struct Cut { u64 ordinal,position; u32 phase; };
struct Hit { u32 key; u64 ordinal,position; u32 width; };
struct Segment {
    Cut start{},end{};
    std::array<std::uint8_t,32769> letters{};
    std::vector<u32> keys;
    std::vector<Hit> candidates;
};

template<class F>
void input(const char* file,const char* header,F accept) {
    std::ifstream f(file);
    std::string s;
    if (!std::getline(f,s) || s!=header) throw std::runtime_error("invalid replay input");
    u32 a,d;
    u64 b,c;
    char x,y,z;
    while (f>>a>>x>>b>>y>>c>>z>>d) {
        assert(x==',' && y==',' && z==',');
        accept(a,b,c,d);
    }
    assert(f.eof());
}

struct Verify {
    static constexpr int lanes=24;
    Dictionary t;
    Dyadic score;
    Independent driver;
    std::vector<Hit> events;
    LargeTable<u64> flag;
    std::array<Segment,lanes> parts{};
    u64 used=0,blocks=0;
    u32 initial_key=0;
    Hit first_repeat{};
    const char* repeat;
    std::ofstream returns, suffix, frontier;
    u32 second_phase=0, third_key=0, past=0;
    // Each watched key keeps one flag for the appearance computation,
    // one for the first return after the short initial list, and one
    // for the small set of keys with a full visit log.
    struct Watch { bool official, arrived, keep; };
    std::map<u32,Watch> watched;
    std::ofstream nearby;
    LagLifts lag;
    u64 limit=0;

    void visit(const Hit& a) {
        // The final marker follows score.finish(), which shortens t.
        nearby<<score.height<<','<<a.key<<','<<a.ordinal<<','<<a.position<<','<<a.width<<'\n';
    }

    Verify(int h,const char* path,const char* sample,const char* record):
        t(h),score(t,sample),flag((u64(2)<<h)/64,0),repeat(record) {
        input(path,"key,ordinal,position,width",[&](u32 k,u64 p,u64 x,u32 l) {
            assert(k<(u64(2)<<h) && !wanted(k));
            if (!events.empty()) assert(events.back().ordinal<p && events.back().position<x);
            events.push_back({k,p,x,l});
            toggle(k);
        });
        assert(!events.empty());
        if (repeat) {
            if (h>=13) {
                lag.enable(h,std::string(repeat)+".lag");
                for (auto& seg:parts) seg.keys.resize(32768+LagLifts::gap);
            }
            // The all-2 entering list with seed 2 recovers the prefix.
            // The keys at ordinals 1 and 2 cannot match it: the first
            // starts with color 1, the second has seed 1.
            initial_key=phases(h)|1u;
            returns.exceptions(std::ios::failbit|std::ios::badbit);
            returns.open(std::string(repeat)+".prefix");
            returns<<"height,ordinal,position,width,agreement\n";
            // The second tile starts at S^h(1). It recognizes long
            // prefixes of W[1:] as well as many other early factors.
            second_phase=t.get(initial_key).next;
            assert(!(second_phase&3));
            suffix.exceptions(std::ios::failbit|std::ios::badbit);
            suffix.open(std::string(repeat)+".suffix");
            suffix<<"height,ordinal,position,width,seed,left,outer,agreement\n";
            // At position 2 the seed is 1. The preceding digit at a
            // match distinguishes the two possible left extensions.
            third_key=t.get(second_phase|1u).next;
            assert((third_key&3)==2);
            frontier.exceptions(std::ios::failbit|std::ios::badbit);
            frontier.open(std::string(repeat)+".frontier");
            frontier<<"height,ordinal,position,width,left\n";
            nearby.exceptions(std::ios::failbit|std::ios::badbit);
            nearby.open(std::string(repeat)+".nearby");
            nearby<<"height,key,ordinal,position,width\n";
            Independent input;
            limit=std::min<u64>(1024,events.back().ordinal+1);
            u64 pos=0;
            u32 phase=phases(h);
            for (u64 i=0;i<limit;++i) {
                const u32 k=phase|input.read();
                const auto entry=t.get(k);
                visit({k,i,pos,entry.length});
                for (const u32 key:{phase,phase+1}) if (!watched.count(key)) {
                    const bool keep=key==initial_key || key==third_key || phase==second_phase;
                    const bool original=wanted(key);
                    watched.emplace(key,Watch{original,false,keep});
                    if (!original) toggle(key);
                }
                pos+=entry.length;
                phase=entry.next;
            }
        }
    }
    bool wanted(u32 k) const { return (flag[k>>6]>>(k&63))&1; }
    void toggle(u32 k) { flag[k>>6]^=u64(1)<<(k&63); }

    template<bool Count,bool Partial>
    void segments(int n) {
        const Independent saved=driver;
        u64 pos[lanes];
        u32 key[lanes];
        u32 common=32768;
        for (int j=0;j<n;++j) {
            auto& seg=parts[j];
            const auto width=seg.end.ordinal-seg.start.ordinal;
            assert(width>0 && width<=32768);
            common=std::min(common,u32(width));
            for (u32 i=0;i<width;++i) seg.letters[i]=driver.read();
            pos[j]=seg.start.position;
            key[j]=seg.start.phase|seg.letters[0];
            seg.candidates.clear();
        }
        // These walks process different parts of the prefix. All
        // potential hits are retained until chronological replay.
        for (u32 i=0;i<common;++i) {
            for (int j=0;j<n;++j) {
                const u32 k=key[j];
                const auto e=t.get(k);
                const auto next=e.next|parts[j].letters[i+1];
                if (lag.height) parts[j].keys[i+LagLifts::gap]=k;
                t.prepare(next);
                __builtin_prefetch(&flag[next>>6],0,1);
                if constexpr (Count) {
                    __builtin_prefetch(&score.counts[next],1,1);
                    if constexpr (Partial) {
                        const auto p=parts[j].start.ordinal+i;
                        if (p<score.stop) score.increment(k);
                        if (p+1==score.stop) score.end_phase=e.next;
                    } else score.increment(k);
                }
                if (wanted(k))
                    parts[j].candidates.push_back({k,parts[j].start.ordinal+i,pos[j],e.length});
                key[j]=next;
                pos[j]+=e.length;
            }
        }
        for (int j=0;j<n;++j) {
            auto& seg=parts[j];
            for (u32 i=common;i<seg.end.ordinal-seg.start.ordinal;++i) {
                const auto k=key[j];
                const auto e=t.get(k);
                if (lag.height) seg.keys[i+LagLifts::gap]=k;
                if constexpr (Count) {
                    if (seg.start.ordinal+i<score.stop) score.increment(k);
                    if (seg.start.ordinal+i+1==score.stop) score.end_phase=e.next;
                }
                if (wanted(k)) seg.candidates.push_back({k,seg.start.ordinal+i,pos[j],e.length});
                key[j]=e.next|seg.letters[i+1];
                pos[j]+=e.length;
            }
            assert((key[j]&~1u)==seg.end.phase && pos[j]==seg.end.position);
            if (lag.height) lag.consume(seg);
            for (const auto& a:seg.candidates) if (a.ordinal>=3 && wanted(a.key)) {
                const auto hit=watched.find(a.key);
                const bool guarded=hit!=watched.end();
                if (guarded && a.ordinal>=limit && !hit->second.arrived) {
                    visit(a);
                    hit->second.arrived=true;
                    if (!hit->second.keep) toggle(a.key);
                }
                if (repeat && a.key==initial_key) {
                    // Measure agreement at the DRIVER index. After h
                    // integrations this adds exactly h prefix heights.
                    // Keep the bit on to inspect every later return.
                    Independent start, copy=saved;
                    for (u64 p=parts[0].start.ordinal;p<a.ordinal;++p) copy.read();
                    u64 common_prefix=0;
                    while (start.read()==copy.read()) ++common_prefix;
                    assert(common_prefix>0);
                    returns<<t.depth<<','<<a.ordinal<<','<<a.position<<','
                           <<a.width<<','<<common_prefix<<'\n';
                    if (!first_repeat.ordinal) first_repeat=a;
                } else if (repeat && (a.key&~1u)==second_phase) {
                    Independent start, copy=saved;
                    start.read();
                    u32 prev=past;
                    for (u64 p=parts[0].start.ordinal;p<a.ordinal;++p)
                        prev=(prev<<1)|copy.read();
                    u64 common_prefix=0;
                    while (start.read()==copy.read()) ++common_prefix;
                    const auto i=a.key&1;
                    assert((common_prefix>0)==bool(i));
                    suffix<<t.depth<<','<<a.ordinal<<','<<a.position<<','<<a.width<<','
                          <<(1+i)<<','<<1+(prev&1)<<','<<1+((prev>>1)&1)<<','
                          <<common_prefix<<'\n';
                } else if (repeat && a.key==third_key) {
                    const auto offset=a.ordinal-seg.start.ordinal;
                    const u32 prev=offset ? seg.letters[offset-1]
                        : j ? parts[j-1].letters[seg.start.ordinal-parts[j-1].start.ordinal-1]
                            : past&1;
                    frontier<<t.depth<<','<<a.ordinal<<','<<a.position<<','<<a.width
                            <<','<<1+prev<<'\n';
                }
                if (guarded) {
                    if (!hit->second.official) continue;
                    hit->second.official=false;
                }
                assert(used<events.size());
                const auto& b=events[used++];
                assert(a.key==b.key && a.ordinal==b.ordinal &&
                       a.position==b.position && a.width==b.width);
                if (!guarded) toggle(a.key);
            }
        }
        if (repeat) {
            for (int j=0;j<n;++j) {
                const auto& s=parts[j];
                const u32 size=s.end.ordinal-s.start.ordinal;
                for (u32 i=size>2?size-2:0;i<size;++i) past=(past<<1)|s.letters[i];
            }
        }
        const auto x=parts[n-1].end.ordinal;
        if ((x>>32)>blocks) {
            blocks=x>>32;
            std::fprintf(stderr,"%lu letters verified, %lu first hits, CPU %.1fs\n",
                         x,used,double(std::clock())/CLOCKS_PER_SEC);
        }
    }

    void process(int n) {
        const Cut last=parts[n-1].end;
        if (parts[0].start.ordinal>=score.stop) segments<false,false>(n);
        else if (last.ordinal<=score.stop) segments<true,false>(n);
        else segments<true,true>(n);
        if (last.ordinal==score.stop) score.end_phase=last.phase;
    }

    void replay(int h,const char* path) {
        bool initial=true;
        Cut last{};
        int n=0;
        input(path,"height,ordinal,position,phase",[&](u32 z,u64 p,u64 x,u32 phi) {
            assert(z==u32(h) && (phi&phases(h))==phi);
            Cut c{p,x,phi};
            if (initial) {
                assert(!p && !x && phi==phases(h));
                initial=false;
            } else {
                assert(last.ordinal<p && last.position<x);
                parts[n].start=last;
                parts[n].end=c;
                if (++n==lanes) { process(n); n=0; }
            }
            last=c;
        });
        if (n) process(n);
        assert(used==events.size() && last.ordinal==events.back().ordinal+1);
        assert(last.position==events.back().position+events.back().width);
        assert(last.ordinal>=score.stop);
        lag.finish(last.ordinal);
        score.finish();
        if (repeat) {
            const auto& r=first_repeat;
            returns<<h<<','<<last.ordinal<<','<<last.position<<",0,0\n";
            returns.close();
            suffix<<h<<','<<last.ordinal<<','<<last.position<<",0,0,0,0,0\n";
            suffix.close();
            frontier<<h<<','<<last.ordinal<<','<<last.position<<",0,0\n";
            frontier.close();
            visit({0,last.ordinal,last.position,0});
            nearby.close();
            std::ofstream f(repeat);
            f.exceptions(std::ios::failbit|std::ios::badbit);
            f<<"height,ordinal,position,width,scanned\n";
            f<<h<<','<<r.ordinal<<','<<r.position<<','<<r.width<<','<<last.ordinal<<'\n';
            f.close();
        }
        std::printf("Verified first hits of %lu keys through %lu driver letters (%lu sites)\n",
                    used,last.ordinal,last.position);
    }
};

} // namespace

int main(int argc,char** argv) {
    if (argc<4 || argc>6) return 2;
    const int h=std::stoi(argv[1]);
    if (h<5 || h>31) return 2;
    const char* dyadic=argc>=5 && std::string(argv[4])!="-" ? argv[4] : nullptr;
    Verify(h,argv[2],dyadic,argc==6?argv[5]:nullptr).replay(h,argv[3]);
}
