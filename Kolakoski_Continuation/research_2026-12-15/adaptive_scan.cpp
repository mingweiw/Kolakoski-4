// Exact joint law of the longest isolating window test at three heights
// and the last passing global height for caps 1,2,3,4. See adaptive_scan.md.
// ./adaptive_scan N W [chunk] > counts.csv
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <memory>
#include <string>
using namespace kola;
using i64 = std::int64_t;
using Thin = std::uint16_t;

// ceil(2*3^k * (4000/4547)^k), checked in verify_adaptive.py.
static constexpr i64 small[] = {
   2,6,14,37,98,257,676,1784,4707,12421,32779,86507,228300,
   602507,1590077,4196376,11074667
};

struct Cursor {
    ByteStream word;
    u64 ordinal = 0, digits = word.chunk(0);
    u32 phase;
    bool extra;
    i64 start = 0;
    Cursor(int h, bool K): phase((2u<<h)-2), extra(K) {}
    u32 pop(const Table& t) {
        if (extra) {
            extra = false;
            ++start;
            return 0;
        }
        const u32 key = phase | (digits&1);
        const auto a = t.lookup(key);
        phase = a.next;
        start += a.length;
        digits >>= 1;
        if (!(++ordinal & 63u)) digits=word.chunk(ordinal);
        return key;
    }
};

// Run ends are exclusive absolute coordinates. Empty pieces are ignored.
struct Run { i64 end; u32 code; };
using Runs = std::vector<Run>;

static inline void add(Runs& a, i64 end, u32 code) {
    if (!a.empty() && a.back().code == code) a.back().end=end;
    else a.push_back({end,code});
}

// For each 3-bit field of the global code take the new height on a pass.
// For each local height set its two new, previously unused bits.
static void combine(Runs& a,const Runs& b, Runs& tmp, bool global) {
    if (a.empty()) {a=b;return;}
    assert(a.back().end==b.back().end);
    tmp.clear();
    size_t i=0,j=0;
    while (i<a.size()) {
        const i64 end=std::min(a[i].end,b[j].end);
        u32 w=b[j].code;
        if (global) {
            // The new passing fields are a suffix, each equal to the
            // same positive height index. Use its lowest set field.
            const u32 keep = w ? (1u << (3*(__builtin_ctz(w)/3)))-1u : ~0u;
            w |= a[i].code & keep;
        } else w |= a[i].code;
        add(tmp,end,w);
        i+=a[i].end==end;
        j+=b[j].end==end;
    }
    a.swap(tmp);
}

struct Global {
    const Table tab;
    Cursor stream;
    std::vector<Thin> count;
    u32 terminal=~0u, trail=0;
    const i64 unit;
    const u32 ix;
    u32 current=0;
    i64 begin=0;

    Global(int h,int low,int N,bool K):tab(h),stream(h,K),count(2u<<h),
        unit(i64(size_at(N-h)/2)),ix(h-low+1) {
        assert(1<=ix && ix<=7);
        const i64 n=size_at(N);
        Cursor c(h,K);
        while (c.start<n) {
            const i64 p=c.start;
            const auto key=c.pop(tab);
            if (c.start<=n) {
                ++count[key];
                assert(count[key]!=0);
            } else {
                terminal=key;
                trail=u32(n-p);
            }
        }
    }

    u32 code(u32 m) const {
        const u32 j=std::min<u32>(4,(m-1)/unit);
        return (ix*01111u) & (0xfffu << (3*j));
    }

    void emit(i64 lo, i64 hi, Runs& out) {
        out.clear();
        while(lo<hi) {
            if(lo==stream.start) {
                begin=lo;
                current=stream.pop(tab);
            }
            const i64 stop=std::min(hi,stream.start);
            const u32 m=count[current];
            if(current==terminal && lo<begin+trail) {
                const i64 edge=std::min(stop,begin+trail);
                add(out,edge,code(m+1));
                lo=edge;
            }
            if(lo<stop) {
                assert(m);
                add(out,stop,code(m));
                lo=stop;
            }
        }
    }
};

struct Local {
    struct Item {i64 p, before, after; u32 length;};
    struct Mark {i64 p; u32 slot;};
    Table tab;
    Cursor stream;
    const i64 n, step, width, reduced;
    const u32 shift;
    std::vector<Mark> seen;
    std::vector<Item> pieces[2];
    int side=0;
    Runs carry;

    Local(int h,int low,int N,bool K,i64 batch):tab(h),stream(h,K),
         n(size_at(N)),step(batch),width(size_at(h)),reduced(small[h]),
         shift(12+2*(h-low)),seen(2u<<h,Mark{-width-1,0}) {
        assert(step>=width && width>=reduced);
        read(0,0);
        read(1,step);
    }

    void read(int which,i64 lo) {
        auto& a=pieces[which];
        auto& b=pieces[which^1];
        a.clear();
        const i64 stop=std::min(n,lo+step);
        while(stream.start<stop) {
            const i64 p=stream.start;
            const u32 z=stream.pop(tab);
            const Mark old=seen[z];
            if(p-old.p<=width) {
                // The previous start is in this batch or its predecessor.
                auto& v=(old.p>=lo ? a:b)[old.slot];
                assert(v.p==old.p);
                v.after=p;
            }
            seen[z]={p,u32(a.size())};
            a.push_back({p,old.p,n+width+1,u32(std::min(n,stream.start)-p)});
        }
    }

    void emit(i64 lo,i64 hi,Runs& out) {
        out.clear();
        i64 done=lo;
        for(const auto& r:carry) {
            done=r.end;
            assert(done<=hi);
            add(out,done,r.code);
        }
        carry.clear();
        for(const auto& v: pieces[side]) {
            assert(v.p==done);
            const i64 last=v.p+v.length;
            if(v.p>=width && last<=n-width) {
                const i64 gap=v.after-v.before-1;
                const u32 s=(u32(gap>=width)+u32(gap>=reduced))<<shift;
                done=std::min(last,hi);
                add(out,done,s);
                if(last>hi) carry.push_back({last,s});
                continue;
            }
            // For offset t the bounding occurrences are
            // max(before+t,-1) and min(after+t,n).
            auto bounds=[&](i64 len) {
                if(v.after-v.before<=len)
                    return std::pair<i64,i64>{0,0};
                return std::pair<i64,i64>{std::max<i64>(0,len-v.after),
                       std::min<i64>(v.length,n-len-v.before)};
            };
            const auto full=bounds(width), weak=bounds(reduced);
            i64 u=0;
            while(u<v.length) {
                i64 t=v.length;
                for(i64 a:{full.first,full.second,weak.first,weak.second})
                    if(a>u && a<t)t=a;
                u32 s=(u32(full.first<=u && u<full.second)+
                       u32(weak.first<=u && u<weak.second))<<shift;
                const i64 end=v.p+t;
                if(end>hi) {
                    carry.push_back({end,s});
                }
                if(done<hi) {
                    done=std::min(end,hi);
                    add(out,done,s);
                }
                u=t;
            }
        }
        assert(done==hi && !out.empty() && out.back().end==hi);
        read(side,lo+2*step);
        side^=1;
    }
};

int main(int argc,char** argv) {
    if(argc<3 || argc>4) return 2;
    int N=std::stoi(argv[1]);
    assert(6<=N && N<=29);
    const bool K=std::string(argv[2])=="K";
    assert(K || std::string(argv[2])=="W");
    const int top=N/2, bottom=top-2, low=2*bottom;
    const i64 n=size_at(N), step=argc==4?std::stoll(argv[3]):
        std::max<i64>(1<<22,size_at(top));
    assert(step>=i64(size_at(top)) && step<=i64(1)<<45);
    std::vector<std::unique_ptr<Global>> global;
    std::vector<std::unique_ptr<Local>> local;
    for(int h=low;h<=N;h++)global.emplace_back(new Global(h,low,N,K));
    for(int h=bottom;h<=top;h++)local.emplace_back(new Local(h,bottom,N,K,step));
    Runs a,b,tmp;
    std::vector<u64> hist(1<<18);
    for(i64 lo=0;lo<n;lo+=step) {
        const i64 hi=std::min(n,lo+step);
        a.clear();
        for(auto& g:global) {
            g->emit(lo,hi,b);
            combine(a,b,tmp,true);
        }
        for(auto& c:local) {
            c->emit(lo,hi,b);
            combine(a,b,tmp,false);
        }
        i64 prev=lo;
        for(const auto& v:a) {
            assert(v.end>prev && v.end<=hi && v.code<hist.size());
            hist[v.code]+=v.end-prev;
            prev=v.end;
        }
        if((lo/step)%32768==32767)
            std::fprintf(stderr,"%c %d through %ld/%ld, CPU %.3f\n",argv[2][0],N,hi,n,double(clock())/CLOCKS_PER_SEC);
    }
    u64 total=0;
    for(u32 i=0;i<hist.size();i++)if(hist[i]) {
        total+=hist[i];
        std::printf("%c,%d,%u,%u,%u,%u,%u,%u,%u,%lu\n",argv[2][0],N,
            i&7,(i>>3)&7,(i>>6)&7,(i>>9)&7,
            (i>>12)&3,(i>>14)&3,(i>>16)&3,hist[i]);
    }
    assert(total==u64(n));
    std::fprintf(stderr,"%c %d complete, CPU %.3f\n",argv[2][0],N,double(clock())/CLOCKS_PER_SEC);
}
