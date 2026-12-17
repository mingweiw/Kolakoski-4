// Extend an interval of cuts [t,S(t)] to [S(t),S^2(t)].
// Unlike extend_cuts.cpp the main dictionary can be shallower than the
// reported height. All intervening levels are streamed in small blocks.
// lift_lanes [--compact] H depth source.csv|source.bin out1.bin [out2.bin ...]
#include "stream.hpp"
#include "two_flips.hpp"
#include "three_flips.hpp"
#include <algorithm>
#include <array>
#include <cinttypes>
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>
#ifdef NDEBUG
#error Assertions required
#endif
namespace {
using namespace kola;
struct Cut { u64 t,x; u32 phase; };
using Cuts=std::vector<Cut>;
double cpu() {return double(std::clock())/CLOCKS_PER_SEC;}
void write(std::ostream& f,u64 x,int bytes) {
    for (int j=0;j<bytes;++j) { f.put(char(x&255)); x>>=8; }
    assert(!x);
}
u64 read(std::istream& f,int n) {
    u64 x=0;
    for (int j=0;j<n;++j) {
        int b=f.get();
        if (b<0) throw std::runtime_error("short cut record");
        x|=u64(b)<<(8*j);
    }
    return x;
}
void save(const char* path,const Cuts& v) {
    std::ofstream f(path,std::ios::binary);
    f.exceptions(std::ios::badbit|std::ios::failbit);
    f<<"KOLLIFT1";
    for (auto e:v) {
        write(f,e.t,8); write(f,e.x,8); write(f,e.phase,4);
    }
    f.close();
}
Cuts load(const char* path,int h) {
    std::ifstream f(path,std::ios::binary);
    std::string s;
    char tag[8];
    if (!f.read(tag,8)) throw std::runtime_error("empty input");
    Cuts v;
    if (std::string(tag,8)=="KOLLIFT1") {
        while (f.peek()!=std::char_traits<char>::eof())
            v.push_back({read(f,8),read(f,8),u32(read(f,4))});
    } else {
        f.seekg(0);
        if (!std::getline(f,s) || s!="height,ordinal,position,phase")
            throw std::runtime_error("bad csv header");
        u64 t,x;
        int depth;
        u32 p;
        char a,b,c;
        while (f>>depth>>a>>t>>b>>x>>c>>p) {
            assert(h==depth && a==',' && b==',' && c==',');
            v.push_back({t,x,p});
        }
        assert(f.eof());
    }
    assert(v.size()>=2 && v.front().t>0);
    for (u64 i=0;i<v.size();++i) {
        const auto a=v[i];
        assert(a.phase%4==2*(1-a.t%2) && a.phase<(2ull<<h));
        if (i) assert(v[i-1].t<a.t && a.t-v[i-1].t<(1u<<24) && v[i-1].x<a.x);
    }
    return v;
}

// W at the source interval. The first lookup level expands from
// one to four input digits through m=H+1-depth integrations.
struct Input {
    ByteStream stream;
    u64 at=0,image=0,bits=0;
    u32 left=0,mask;
    struct Packet { u64 value=0; u32 len=0,out=0; };
    std::array<std::array<Packet,32>,32> cards{};
    explicit Input(u64 start,int m):mask((2u<<m)-2) {
        assert(1<=m && m<=4);
        for (u32 phase=0;phase<=mask;phase+=2) for (int n=1;n<=4;++n)
            for (int word=0;word<(1<<n);++word) {
                auto& p=cards[phase][word+(1<<n)];
                p.len=n;
                p.value=word;
                for (int j=1;j<=m;++j) {
                    u32 c=(phase>>j)&1;
                    p.out|=(c^(p.len%2))<<j;
                    u32 len=0;
                    u64 value=0;
                    for (u32 a=0;a<p.len;++a) {
                        u32 span=1+((p.value>>a)&1);
                        if (c) value|=((1ull<<span)-1)<<len;
                        len+=span;
                        c^=1;
                    }
                    assert(len<=63);
                    p.len=len;p.value=value;
                }
            }
        while (at+64<=start) {
            const u64 v=stream.chunk(at);
            image+=64+__builtin_popcountll(v);
            at+=64;
        }
        bits=stream.chunk(at);
        left=64;
        while (at<start) take(std::min<u64>(4,start-at));
        std::fprintf(stderr,"driver at %" PRIu64 ", image %" PRIu64 ", CPU %.3f\n",at,image,cpu());
    }
    inline u32 take(u32 n) {
        if (left<n) {
            bits|=u64(stream.get(0))<<left;
            left+=8;
        }
        u32 v=bits&((1u<<n)-1);
        left-=n;bits>>=n;at+=n;
        image+=n+__builtin_popcount(v);
        return v;
    }
    u32 expand(Cut a,Cut b,std::vector<u64>& dest) {
        assert(a.t==at);
        u32 phase=a.phase&mask, used=0,total=0;
        u64 block=0;
        dest.clear();
        while (at<b.t) {
            const u32 n=std::min<u64>(4,b.t-at);
            const Packet p=cards[phase][(1u<<n)|take(n)];
            phase=p.out;
            total+=p.len;
            block|=p.value<<used;
            if (used+p.len<64) used+=p.len;
            else {
                dest.push_back(block);
                block=p.value>>(64-used);
                used=used+p.len-64;
            }
        }
        if (used) dest.push_back(block);
        assert(phase==(b.phase&mask));
        return total;
    }
};

template<class Dict> struct Walker {
    static constexpr int lanes=32;
    Dict tab;
    Input in;
    int h,d;
    std::array<std::vector<u64>,lanes> data;
    Walker(int H,int D,u64 start):tab(D),in(start,H-D+1),h(H),d(D){}
    Cut project(Cut a,u64 t) const {
        u32 f=((a.phase>>1)&~1u)|(u32(1-a.x%2)<<h);
        assert(f%4==2*(1-t%2));
        return {t,0,f};
    }
    u32 shrink(u32 phase) const {return (phase>>(h-d))&~1u;}
    void pass(Cuts& old,const char* path) {
        const u64 count=old.size()-1;
        Cuts next(count+1);
        next.front()=old.back();
        assert(in.at==old.front().t && in.image==old.back().t);
        assert(next[0].phase==project(old[0],in.image).phase);
        std::fprintf(stderr,"%s from %" PRIu64 " at %" PRIu64 ", CPU %.3f\n",
                      path,in.image,next.front().x,cpu());
        for (u64 i=0;i<count;i+=lanes) {
            int n=std::min<u64>(lanes,count-i);
            u32 phase[lanes]{},length[lanes]{};
            u64 sum[lanes]{},stock[lanes]{};
            u32 common=n==lanes?~0u:0;
            for (int k=0;k<n;++k) {
                assert(in.image==next[i+k].t);
                phase[k]=shrink(next[i+k].phase);
                length[k]=in.expand(old[i+k],old[i+k+1],data[k]);
                next[i+k+1]=project(old[i+k+1],in.image);
                common=std::min(common,length[k]);
            }
            for (u32 q=0;q<common/64;++q) {
                for (int k=0;k<lanes;++k) stock[k]=data[k][q];
                for (int j=0;j<64;++j) {
                    for (int k=0;k<lanes;++k) tab.prepare(phase[k]|(stock[k]&1));
                    for (int k=0;k<lanes;++k) {
                        Entry p=tab.get(phase[k]|(stock[k]&1));
                        phase[k]=p.next;sum[k]+=p.length;stock[k]>>=1;
                    }
                }
            }
            for (int k=0;k<n;++k) {
                for (u32 q=(common/64)*64;q<length[k];++q) {
                    Entry p=tab.get(phase[k]|((data[k][q/64]>>(q%64))&1));
                    phase[k]=p.next;sum[k]+=p.length;
                }
                auto& x=next[i+k+1];
                assert(phase[k]==shrink(x.phase));
                x.x=next[i+k].x+sum[k];
                assert(x.x>next[i+k].x);
            }
            if (!(i%(lanes*1024)))
                std::fprintf(stderr,"%" PRIu64 "/%" PRIu64 " at %" PRIu64 ", CPU %.3f\n",
                             i,count,in.image,cpu());
        }
        std::fprintf(stderr,"endpoint %" PRIu64 " %" PRIu64 " %u, CPU %.3f\n",
                     next.back().t,next.back().x,next.back().phase,cpu());
        save(path,next);
        old.swap(next);
    }
};
}
int main(int argc,char** argv) {
    const bool compact=argc>1 && std::string(argv[1])=="--compact";
    if (compact) { --argc; ++argv; }
    if (argc<5) return 2;
    const int h=std::stoi(argv[1]),d=std::stoi(argv[2]);
    if (h>31 || h<4 || d>h || d<h-3) return 2;
    Cuts marks=load(argv[3],h);
    if (compact) {
        if (d<10) return 2;
        Walker<TripleDictionary> walker(h,d,marks.front().t);
        for (int j=4;j<argc;++j) walker.pass(marks,argv[j]);
    } else {
        Walker<Dictionary> walker(h,d,marks.front().t);
        for (int j=4;j<argc;++j) walker.pass(marks,argv[j]);
    }
}
