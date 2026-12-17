// Locate specified cut keys in W, including the spans of pairs of initial
// blocks. The small scan stops at each first interior occurrence.
// The large scan checks every driver to its cutoff, retaining hits through
// 31 levels and the parity of the 32nd color.
#include "two_flips.hpp"
#include "stream.hpp"

#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#ifdef NDEBUG
#error Keep assertions
#endif

namespace {
using namespace kola;
struct Target {
    int id, height, seed;
    u64 phase;
    bool done=false;
    bool fits(u32 a) const { return !seed || a+1==u32(seed); }
};

std::vector<Target> read_targets(const char* file,bool early,int bound) {
    std::ifstream f(file);
    std::string s;
    if (!std::getline(f,s) || s.find("h,height,phase,seed,")!=0)
        throw std::runtime_error("bad target header");
    std::vector<Target> v;
    for (int id=1;std::getline(f,s);++id) {
        std::replace(s.begin(),s.end(),',',' ');
        std::istringstream input(s);
        int h,H,b;
        u64 p;
        if (!(input>>h>>H>>p>>b) || h<1 || H<1 || H>62 || p>=(2ull<<H) ||
            (p&1) || b<0 || b>2) throw std::runtime_error("invalid target");
        if ((H<=bound)==early) v.push_back({id,H,b,p});
    }
    // Positive returns of the all-2 key are already known independently.
    if (!early) v.push_back({0,31,2,(2ull<<31)-2});
    if (v.empty()) throw std::runtime_error("no selected targets");
    return v;
}

using Hit=std::tuple<u64,int,u64,u32,u32>;
void print(Hit hit) {
    auto [p,id,z,a,phase]=hit;
    std::cout<<id<<','<<p<<','<<z<<','<<a+1<<','<<phase<<'\n';
}

// Store the length and the outgoing phase below a chosen height.
struct Decode {
    Dictionary table;
    int d;
    explicit Decode(int H):table(H),d(H) {}
    Entry step(int h,u32 k) const {
        if (h==d) return table.get(k);
        u32 child=k>>1;
        auto z=step(h-1,child);
        if (k&1) {
            auto b=step(h-1,z.next|(child&1));
            z.length+=b.length;
            z.next=b.next;
        }
        z.next=(z.next<<1)|((~k)&2);
        return z;
    }
};

void early(std::vector<Target> todo,int d,u64 limit) {
    const int h=std::max_element(todo.begin(),todo.end(),[](Target a,Target b) {
        return a.height<b.height;
    })->height;
    assert(h<=26 && d>=1);
    const auto low=[](int m){return u32((2ull<<m)-2);};
    Decode dec(std::min(d,h));
    u32 phase=low(h);
    u64 x=0;
    ByteStream w;
    u64 bits=0;
    std::size_t left=todo.size();
    for (u64 p=0;p<limit;++p) {
        if (!(p%64)) bits=w.chunk(p);
        const u32 a=bits&1;
        bits>>=1;
        auto item=dec.step(h,phase|a);
        for (auto& t:todo) if (!t.done && t.fits(a) && (phase&low(t.height))==t.phase) {
            print({p,t.id,x,a,phase});
            if (p>=3) { t.done=true; --left; }
        }
        if (!left) {
            std::fprintf(stderr,"interior copies found through %lu at level %d\n",p,h);
            return;
        }
        if (p && (p&(p-1))==0) {
            todo.erase(std::remove_if(todo.begin(),todo.end(),
                       [](Target t){return t.done;}),todo.end());
            std::fprintf(stderr,"%lu drivers, %lu to find, CPU %.3f\n",p,left,
                         double(std::clock())/CLOCKS_PER_SEC);
        }
        x+=item.length;
        phase=item.next;
    }
    throw std::runtime_error("insufficient early range");
}

u64 little(std::istream& in,int bytes) {
    u64 v=0;
    for (int j=0;j<bytes;++j) {
        int b=in.get();
        if (b<0) throw std::runtime_error("short index");
        v|=u64(b)<<(8*j);
    }
    return v;
}
struct Cut { u64 pos; u32 phase; };
struct Index {
    std::vector<Cut> data;
    u64 cap,step;
    explicit Index(const char* path) {
        std::ifstream input(path,std::ios::binary);
        char header[8];
        if (!input.read(header,8) || std::string(header,8)!="KOLWIDX1" ||
            little(input,4)!=31) throw std::runtime_error("expected height 31 index");
        step=little(input,4);
        cap=little(input,8);
        assert(step && step<=1u<<20 && step%64==0 && cap && cap<(1ull<<40));
        for (u64 p=0;;p=std::min(p+step,cap)) {
            u64 z=little(input,8);
            u32 x=little(input,4);
            assert(((x&3)==2*(1-p%2)) && (p?z>data.back().pos:!z && x==~1u));
            data.push_back({z,x});
            if (p==cap) break;
        }
    }
};

// At a four-letter boundary bit 1 is set. The last two bits act by
// independent flips. Reserve four high bits to flag potential hits,
// one bit for each of the four choices of the suppressed bits.
struct Filter {
    int d;
    u32 small,full,flip;
    Decode dec;
    std::array<LargeTable<u32>,16> tab;
    std::array<const u32*,16> ptr{};
    std::vector<Target> targets;
    // In first-hit mode discard completed requests. Since filters can
    // overlap, clear all affected bits and restore the ones still needed.
    struct Flag { u32 *cell,mask; size_t k; };
    std::vector<Flag> flags_list;
    std::array<bool,65536> candidate{};
    bool first;
    size_t todo=0;
    Filter(int D,std::vector<Target> v,bool once):
          d(D),small((1u<<(d-3))-1),full((1u<<(d-1))-1),flip(full^small),
          dec(d),targets(std::move(v)),first(once) {
        if(first) {
            assert(d>=16);
            for(auto& x: targets) {
                assert(x.height<=31);
                if(x.id==0) {x.done=true;continue;}
                ++todo;
                candidate[x.phase&65535]=true;
            }
        }
        assert(5<=d && d<=28);
        for (int b=0;b<16;++b) {
            if ((b&7)==0 || (b&7)==7 || (b>>1)==0 || (b>>1)==7) continue;
            auto& table=tab[b];
            table.resize(small+1);
            for (u32 x=0;x<=small;++x) {
                u32 phase=(x<<2)|2;
                for (int j=0;j<4;++j)
                    phase=dec.table.get(phase|((b>>j)&1)).next;
                assert((phase&3)==2 && !(phase>>(d+1)));
                table[x]=phase>>2;
            }
            u32 mask=(2u<<d)-2;
            for (size_t k0=0;k0<targets.size();k0++) for (int j=0;j<4;++j) {
                const auto& t=targets[k0];
                if(t.done) continue;
                assert(t.height>=d);
                if (!t.fits((b>>j)&1)) continue;
                // Inverse transport complements, reads the reversed
                // prefix, and complements a second time.
                u32 phase=mask^(t.phase&mask);
                for (int k=j-1;k>=0;--k)
                    phase=dec.table.get(phase|((b>>k)&1)).next;
                phase^=mask;
                if ((phase&3)!=2) continue;
                const u32 x=phase>>2;
                const u32 bit=1u<<(28+(x>>(d-3)));
                table[x&small]|=bit;
                if(first)flags_list.push_back({&table[x&small],bit,k0});
            }
            ptr[b]=table.data();
        }
        std::fprintf(stderr,"four-letter table at depth %d, CPU %.3f\n",d,
                     double(std::clock())/CLOCKS_PER_SEC);
    }

    // A flagged interval is replayed from its checkpoint through all
    // 31 levels. Check both its final coordinates against the next cut.
    static constexpr int lanes=32;
    using Byte=unsigned char;
    std::vector<Hit> found;
    u64 replays=0;
    void replay(const Byte* w,int lane,const Index& idx,u64 ix,u64 until) {
        auto e=idx.data[ix];
        ++replays;
        u64 base=ix*idx.step;
        for (u64 j=0;j<until;++j) {
            u32 a=(w[(j/4)*lanes+lane]>>(j%4))&1;
            if(!first || candidate[e.phase&65535]) for (auto& t:targets) {
                if(t.done) continue;
                u32 mask=u32((2ull<<std::min(31,t.height))-2);
                if ((e.phase&mask)==(t.phase&mask) && t.fits(a)) {
                    found.emplace_back(base+j,t.id,e.pos,a,e.phase);
                    if(first && base+j>=3) {
                        t.done=true;
                        --todo;
                    }
                }
            }
            auto z=dec.step(31,e.phase|a);
            e.pos+=z.length;
            e.phase=z.next;
        }
        if (until==idx.step || base+until==idx.cap) {
            assert(e.pos==idx.data[ix+1].pos && e.phase==idx.data[ix+1].phase);
        }
    }
    void run(const Index& idx,u64 limit) {
        ByteStream s;
        std::vector<Byte> buf(lanes*(idx.step/4));
        assert(limit<=idx.cap && limit>0);
        for (u64 ix=0;ix*idx.step<limit;ix+=lanes) {
            int count=std::min<u64>(lanes,1+(limit-1-ix*idx.step)/idx.step);
            u32 ph[lanes]{},flags[lanes]{};
            int full_lanes=count;
            for (int i=0;i<count;++i) {
                const u64 lo=(ix+i)*idx.step;
                const u64 length=std::min(idx.step,limit-lo);
                if (length!=idx.step) --full_lanes;
                ph[i]=(idx.data[ix+i].phase>>2)&full;
                for (u64 k=0;k<length;k+=64) {
                    u64 bits=s.chunk(lo+k);
                    for (int j=0;j<16;++j) {
                        buf[(k/4+j)*lanes+i]=bits&15;
                        bits>>=4;
                    }
                }
            }
            const Byte* a=buf.data();
            for (u64 k=0;k<idx.step/4;++k,a+=lanes) {
                for (int i=0;i<full_lanes;++i) {
                    u32 x=ph[i];
                    u32 r=ptr[a[i]][x&small];
                    ph[i]=(r&full)^(x&flip);
                    flags[i]|=(r>>28)>>(x>>(d-3))&1;
                }
            }
            for (int i=0;i<count;++i) {
                if (i<full_lanes) assert(ph[i]==((idx.data[ix+i+1].phase>>2)&full));
                if (i>=full_lanes || flags[i])
                    replay(buf.data(),i,idx,ix+i,std::min(idx.step,limit-(ix+i)*idx.step));
            }
            std::sort(found.begin(),found.end());
            for (auto& hit:found) print(hit);
            if (!found.empty()) std::cout.flush();
            if(first && !found.empty()) {
                if(!todo) {
                    std::fprintf(stderr,"All requests resolved by %lu, %lu replays, CPU %.3f\n",
                                  std::min(limit,(ix+count)*idx.step),replays,double(std::clock())/CLOCKS_PER_SEC);
                    return;
                }
                for(auto a:flags_list)*a.cell&=~a.mask;
                for(auto a:flags_list)if(!targets[a.k].done)*a.cell|=a.mask;
            }
            found.clear();
            if ((ix/lanes+1)%256==0 || (ix+count)*idx.step>=limit)
                std::fprintf(stderr,"%lu drivers, %lu replays, CPU %.3f\n",
                             std::min(limit,(ix+count)*idx.step),replays,
                             double(std::clock())/CLOCKS_PER_SEC);
        }
        if(first && todo)throw std::runtime_error("not all the requested keys were found");
    }
};
} // namespace

int main(int argc,char** argv) {
    const bool once=argc==7 && std::string(argv[6])=="first";
    if ((argc!=6 && !once) || (once && std::string(argv[1])=="early")) {
        std::fprintf(stderr,"span_scan early|INDEX targets.csv depth cutoff split [first]\n");
        return 2;
    }
    bool small=std::string(argv[1])=="early";
    int d=std::stoi(argv[3]);
    u64 n=std::stoull(argv[4]);
    int split=std::stoi(argv[5]);
    if (d<5 || d>28 || split<1 || split>26 || (!small && d>split+1)) return 2;
    if (once && d<16) return 2;
    std::cout<<"target,ordinal,image,digit,phase\n";
    auto v=read_targets(argv[2],small,split);
    if (small) early(v,d,n);
    else {
        Index idx(argv[1]);
        Filter(d,v,once).run(idx,n?n:idx.cap);
    }
}
