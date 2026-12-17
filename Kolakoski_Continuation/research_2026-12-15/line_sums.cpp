// Exact moments on short dyadic ranges of the prefix path of W.
// line_sums DEPTH LOG2_END LOG2_BINS [data/word_index.bin]
// Optional lane hints are checked by recomputing through every driver site.
#include "stream.hpp"
#include "table_memory.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
using I=std::int64_t;
using Z=__int128_t;
constexpr unsigned LANES=16, BLOCK=16;
constexpr Z BASE=Z(1000000000000000000LL)*1000000000000000000LL;

std::string print(Z x) {
    if (x<0) return "-"+print(-x);
    std::string s;
    do {s+=char('0'+x%10); x/=10;} while (x);
    std::reverse(s.begin(),s.end());
    return s;
}

// For local prefix excess d(j), 1 <= j <= length, the last four
// fields sum d(j), d(j)^2, j d(j), j d(j)^2 respectively.
struct Word {
    I length=0, delta=0, sum=0, sq=0, pos=0, pos2=0;
    void add(const Word& x) {
        const I l=x.length, t=l*(l+1)/2, d=delta;
        const I a=x.sum+d*l, b=x.sq+2*d*x.sum+d*d*l;
        pos+=x.pos+d*t+length*a;
        pos2+=x.pos2+2*d*x.pos+d*d*t+length*b;
        sum+=a; sq+=b;
        length+=l; delta+=x.delta;
    }
};
struct Tile {
    I sq,pos,pos2;
    u32 next;
    std::int32_t sum;
    std::uint16_t length;
    std::int16_t delta;
    Word value(I sign) const {
        return {length,delta*sign,sum*sign,sq,pos*sign,pos2};
    }
};
struct Group {
    Word w{};
    u32 phase=0;
};

struct Output {
    const u64 target;
    const int power;
    u64 n=0,start=0,last=1;
    I d=0,initial=0;
    Z sum=0,sq=0,pos=0,pos2=0,high=0;
    Output(int b,int k):target(u64(1)<<b),power(k) {
        std::puts("first,last,before,after,sum,squares,position,position_squares");
    }
    void append(const Word& x) {
        const I l=x.length, offset=n-start, t=l*(l+1)/2;
        assert(n+l<=last && l<(1<<20) && std::abs(d)<(I(1)<<29));
        const Z a=x.sum+d*l, b=x.sq+Z(2)*d*x.sum+Z(d)*d*l;
        const Z inc=x.pos2+Z(2)*d*x.pos+Z(d)*d*t+offset*b;
        assert(inc>=0 && inc<(Z(1)<<125));
        pos+=x.pos+Z(d)*t+offset*a;
        pos2+=inc;
        while (pos2>=BASE) {pos2-=BASE; ++high;}
        sum+=a; sq+=b;
        n+=l; d+=x.delta;
        if (n==last) {
            std::string y=print(pos2);
            if (high) y=print(high)+std::string(36-y.size(),'0')+y;
            std::cout<<start+1<<','<<n<<','<<initial<<','<<d<<','<<print(sum)
                     <<','<<print(sq)<<','<<print(pos)<<','<<y<<'\n';
            if (!(n&(n-1))) {
                std::cout.flush();
                assert(std::cout);
                std::fprintf(stderr,"end %lu excess %ld CPU %.3f\n",n,d,
                             double(std::clock())/CLOCKS_PER_SEC);
            }
            start=n; initial=d;
            sum=sq=pos=pos2=high=0;
            const int j=63-__builtin_clzll(n);
            last=n+(u64(1)<<std::max(0,j-power));
        }
    }
};

struct Scan {
    int h;
    u32 high, phase;
    Output out;
    std::array<LargeTable<Tile>,26> tab;
    ByteStream generator;
    Scan(int depth,int b,int k):h(depth),high(1u<<depth),phase(2*(high-1)),out(b,k) {
        I prefix=1;
        for (int j=1;j<=h;++j) {
            const u32 bit=1u<<j;
            auto& row=tab[j];
            row.resize(bit);
            I peak=0;
            u64 sites=0;
            for (u32 key=0;key<bit;++key) {
                Word x;
                u32 v=key>>1;
                const u32 color=v&1;
                for (unsigned i=0;i<=key%2;++i) {
                    if (j==1) {
                        I d=2*I(color)-1;
                        x.add({1,d,d,1,d,1});
                        v=0;
                    } else {
                        const auto& a=tab[j-1][v&((bit>>1)-1)];
                        x.add(a.value(v&(bit>>1)?-1:1));
                        v=a.next^(v&(bit>>1));
                    }
                    if (i==0 && (key&1)) v|=color;
                }
                assert(x.length>0 && x.length<(1<<16) && std::abs(x.delta)<=128);
                assert(std::abs(x.sum)<(1<<30) && x.sq>=0 && x.pos2>=0);
                const u32 next=(v<<1)|((1-color)<<1);
                row[key]={x.sq,x.pos,x.pos2,next,std::int32_t(x.sum),
                          std::uint16_t(x.length),std::int16_t(x.delta)};
                peak=std::max(peak,std::abs(x.delta));
                sites+=x.length;
            }
            assert(2*sites==size_at(j));
            prefix+=peak;
            assert(prefix<=640);
        }
    }
    void descend(int j,u32 key) {
        if (out.n==out.target) return;
        if (!j) {
            const I d=(key&1)?1:-1;
            out.append({1,d,d,1,d,1});
            return;
        }
        const u32 bit=1u<<j;
        const Tile& a=tab[j][key&(bit-1)];
        if (out.n+a.length<=out.last) {
            out.append(a.value(key&bit?-1:1));
            return;
        }
        u32 v=key>>1;
        descend(j-1,v);
        if (key&1) {
            const u32 next=j==1?0:(tab[j-1][v&((bit>>1)-1)].next^(v&(bit>>1)));
            descend(j-1,next|(v&1));
        }
    }
    static u64 read(std::ifstream& f,int width) {
        unsigned char buf[8];
        f.read(reinterpret_cast<char*>(buf),width);
        assert(f);
        u64 v=0;
        while (width) v=v*256+buf[--width];
        return v;
    }
    void run(const char* path) {
        unsigned lanes=1;
        u64 stride=4096,top=0;
        std::ifstream file;
        if (path) {
            file.open(path,std::ios::binary);
            char name[8]; file.read(name,8);
            assert(file && std::string(name,8)=="KOLWIDX1");
            const u64 depth=read(file,4);
            stride=read(file,4); top=read(file,8);
            assert(depth>=u64(h) && stride>=64 && stride<=(1u<<20) && !(stride%64));
            lanes=LANES;
        }
        const u64 nblocks=stride/BLOCK;
        std::vector<Group> batch(lanes*nblocks);
        std::vector<u64> raw(lanes*(stride/64));
        std::array<u32,LANES> v{};
        for (u64 base=0;out.n<out.target;base+=stride*lanes) {
            if (lanes>1 && base+stride*lanes>top) lanes=1;
            for (u64 t=0;t<lanes*(stride/64);++t) raw[t]=generator.chunk(base+64*t);
            for (unsigned k=0;k<lanes;++k) {
                if (lanes>1) {read(file,8); v[k]=read(file,4)&(2*(high-1));}
                else v[k]=phase;
            }
            for (u64 u=0;u<nblocks;++u) {
                auto* groups=batch.data()+u*lanes;
                std::array<u64,LANES> bits{};
                for (unsigned k=0;k<lanes;++k) {
                    bits[k]=raw[(k*stride+u*BLOCK)/64]>>(u*BLOCK%64);
                    groups[k].phase=v[k]; groups[k].w={};
                }
                for (unsigned a=0;a<BLOCK;++a) {
                    for (unsigned k=0;k<lanes;++k) {
                        u32 key=v[k]|((bits[k]>>a)&1);
                        const auto& z=tab[h][key&(high-1)];
                        groups[k].w.add(z.value(key&high?-1:1));
                        v[k]=z.next^(key&high);
                    }
                }
            }
            for (unsigned k=0;k<lanes;++k) {
                assert(batch[k].phase==phase);
                for (u64 u=0;u<nblocks;++u) {
                    auto& g=batch[u*lanes+k];
                    if (out.n+g.w.length<=out.last) out.append(g.w);
                    else {
                        u32 state=g.phase;
                        u64 bits=raw[(k*stride+u*BLOCK)/64]>>(u*BLOCK%64);
                        const u64 before=out.n;
                        for (unsigned j=0;j<BLOCK;++j) {
                            const u32 key=state|((bits>>j)&1);
                            descend(h,key);
                            if (out.n==out.target) return;
                            state=tab[h][key&(high-1)].next^(key&high);
                        }
                        assert(out.n==before+g.w.length);
                    }
                    if (out.n==out.target) return;
                }
                phase=v[k];
            }
        }
    }
};
}

int main(int argc,char** argv) {
    if (argc!=4 && argc!=5) return 2;
    int h=std::stoi(argv[1]),b=std::stoi(argv[2]),k=std::stoi(argv[3]);
    assert(h>=1 && h<=25 && b>=1 && b<=53 && k>=0 && k<=16 && b-k<=43);
    Scan scan(h,b,k);
    scan.run(argc==5?argv[4]:nullptr);
    return 0;
}
