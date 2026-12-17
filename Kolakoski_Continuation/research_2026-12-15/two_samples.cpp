// Complete ordinary N-tiles. Count depth-k types within each tile.
// Integer lower bounds for the site means of R, C and C*(R-1).
// two_samples first_N last_N [fixed_k] > census.csv
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
using Wide=__uint128_t;
constexpr unsigned K=10;
constexpr u64 scale=1000000000;
std::string show(Wide n) {
    std::string a;
    do { a+=char('0'+n%10);n/=10; } while(n);
    std::reverse(a.begin(),a.end());
    return a;
}

struct Record {
    u64 sum[K]{},square[K]{};
    u32 next=0,width=0;
};

// In the small-memory build, generate the top few steps recursively.
// A single table of at most 2^23 states handles the bottom part.
struct Full {
    unsigned n,cut;
    Table row;
    explicit Full(unsigned h):n(h),
#ifdef KOLA_SHORT_TABLE
        cut(std::min(h,23u)),
#else
        cut(h),
#endif
        row(cut) {}
    Entry visit(unsigned h,u32 v) const {
        if(h==cut)return row.lookup(v);
        auto z=visit(h-1,v>>1);
        if(v&1) {
            auto t=visit(h-1,z.next|((v>>1)&1));
            z.length+=t.length;
            z.next=t.next;
        }
        z.next=(z.next<<1)|((~v)&2);
        return z;
    }
    Entry lookup(u32 v) const {
        return n==cut?row.lookup(v):visit(n,v);
    }
};

#ifdef KOLA_SHORT_TABLE
// In the long inner loop read eight letters at once. The ordered
// type list keeps all collisions, including within this group of eight.
using Half=std::uint16_t;
struct alignas(64) Octet {
    Half values[2*K]{};
    Half index[8]{};
    Half next=0,width=0;
};
#endif

struct Local {
    const unsigned k;
    const u32 types;
    std::vector<Record> data;
    std::vector<u32> hist;
    Wide rsum=0,csum=0,fsum=0;
    u64 mass=0,nmax=0,peak=0;
    u32 arg=0;
#ifdef KOLA_SHORT_TABLE
    std::vector<Octet> batch;
    u32 limit=0;
    void prepare() {
        batch.resize((types/2)*256);
        for(u32 s=0;s<types;s+=2) for(u32 bits=0;bits<256;bits++) {
            auto& t=batch[(s<<7)|bits];
            u32 p=s;
            auto add=[&](Half& a,u64 b) {
                assert(a+b<=65535);
                a+=b;
                limit=std::max(limit,u32(a));
            };
            for(unsigned j=0;j<8;j++) {
                u32 v=p|((bits>>j)&1);
                const auto& u=data[v];
                t.index[j]=v;
                for(u32 i=0;i<k;i++) {
                    add(t.values[i],u.sum[i]);
                    add(t.values[i+K],u.square[i]);
                }
                add(t.width,u.width);
                p=u.next;
            }
            t.next=p;
        }
        std::fprintf(stderr,"k=%u octet max %u\n",k,limit);
    }
#endif
    explicit Local(unsigned depth):
        k(depth),types(2u<<k),data(types),hist(types) {
        Table row(0);
        for(unsigned h=0;h<=k;h++) {
            for(u32 a=0;a<types;a++) {
                auto z=row.lookup(a&((2u<<h)-1));
                if(h<k) {
                    data[a].sum[h]=z.length;
                    data[a].square[h]=u64(z.length)*z.length;
                } else {
                    data[a].width=z.length;
                    data[a].next=z.next;
                }
            }
            if(h<k) row.grow();
        }
#ifdef KOLA_SHORT_TABLE
        prepare();
#endif
    }

    void add(u32 key,u32 phase,const std::vector<Byte>& word,u64 mult,u32 expected) {
        std::fill(hist.begin(),hist.end(),0);
        Record total{};
        u64 collisions=0;
        unsigned j=0;
#ifdef KOLA_SHORT_TABLE
        u32 part[2*K]{};
        assert((word.size()/8)*u64(limit)<=UINT32_MAX);
        for(;j+8<=word.size();j+=8) {
            u32 bits=0;
            for(unsigned i=0;i<8;i++) bits|=u32(word[j+i])<<i;
            const auto& r=batch[(phase<<7)|bits];
            for(unsigned i=0;i<2*K;i++) part[i]+=r.values[i];
            for(u32 z:r.index) collisions+=1+2*hist[z]++;
            phase=r.next;
            total.width+=r.width;
        }
        for(unsigned i=0;i<k;i++) {
            total.sum[i]=part[i];
            total.square[i]=part[i+K];
        }
#endif
        for(;j<word.size();j++) {
            const Byte d=word[j];
            const u32 t=phase|d;
            collisions+=1+2*hist[t]++;
            const auto& r=data[t];
            phase=r.next;
            total.width+=r.width;
            for(unsigned i=0;i<k;i++) {
                total.sum[i]+=r.sum[i];
                total.square[i]+=r.square[i];
            }
        }
        assert(total.width==expected && total.sum[0]==word.size());
        const u64 b=word.size(),weight=mult*expected;
        const u64 numerator=types*collisions;
        assert(numerator>=b*b && b<=(1ull<<20));
        mass+=weight;
        nmax=std::max(nmax,b);
        rsum+=weight*(Wide(scale)*numerator/(b*b));
        u64 c=0;
        Wide f=0;
        for(unsigned i=0;i<k;i++) {
            const u64 s=total.sum[i],s2=total.square[i];
            assert(s2*b>=s*s);
            c+=Wide(scale)*b*s2/(s*s);
            f+=Wide(scale)*s2*(numerator-b*b)/(Wide(b)*s*s);
        }
        csum+=Wide(weight)*c;
        fsum+=weight*f;
        assert(f<=~u64(0));
        if(f>peak) { peak=f;arg=key; }
    }
};

void test(unsigned n,unsigned k) {
    const u64 stop=size_at(n);
    Full full(n);
    // Group the two final orientations when doing the local sums.
    // Each color change permutes the k-types by flipping the same bit.
    const u32 flip=1u<<n;
    std::vector<Byte> count(2u<<n);
    Driver driver;
    u32 phase=(2u<<n)-2,tail=0;
    u64 sites=0,tiles=0,unique=0,G=0,clip=0;
    for(;;) {
        const u32 key=phase|driver[tiles];
        auto e=full.lookup(key);
        if(sites+e.length>stop) {
            tail=key;
            clip=stop-sites;
            break;
        }
        assert(count[key]<255);
        G+=u64(2*count[key]+1)*e.length;
        unique+=!count[key];
        count[key]++;
        sites+=e.length;
        phase=e.next;
        tiles++;
    }
    Local calc(k);
    const unsigned d=n-k;
    std::vector<Byte> word,buffer;
    for(u32 top=0;top<(2u<<d);top++) {
        word.assign(1,top&1);
        for(unsigned j=0;j<d;j++) {
            buffer.clear();
            Byte bit=(top>>(j+1))&1;
            for(Byte c:word) {
                buffer.push_back(bit);
                if(c) buffer.push_back(bit);
                bit^=1;
            }
            word.swap(buffer);
        }
        for(u32 a=0;a<(1u<<k);a+=2) {
            const u32 key=top|(a<<d);
            const u64 b=count[key]+count[key|flip];
            if(b) calc.add(key,a,word,b,full.lookup(key).length);
        }
    }
    assert(sites==calc.mass);
    std::cout<<n<<','<<k<<','<<stop<<','<<tiles<<','<<tail<<','<<clip<<','
        <<int(count[tail])<<','<<unique<<','<<G<<','<<show(calc.rsum)<<','
        <<show(calc.csum)<<','<<show(calc.fsum)<<','<<calc.peak<<','
        <<calc.arg<<','<<calc.nmax<<std::endl;
    std::fprintf(stderr,"N=%u k=%u CPU %.3f\n",n,k,double(std::clock())/CLOCKS_PER_SEC);
}
}

int main(int argc,char** argv) {
    if(argc<3 || argc>4) return 2;
    unsigned lo=std::stoul(argv[1]),hi=std::stoul(argv[2]);
    if(lo<3 || lo>hi || hi>29) return 2;
    std::cout<<"N,k,sites,tiles,tail_key,tail,count_before_tail,distinct,G_num,R_num,C_num,F_num,peak_num,peak_key,longest_driver\n";
    for(unsigned n=lo;n<=hi;n++) {
        unsigned k=argc>3?std::stoul(argv[3]):n/3;
        if(!k || k>K || k>n || n-k>20) return 2;
        test(n,k);
    }
}
