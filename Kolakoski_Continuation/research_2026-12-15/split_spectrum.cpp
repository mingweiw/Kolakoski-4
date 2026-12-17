// Hamming distance calculations with limited memory, through N=32.
// Split the phase update and the binary transform at two independent bits.
// Usage: split_spectrum word_index.bin N direct_height transform_bits
#include "directory.hpp"
#include "stream.hpp"
#include <array>
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <string>
#ifdef NDEBUG
#error Assertions are required
#endif

namespace {
using namespace kola;
using Wide=__uint128_t;
using Byte=unsigned char;
using Samples=std::vector<Byte>;
constexpr u32 lanes=32;

std::string decimal(Wide v) {
    std::string s;
    do { s+=char('0'+v%10);v/=10; } while(v);
    std::reverse(s.begin(),s.end());
    return s;
}

std::vector<u32> exits(int h) {
    std::vector<u32> tab{2,2};
    for(int j=1;j<h;++j) {
        u32 m=1u<<j;
        std::vector<u32> next(2*m);
        for(u32 x=0;x<m;x++) {
            u32 a=tab[x],key=a|(x&1);
            u32 b=tab[key&(m-1)]^(key&m);
            next[2*x]=(a<<1)|((~x&1)<<1);
            next[2*x+1]=(b<<1)|((~x&1)<<1);
        }
        tab.swap(next);
    }
    return tab;
}

struct Piece {
    u32 phase=0;
    unsigned length=1;
    u64 word=0;
    Piece(u32 k,int levels) {
        word=k&1;
        for(int h=0;h<levels;++h) {
            u32 c=(k>>(h+1))&1,t=0;
            u64 result=0;
            for(u32 j=0;j<length;++j) {
                assert(t<64);
                result|=u64(c)<<t++;
                if((word>>j)&1) {
                    assert(t<64);
                    result|=u64(c)<<t++;
                }
                c^=1;
            }
            word=result;
            length=t;
            phase|=c<<h;
        }
    }
};

Samples fill(const std::string& file,int n,int h) {
    const int d=n-h;
    const u64 size=1ull<<n,width=size/lanes;
    const u32 lowmask=(1u<<d)-1,mask=size-1,bit=1u<<h;
    std::array<u32,lanes+1> init{};
    {
        directory::Index index(file,20);
        for(unsigned i=0;i<=lanes;++i) {
            auto e=index.image(width*i,n-1);
            init[i]=u32(e.phase>>1)|(u32(1-(e.x&1))<<(n-1));
        }
    }
    assert(init[0]==mask);
    auto step=exits(h);
    std::vector<Piece> pieces;
    for(u32 j=0;j<(2u<<d);j++) pieces.emplace_back(j,d);
    std::vector<u64> word(size/64);
    ByteStream w;
    for(u64 j=0;j<size;j+=64) word[j/64]=w.chunk(j);
    Samples hist(size);
    u32 phase[lanes];
    for(u32 j=0;j<lanes;j++) phase[j]=init[j];
    for(u64 base=0;base<width;base+=64) {
        u64 digits[lanes];
        for(u32 j=0;j<lanes;j++) digits[j]=word[(j*width+base)/64];
        for(int a=0;a<64;++a) {
            // Process successive digits of all pieces in rounds to allow
            // independent phase lookups while the other lanes are waiting.
            u32 suffix[lanes],length[lanes];
            u64 block[lanes];
            u32 longest=0;
            for(u32 j=0;j<lanes;j++) {
                u32 p=phase[j],c=digits[j]&1;
                digits[j]>>=1;
                auto r=pieces[2*(p&lowmask)+c];
                length[j]=r.length;
                longest=std::max(longest,r.length);
                block[j]=r.word;
                suffix[j]=(p>>d)<<1;
                phase[j]=r.phase;
                auto& hit=hist[p^mask];
                assert(((hit>>(4*c))&15)<15);
                hit+=1u<<(4*c);
            }
            for(u32 r=0;r<longest;r++) {
                for(u32 j=0;j<lanes;j++) if(r<length[j]) {
                    u32 key=suffix[j]|((block[j]>>r)&1);
                    suffix[j]=step[key&(bit-1)]^(key&bit);
                }
            }
            for(u32 j=0;j<lanes;j++) phase[j]|=(suffix[j]>>1)<<d;
        }
        if((base&((1u<<24)-1))==0)
            std::fprintf(stderr,"at %llu, CPU %.3f\n",
                (unsigned long long)(base*lanes),double(std::clock())/CLOCKS_PER_SEC);
    }
    for(u32 j=0;j<lanes;j++) assert(phase[j]==init[j+1]);
    return hist;
}

struct Acc {
    Wide mass=0;
    u64 peak=0;
    u32 mask=0;
    void add(u64 value,u32 x) {
        mass+=Wide(value)*value;
        if(value>peak) {peak=value;mask=x;}
    }
};

// All operations are in Z/2^32. Use the known zero coefficient separately.
// Parseval with the literal counts checks every recovered absolute value.
void walsh(u32* p,u32 n) {
    if(n>16384) {
        walsh(p,n/2);
        walsh(p+n/2,n/2);
        for(u32 i=0;i<n/2;i++) {
            u32 a=p[i],b=p[i+n/2];
            p[i]=a+b;p[i+n/2]=a-b;
        }
    } else {
        for(u32 d=1;d<n;d*=2)
            for(u32 j=0;j<n;j+=2*d)
                for(u32 i=j;i<j+d;i++) {
                    u32 a=p[i],b=p[i+d];
                    p[i]=a+b;p[i+d]=a-b;
                }
    }
}

void analyze(const Samples& hist,int n,int low) {
    u64 total[3]{},squares[3]{};
    for(Byte b:hist) {
        u32 x=b&15,y=b>>4;
        total[1]+=x;total[2]+=y;
        squares[0]+=(x+y)*(x+y);squares[1]+=x*x;squares[2]+=y*y;
    }
    total[0]=total[1]+total[2];
    assert(total[0]==hist.size());
    const u32 m=1u<<low,parts=1u<<(n-low);
    Acc z[3][33][33]{};
    std::vector<u32> a(m),b(m);
    for(u32 s=0;s<parts;s++) {
        for(u32 j=0;j<m;j+=4096) {
            for(u32 i=j;i<j+4096;i++) {
                a[i]=hist[i]&15;
                b[i]=hist[i]>>4;
            }
            for(u32 p=1;p<parts;p++) {
                const Byte* row=hist.data()+u64(p)*m;
                if(__builtin_parity(p&s)) {
                    for(u32 i=j;i<j+4096;i++) {a[i]-=row[i]&15;b[i]-=row[i]>>4;}
                } else {
                    for(u32 i=j;i<j+4096;i++) {a[i]+=row[i]&15;b[i]+=row[i]>>4;}
                }
            }
        }
        walsh(a.data(),m);
        walsh(b.data(),m);
        for(u32 j=0;j<m;j++) {
            u32 x=(s<<low)|j;
            int h=x?32-__builtin_clz(x):0;
            int k=__builtin_popcount(x);
            u32 values[3]={a[j]+b[j],a[j],b[j]};
            for(int d=0;d<3;d++) {
                u32 v=values[d];
                if(!x) assert(v==u32(total[d]));
                z[d][h][k].add(x?std::min(v,0u-v):total[d],x);
            }
        }
        std::fprintf(stderr,"piece %u/%u, CPU %.3f\n",s+1,parts,
            double(std::clock())/CLOCKS_PER_SEC);
    }
    for(int d=0;d<3;d++) {
        Wide sum=0;
        for(int h=0;h<=n;h++)for(int k=0;k<=h;k++)sum+=z[d][h][k].mass;
        assert(sum==Wide(hist.size())*squares[d]);
    }
    std::puts("N,highest,digit,order,squares,peak,mask");
    for(int h=0;h<=n;h++)for(int d=0;d<3;d++)for(int k=int(h>0);k<=h;k++) {
        auto& r=z[d][h][k];
        std::printf("%d,%d,%d,%d,%s,%llu,%u\n",n,h,d,k,decimal(r.mass).c_str(),
                    (unsigned long long)r.peak,r.mask);
    }
}
}
int main(int argc,char** argv) {
    if(argc!=5)return 2;
    int n=std::stoi(argv[2]),h=std::stoi(argv[3]),l=std::stoi(argv[4]);
    if(n<12 || n>32 || h<2 || h>30 || n<h || n-h>6 || l<12 || l>n || l>29) return 2;
    auto samples=fill(argv[1],n,h);
    analyze(samples,n,l);
    return std::fflush(stdout)?1:0;
}
