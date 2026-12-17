// Parities of i,S(i),...,S^(N-1)(i), for 0<=i<2^N in W.
// Emit squared Walsh sums by (largest bit + 1, number of bits).
#include "stream.hpp"
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <string>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
using Wide=__uint128_t;
using I=std::int32_t;

std::string decimal(Wide v) {
    std::string s;
    do { s+=char('0'+v%10);v/=10; } while(v);
    std::reverse(s.begin(),s.end());
    return s;
}
struct Acc {
    Wide energy=0;
    u32 peak=0,mask=0;
    void add(I x,u32 j) {
        u32 y=std::abs(x);
        energy+=u64(y)*y;
        if(y>peak) {peak=y;mask=j;}
    }
};
// Keep the two input digits separate. The final color affects its
// own outgoing bit only. The sole lookup stores a color list, no lengths.
std::vector<u32> advance(int h) {
    std::vector<u32> next{2,2};
    for(int j=1;j<h;j++) {
        u32 t=1u<<j;
        std::vector<u32> larger(t*2);
        for(u32 i=0;i<t;i++) {
            u32 a=next[i],k=a|(i&1),b=next[k&(t-1)]^(k&t);
            larger[2*i]=(a<<1)|((~i&1)<<1);
            larger[2*i+1]=(b<<1)|((~i&1)<<1);
        }
        next.swap(larger);
    }
    return next;
}

void walsh(I* f,u32 n) {
    if(n>16384) {
        walsh(f,n/2);
        walsh(f+n/2,n/2);
        for(u32 i=0;i<n/2;++i) {
            I a=f[i],b=f[i+n/2];
            f[i]=a+b; f[i+n/2]=a-b;
        }
    } else for(u32 d=1;d<n;d*=2)
        for(u32 j=0;j<n;j+=2*d)
            for(u32 i=j;i<j+d;i++) {
                I a=f[i],b=f[i+d];
                f[i]=a+b;f[i+d]=a-b;
            }
}

void report(int N) {
    const u32 m=1u<<N;
    std::vector<I> v(m),w(m);
    {
        ByteStream stream;
        auto jump=advance(N);
        u32 z=2*m-2;
        for(u32 i=0;i<m;i+=64) {
            u64 bits=stream.chunk(i);
            for(u32 j=0;j<64 && i+j<m;j++) {
                const u32 digit=bits&1,key=z|digit;
                ++(digit?w:v)[(z>>1)^(m-1)];
                z=jump[key&(m-1)]^(key&m);
                bits>>=1;
            }
        }
    }
    Acc a[3][31][31]{};
    walsh(v.data(),m);
    walsh(w.data(),m);
    assert(v[0]>0 && w[0]>0 && u32(v[0]+w[0])==m);
    for(u32 x=0;x<m;x++) {
        int h=x?32-__builtin_clz(x):0;
        int j=__builtin_popcount(x);
        a[0][h][j].add(v[x]+w[x],x);
        a[1][h][j].add(v[x],x);
        a[2][h][j].add(w[x],x);
    }
    for(int h=0;h<=N;h++)for(int d=0;d<3;d++)
        for(int j=int(h>0);j<=h;j++) {
            auto& r=a[d][h][j];
            std::printf("%d,%d,%d,%d,%s,%u,%u\n",N,h,d,j,
                decimal(r.energy).c_str(),r.peak,r.mask);
        }
    std::fflush(stdout);
    std::fprintf(stderr,"2^%d, CPU %.3f\n",N,double(std::clock())/CLOCKS_PER_SEC);
}
}

int main(int argc,char** argv) {
    if(argc!=3)return 2;
    int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]);
    if(lo<2 || lo>hi || hi>30)return 2;
    std::puts("N,highest,digit,order,squares,peak,mask");
    for(int h=lo;h<=hi;h++)report(h);
    return std::fflush(stdout)?1:0;
}
