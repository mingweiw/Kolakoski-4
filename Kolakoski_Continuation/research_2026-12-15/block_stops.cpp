// Aligned D_h-blocks. Count the C_h strings within each block of W.
// Prints site histograms at every ending depth N=h,...,last.
// Usage: block_stops h last
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>
#ifdef NDEBUG
#error Keep assertions
#endif
using namespace kola;

int main(int argc,char** argv) {
    if(argc!=3) return 2;
    const int h=std::stoi(argv[1]),last=std::stoi(argv[2]);
    if(h<1 || h>15 || last<h || last>30) return 2;
    const u32 width=size_at(h),kinds=2u<<h;
    std::vector<Entry> step{{1,0},{1,0}};
    for(int j=0;j<h;j++) {
        std::vector<Entry> tmp(2*step.size());
        for(u32 x=0;x<step.size();x++) {
            auto a=step[x^1];
            auto b=step[a.next|(x&1)];
            u32 end=(1-(x&1))<<1;
            tmp[x+x]={a.length,(a.next<<1)|end};
            tmp[x+x+1]={a.length+b.length,(b.next<<1)|end};
        }
        step.swap(tmp);
    }
    // Site zero is the last position in the incoming tile of seed 2.
    u32 prior=0,left=1;
    u64 size=0;
    for(u32 x=0;x<kinds;x++) {
        size+=step[x].length;
        if((x&1)&&!step[x].next) { assert(!prior);prior=x; }
    }
    assert(size==width && prior);
    std::array<u64,258> at_least{};
    std::vector<unsigned char> copies(kinds);
    ByteStream w;
    u64 digit=w.chunk(0)>>1;
    u64 pos=1;
    u32 color=0;
    u64 stop=1;
    int N=h;
    std::puts("N,h,sites,blocks,pairs,distinct,site_histogram");
    for(u64 block=1;N<=last;block++) {
        std::fill(copies.begin(),copies.end(),0);
        const u32 begin_tail=left;
        u32 rest=width-left,key=0;
        while(rest) {
            if(!(pos&63)) digit=w.chunk(pos);
            key=color|(digit&1);
            ++pos;
            digit>>=1;
            auto z=step[key];
            color=z.next;
            if(z.length>rest) break;
            unsigned m=++copies[key];
            assert(m && m<255);
            at_least[m]+=z.length;
            rest-=z.length;
        }
        if(left) at_least[1+copies[prior]]+=left;
        left=rest?step[key].length-rest:0;
        if(rest) {
            const u32 l=step[key].length;
            // The incoming and departing tails may share offsets.
            // Update the two multiplicity thresholds separately.
            const u32 previous=prior;
            const u32 overlap=(previous==key && begin_tail+rest>l)
                ?begin_tail+rest-l:0;
            unsigned m=1+copies[key];
            at_least[m]+=rest-overlap;
            at_least[m+1]+=overlap;
        }
        prior=key;
        if(block!=stop) continue;
        u64 n=0,pairs=0;
        unsigned peak=256;
        while(!at_least[peak]) --peak;
        for(unsigned i=1;i<=peak;i++) {
            assert(at_least[i]>=at_least[i+1]);
            u64 s=(at_least[i]-at_least[i+1])*i;
            n+=s;
            pairs+=s*i;
        }
        assert(n==size_at(N) && n==block*width);
        std::printf("%d,%d,%lu,%lu,%lu,%lu,",N,h,n,block,pairs,at_least[1]);
        for(unsigned i=1;i<=peak;i++)
            std::printf("%s%lu",i==1?"":" ",(at_least[i]-at_least[i+1])*i);
        std::puts("");
        std::fflush(stdout);
        std::fprintf(stderr,"N=%d h=%d CPU %.3f\n",N,h,double(std::clock())/CLOCKS_PER_SEC);
        stop*=3; ++N;
    }
}
