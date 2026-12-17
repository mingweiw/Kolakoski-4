// Compare several numbers of literal steps after the same padded tree.
// mixed_lengths total_steps table_depth max_literal size B|C
// B starts with a pair (12 or 21), C starts with a single letter.
// The pair step itself is not included in total_steps.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>

#ifdef NDEBUG
#error Verification requires assertions
#endif

using namespace kola;
namespace {
constexpr int W=16;
struct alignas(64) Flank { u32 n[W]{}; };

struct Counter {
    u64 count=0,mass=0,below=0,lowmass=0;
    u32 lo=~u32(0),hi=0;
    void add(u32 x,u32 cap) {
        ++count; mass+=x;
        lo=std::min(lo,x);
        hi=std::max(hi,x);
        if(x<cap) { ++below;lowmass+=x; }
    }
};

// Produce the central word before the lower table.
std::vector<std::string> upper(bool single,int levels) {
    std::vector<std::string> list;
    if(single) list={std::string(1,0),std::string(1,1)};
    else list={std::string("\0\1",2)}; // reversal supplies the other seed
    for(int i=0;i<levels;i++) {
        std::vector<std::string> next;
        for(auto& w:list) for(int c=0;c<2;c++) {
            int y=c;
            std::string a(1,1-y);
            for(int d:w) {
                a.append(1+d,char(y));
                y^=1;
            }
            a.push_back(y);
            next.push_back(std::move(a));
        }
        list.swap(next);
    }
    return list;
}
}

int main(int argc,char** argv) {
    if(argc!=6)return 2;
    const int m=std::stoi(argv[1]),d=std::stoi(argv[2]),h=std::stoi(argv[3]);
    const u32 n=std::stoul(argv[4]);
    const std::string family=argv[5];
    const bool single=family=="C";
    if((!single && family!="B") || d<1 || d>25 || m<d || m>31 ||
       m-d>10 || h<0 || h>=W || h>d || n<1 || n>(1u<<28))return 2;
    auto words=upper(single,m-d);
    std::vector<Flank> edge(1);
    Table t(0);
    for(int i=0;i<d;i++) {
        std::vector<Flank> next(size_t(1)<<i);
        const u32 mask=u32(edge.size()-1);
        for(u32 x=0;x<next.size();x++) {
            auto step=t.lookup(x);
            auto& base=edge[(step.next>>1)&mask];
            // If fewer than i+1 literal layers, the first new guard
            // survives. Its own full image contributes step.length.
            for(int j=0;j<=std::min(i,h);j++)
                next[x].n[j]=step.length+base.n[j];
        }
        edge.swap(next);
        t.grow();
    }
    const u32 count=u32(edge.size()), mask=count-1;
    const u32 width=32;
    Counter counter[W];
    int done=0;
    for(auto& w:words) {
        for(u32 x=0;x<count;x+=width) {
            u32 phase[width],length[width]{};
            const u32 l=std::min(width,count-x);
            for(u32 i=0;i<l;i++)phase[i]=2*(x+i);
            for(unsigned char a:w) for(u32 i=0;i<l;i++) {
                auto u=t.lookup(phase[i]|a);
                length[i]+=u.length;
                phase[i]=u.next;
            }
            for(u32 i=0;i<l;i++) {
                auto& left=edge[mask^(x+i)];
                auto& right=edge[(phase[i]>>1)&mask];
                for(int j=0;j<=h;j++) {
                    u32 z=length[i]+left.n[j]+right.n[j];
                    assert(z>=length[i]);
                    counter[j].add(z,n-1);
                }
            }
        }
        if((++done%8)==0 || done==int(words.size()))
            std::fprintf(stderr,"%d/%zu cores, CPU %.2f\n",done,words.size(),double(std::clock())/CLOCKS_PER_SEC);
    }
    std::puts("family,steps,h,n,words,mass,minimum,maximum,below,lowmass,hinge");
    const u64 mult=single?2:4;
    for(int j=0;j<=h;j++) {
        const auto& r=counter[j];
        const u64 total=r.count*mult,s=r.mass*mult;
        assert(total==(2ull<<m));
        assert(s+4*(size_at(j)<<(m-j))==(single?5:6)*size_at(m));
        const u64 sum=(n-1)*r.below-r.lowmass;
        assert(sum<=u64(n)*r.count);
        std::printf("%s,%d,%d,%u,%lu,%lu,%u,%u,%lu,%lu,%lu\n",
            family.c_str(),m,j,n,total,s,r.lo,r.hi,
            r.below*mult,r.lowmass*mult,sum*mult);
    }
    return std::fflush(stdout)?1:0;
}
