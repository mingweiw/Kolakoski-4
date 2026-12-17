// Locate every visit to the rarest and most frequent parity lists in W.
// Usage: parity_extrema directory N top_height low_height
// A list is the binary number with bit j = S^j(i) mod 2. Lanes start at
// indexed guesses, but every join and the initial phase are checked.
#include "directory.hpp"
#include "stream.hpp"
#include <array>
#include <ctime>
#include <map>

using namespace kola;
namespace {
constexpr unsigned lanes=32;
struct Counts {
    u32 a=0,b=0;
    u32 value(int j) const { return j==0?a+b:j==1?a:b; }
};

// Key 2*x+d with x the entering list of colors minus one and d the
// digit minus one. Changing the final input color flips the final exit.
std::vector<u32> exits(int h) {
    std::vector<u32> tab{2,2};
    for(int j=1;j<h;++j) {
        const u32 size=1u<<j;
        std::vector<u32> next(2*size);
        for(u32 x=0;x<size;x++) {
            u32 a=tab[x], key=a|(x&1);
            u32 b=tab[key&(size-1)]^(key&size);
            next[2*x]=(a<<1)|((~x&1)<<1);
            next[2*x+1]=(b<<1)|((~x&1)<<1);
        }
        tab.swap(next);
    }
    return tab;
}

struct Search {
    int n,h,low;
    const u32 m;
    const u64 stop,width;
    std::array<u32,lanes+1> initial{};
    std::vector<u64> word;
    std::vector<u32> step;
    std::vector<Counts> counts;
    std::vector<unsigned char> wanted;
    std::map<std::pair<int,u32>,std::vector<std::pair<u64,u32>>> hits;

    Search(int N,int H,int L,const std::string& file):
        n(N),h(H),low(L),m(1u<<h),stop(1ull<<n),width(stop/lanes),
        word(stop/64),step(exits(h)),counts(m),wanted(m) {
        directory::Index index(file,18);
        for(unsigned i=0;i<=lanes;++i)
            initial[i]=u32(index.image(i*width,h).phase);
        assert(initial[0]==2*m-2);
        ByteStream stream;
        for(u64 p=0;p<stop;p+=64) word[p/64]=stream.chunk(p);
    }

    template<bool collect> void visit() {
        u32 phase[lanes];
        for(unsigned i=0;i<lanes;i++)phase[i]=initial[i];
        for(u64 t=0;t<width;t+=64) {
            u64 digits[lanes];
            for(unsigned i=0;i<lanes;++i)
                digits[i]=word[(i*width+t)/64];
            for(unsigned k=0;k<64;k++) {
                for(unsigned i=0;i<lanes;i++) {
                    u32 a=digits[i]&1;
                    digits[i]>>=1;
                    u32 key=phase[i]|a;
                    u32 x=key>>1;
                    phase[i]=step[key&(m-1)]^(key&m);
                    if(!collect) {
                        if(a)++counts[x].b;
                        else ++counts[x].a;
                    } else if(wanted[x]) {
                        for(int j=low;j<=h;j++) {
                            u32 y=x&((1u<<j)-1);
                            auto p=hits.find({j,y});
                            if(p!=hits.end())p->second.emplace_back(i*width+t+k,a+1);
                        }
                    }
                }
            }
            if((t&((1u<<25)-1))==0)
                std::fprintf(stderr,"pass %d at %lu, CPU %.2f\n",
                    1+int(collect),t*lanes,double(std::clock())/CLOCKS_PER_SEC);
        }
        for(unsigned i=0;i<lanes;++i)assert(phase[i]==initial[i+1]);
    }
    void select() {
        for(int j=h;j>=low;--j) {
            u32 size=1u<<j;
            std::array<u32,3> a{~0u,~0u,~0u},b{};
            u64 total=0;
            for(u32 i=0;i<size;i++) {
                total+=counts[i].value(0);
                for(int d=0;d<3;d++) {
                    u32 v=counts[i].value(d);
                    a[d]=std::min(a[d],v);
                    b[d]=std::max(b[d],v);
                }
            }
            assert(total==stop && a[0]>0);
            for(u32 i=0;i<size;i++) {
                bool keep=false;
                for(int d=0;d<3;d++) {
                    u32 v=counts[i].value(d);
                    if(v==a[d] || v==b[d])keep=true;
                }
                if(keep) {
                    std::fprintf(stderr,"h=%d parity=%u counts %u %u %u\n",j,i^(size-1),
                        counts[i].value(0),counts[i].a,counts[i].b);
                    hits[{j,i}].reserve(counts[i].value(0));
                    for(u32 k=i;k<m;k+=size) wanted[k]=1;
                }
            }
            for(u32 i=0;i<size/2;++i) {
                counts[i].a+=counts[i+size/2].a;
                counts[i].b+=counts[i+size/2].b;
            }
        }
        assert(!hits.empty());
    }
    void save() {
        std::puts("N,height,parity,position,digit");
        for(auto &[key,v]:hits) {
            const auto [j,phase]=key;
            const u32 parity=phase^((1u<<j)-1);
            std::sort(v.begin(),v.end());
            for(auto [p,a]:v)
                std::printf("%d,%d,%u,%lu,%u\n",n,j,parity,p,a);
        }
    }
};
}

int main(int argc,char** argv) {
    if(argc!=5)return 2;
    int n=std::stoi(argv[2]),h=std::stoi(argv[3]),low=std::stoi(argv[4]);
    if(n<11||n>32||low<1||low>h||h>25||h>n-4||h-low>8||n-low>16)return 2;
    Search s(n,h,low,argv[1]);
    s.visit<false>();
    s.select();
    std::vector<Counts>().swap(s.counts);
    s.visit<true>();
    s.save();
    return std::fflush(stdout)?1:0;
}
