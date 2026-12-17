// Find the first occurrences in W of a prescribed list of height-h keys.
// Input j,height,key. Usage: first_supplement INDEX h driver_end [reverse]
// The reverse option takes each checkpoint interval from its opposite end.
#include "directory.hpp"
#include "driver_phase.hpp"
#include "stream.hpp"
#include <array>
#include <ctime>
#include <cstring>
#include <map>
#ifdef NDEBUG
#error Keep assertions
#endif

namespace {
using namespace kola;
constexpr int lanes=48;
using Byte=unsigned char;

struct Search {
    int h;
    u32 mask;
    DriverPhase step;
    directory::Index& ix;
    LargeTable<u64> ask;
    std::map<u32,u64> first;
    ByteStream w;
    u64 limit;

    Search(int height,directory::Index& index,u64 end):
        h(height),mask((2ull<<height)-2),step(height),ix(index),
        ask((2ull<<height)/64),limit(end) {
        char s[128];
        assert(std::fgets(s,sizeof(s),stdin));
        assert(!std::strcmp(s,"j,height,key\n"));
        while(std::fgets(s,sizeof(s),stdin)) {
            unsigned key=0;
            int a,t;
            char c;
            assert(std::sscanf(s,"%d,%d,%u%c",&a,&t,&key,&c)==4 && c=='\n');
            assert(t==h && key<=mask+1 && first.emplace(key,limit).second);
            ask[key>>6]|=1ull<<(key&63);
        }
        assert(!first.empty() && !std::ferror(stdin));
    }

    void record(u32 k,u64 p) {
        if((ask[k>>6]>>(k&63))&1) {
            auto& t=first.at(k);
            t=std::min(t,p);
        }
    }
    u32 phase(size_t i) const {return ix.table[i].phase&mask;}

    template<bool reverse>
    void run() {
        const u64 width=ix.step;
        assert(!ix.irregular && width%64==0 && limit<=ix.top && limit>0);
        std::vector<u64> block(lanes*(width/64));
        const size_t last=limit/width;
        for(size_t b=0;b<last;b+=lanes) {
            int m=std::min<size_t>(lanes,last-b);
            u32 z[lanes];
            for(int i=0;i<m;i++) {
                z[i]=phase(b+i+int(reverse));
                for(u64 j=0;j<width;j+=64)
                    block[(j/64)*lanes+i]=w.chunk((b+i)*width+j);
            }
            for(u64 j=0;j<width;j+=64) {
                auto* row=block.data()+((reverse?width-64-j:j)/64)*lanes;
                for(int a=0;a<64;a++) for(int i=0;i<m;i++) {
                    const u32 d=reverse?row[i]>>63:row[i]&1;
                    if(reverse) row[i]<<=1;
                    else row[i]>>=1;
                    if(reverse) z[i]=step.after((z[i]^mask)|d)^mask;
                    record(z[i]|d,(b+i)*width+(reverse?width-1-j-a:j+a));
                    if(!reverse) z[i]=step.after(z[i]|d);
                }
            }
            for(int i=0;i<m;i++) assert(z[i]==phase(b+i+int(!reverse)));
            if(b/8192!=(b+m)/8192) std::fprintf(stderr,"%lu drivers, CPU %.3f\n",
                 (b+m)*width,double(std::clock())/CLOCKS_PER_SEC);
        }
        u64 p=last*width;
        auto tail=ix.driver(p,limit);
        const u32 end=ix.image(limit,h).phase;
        u32 z=reverse?end:phase(last);
        if(reverse) {
            for(size_t i=tail.size();i-->0;) {
                z=step.after((z^mask)|tail[i])^mask;
                record(z|tail[i],p+i);
            }
            assert(z==phase(last));
        } else {
            for(Byte d:tail) {
                record(z|d,p++);
                z=step.after(z|d);
            }
            assert(z==end);
        }
        std::puts("key,ordinal");
        u64 missing=0;
        for(auto [key,t]:first) {
            std::printf("%u,%lu\n",key,t);
            missing+=(t==limit);
        }
        std::fprintf(stderr,"%zu keys, %lu missing, CPU %.3f\n",first.size(),missing,
                     double(std::clock())/CLOCKS_PER_SEC);
    }
};
}
int main(int argc,char** argv) {
    if(argc!=4 && argc!=5) return 2;
    int h=std::stoi(argv[2]);
    if(h<5 || h>31 || (argc==5 && std::string(argv[4])!="reverse")) return 2;
    directory::Index ix(argv[1],21);
    Search scan(h,ix,std::stoull(argv[3]));
    if(argc==4) scan.run<false>();
    else scan.run<true>();
}
