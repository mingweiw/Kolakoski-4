// Translate sets of absent top keys into sets of absent word families.
// Input CSV of sample,height,key. The first sample argument receives bit 0.
// Key bit zero is seed minus one. All other bits are entering colors minus one.
#include "coverage.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

int main(int argc,char** argv) {
    using namespace kola;
    if(argc<3 || argc>32) return 2;
    int height=std::stoi(argv[1]);
    if(height<1 || height>32) return 2;
    std::map<u64,u32> bits;
    for(int j=2;j<argc;++j) {
        auto sample=std::stoull(argv[j]);
        if(!bits.emplace(sample,1u<<(j-2)).second) return 2;
    }
    std::map<u64,u32> lost;
    char line[256];
    while(std::fgets(line,sizeof(line),stdin)) {
        if(!std::strcmp(line,"j,height,key\n") || !std::strcmp(line,"sites,height,key\n")) continue;
        unsigned long long sample=0;
        int h=0;
        unsigned long long key=0;
        char c=0;
        if(std::sscanf(line,"%llu,%d,%llu%c",&sample,&h,&key,&c)!=4 || c!='\n'
           || !bits.count(sample) || h!=height || key>=(2ull<<height)) return 2;
        auto& v=lost[key];
        if(v&bits.at(sample)) return 2;
        v|=bits.at(sample);
    }
    assert(!std::ferror(stdin) && !lost.empty());
    Pile pile(height,21);
    std::puts("phase,seed,absent_mask,minimum,left,right");
    auto write=[&](u64 p,unsigned seed,u32 mask) {
        if(!mask) return;
        auto z=pile.get_wide(height,p,seed);
        std::printf("%lu,%u,%u,%u,%u,%u\n",p,seed,mask,z.minimum,z.left,z.right);
    };
    std::size_t n=0;
    for(auto [key,x]:lost) {
        if(!(key&1) && lost.count(key+1)) write(key,0,x&lost.at(key+1));
        write(key&~1ull,1+(key&1),x);
        if(!(++n%65536)) std::fprintf(stderr,"%zu keys, CPU %.3f\n",n,
                                      double(std::clock())/CLOCKS_PER_SEC);
    }
    std::fprintf(stderr,"%zu keys in union, CPU %.3f\n",n,double(std::clock())/CLOCKS_PER_SEC);
    return std::fflush(stdout)==0?0:1;
}
