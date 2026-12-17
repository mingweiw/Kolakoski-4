// Extend only triples that have already passed the exact 24-color test.
// triple_lift 24 50 20 <triples.csv >lifts.csv
// First parameter may be lowered for the literal test cases.
#include "tile.hpp"
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <sstream>
#include <string>

#ifdef NDEBUG
#error Keep assertions
#endif

using namespace kola;
namespace {
struct Test {
    const int from, limit, base;
    Table tbl;
    std::string word;
    u32 id=0, needed=0, earliest=0;
    u64 tried=0, kept=0;
    Test(int a,int b,int c): from(a),limit(b),base(c),tbl(c) {}

    // Low bit first, colors only. One step through the first decoder
    // toggles its orientation and emits one or two copies of its color.
    u64 advance(int h,u64 p,u32 x) const {
        if (h==base) return tbl.lookup((u32(p)<<1)|x).next>>1;
        const u32 color=p&1;
        u64 q=advance(h-1,p>>1,color);
        if (x) q=advance(h-1,q,color);
        return (q<<1)|(color^1);
    }

    void visit(int h,u64 phase) {
        assert((phase>>(h-2))==0);
        ++tried;
        u64 p=phase;
        unsigned hits=0,first=0;
        for (unsigned j=0;j+1<word.size();++j) {
            if (j && p==phase && word[j]==word[0]) {
                ++hits;
                if (!first) first=j;
            }
            p=advance(h,p,word[j]-'1');
        }
        if (h==from) {
            assert(p==phase && hits && hits==needed && first==earliest);
        }
        if (p!=phase || !hits) return;
        ++kept;
        std::cout<<id<<','<<h<<','<<phase<<','<<hits<<','<<first<<'\n';
        if (h<limit) {
            visit(h+1,phase);
            visit(h+1,phase|(u64(1)<<(h-2)));
        }
    }

    void run() {
        std::string line;
        assert(std::getline(std::cin,line) && line=="lag,seed,phase,inside,first,mass,word");
        std::cout<<"id,h,phase,inside,first\n";
        while (std::getline(std::cin,line)) {
            ++id;
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            unsigned lag,seed;
            u64 phase,mass;
            assert(row>>lag>>seed>>phase>>needed>>earliest>>mass>>word);
            assert(word.size()==lag+1 && word[0]==word[lag] &&
                   word[0]==char('0'+seed) && !(lag&1) && mass>0);
            assert(word.find_first_not_of("12")==std::string::npos);
            visit(from,phase);
            if (!(id%2048)) {
                std::fprintf(stderr,"%u rows, CPU %.3f\n",id,double(std::clock())/CLOCKS_PER_SEC);
                std::cout.flush();
            }
        }
        assert(std::cin.eof());
        std::fprintf(stderr,"%u rows, %llu phase tests, %llu survived\n",id,
                     static_cast<unsigned long long>(tried),static_cast<unsigned long long>(kept));
    }
};
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    int a=std::stoi(argv[1]),b=std::stoi(argv[2]),c=std::stoi(argv[3]);
    if (a<3 || a>b || b>62 || c<1 || c>a || c>24) return 2;
    Test(a,b,c).run();
}
