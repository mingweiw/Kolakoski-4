// Length extrema at every input length through m and every height
// through H. Input: all smooth m-words in lexicographic order.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Keep assertions
#endif

using namespace kola;
namespace {
struct Node { u32 parent, digit, n; };
struct Extrema {
    u64 low=~u64(0), high=0, a=0, b=0;
    void visit(u64 x) {
        if (x<low) { low=x; a=0; }
        if (x==low) ++a;
        if (x>high) { high=x; b=0; }
        if (x==high) ++b;
    }
};
}

int main(int argc,char** argv) {
    if (argc!=3) return 2;
    int H=std::stoi(argv[1]), m=std::stoi(argv[2]);
    if (H<0 || H>22 || m<1 || m>100) return 2;
    std::string last,w;
    std::vector<Node> v{{0,0,0}};
    std::vector<u32> trail(m+1), sizes(m+1);
    while (std::cin>>w) {
        assert(w.size()==unsigned(m) && w>last &&
               w.find_first_not_of("12")==std::string::npos);
        int k=0;
        if (!last.empty()) while (w[k]==last[k]) ++k;
        for (int i=k;i<m;++i) {
            v.push_back({trail[i],unsigned(w[i]-'1'),unsigned(i+1)});
            trail[i+1]=v.size()-1;
            ++sizes[i+1];
        }
        last=w;
    }
    assert(std::cin.eof() && v.size()>1);
    std::vector<Entry> work(v.size());
    std::cout<<"h,n,words,phases,minimum,maximum,at_min,at_max\n";
    Table t(0);
    for (int h=0;h<=H;++h) {
        if (h) t.grow();
        std::vector<Extrema> out(m+1);
        // Flipping the final color complements the entire image.
        u32 phases=1u<<std::max(h-1,0);
        for (u32 i=0;i<phases;++i) {
            work[0]={0,i<<1};
            for (u32 k=1;k<v.size();++k) {
                auto x=v[k];
                Entry a=work[x.parent];
                Entry b=t.lookup(a.next|x.digit);
                b.length+=a.length;
                work[k]=b;
                out[x.n].visit(b.length);
            }
        }
        for (int i=1;i<=m;++i) {
            auto x=out[i];
            std::cout<<h<<','<<i<<','<<sizes[i]<<','<<phases<<','
                     <<x.low<<','<<x.high<<','<<x.a<<','<<x.b<<'\n';
        }
        std::cout.flush();
        std::fprintf(stderr,"h=%d CPU %.3f\n",h,double(std::clock())/CLOCKS_PER_SEC);
    }
    assert(std::cout);
}
