// Padded images of a gap and a single site with the same phase list.
// phase_widths table_depth < requests.txt. Each request is "height key".
// The seed bit is included in key. Bit 1 is the first run color.
#include "sum_index.hpp"
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif

namespace {
using namespace kola;

// The first flank site is placed only after one integration. Its image
// through the remaining levels is followed by a flank from one level
// further down. Reverse at a run boundary by flipping every color.
u64 flank(const Decoder& decoder,int h,u64 phase,bool left) {
    if (left) phase^=(2ull<<h)-2;
    u64 n=0;
    for (int j=h-1;j>=0;--j) {
        auto e=decoder.step(j,phase>>1);
        n+=e.first;
        phase=e.second;
    }
    return n;
}
}

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("phase_widths depth");
    int d=std::stoi(argv[1]);
    if (d<1 || d>25) throw std::invalid_argument("choose depth from 1 through 25");
    Decoder decoder(d);
    int h;
    u64 k;
    while (std::cin>>h) {
        if (!(std::cin>>k) || h<1 || h>60 || k>=(2ull<<h))
            throw std::runtime_error("bad key");
        auto [tile,next]=decoder.step(h,k);
        u64 l=flank(decoder,h,k,true);
        u64 g=flank(decoder,h,k,false);
        u64 r=tile+flank(decoder,h,next,false);
        assert(l && g && r>g && r>tile);
        std::cout<<h<<' '<<k<<' '<<l<<' '<<g<<' '<<r<<'\n';
    }
    if (!std::cin.eof() || !std::cout) throw std::runtime_error("I/O failure");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"phase_widths: "<<e.what()<<"\n";
    return 1;
}
