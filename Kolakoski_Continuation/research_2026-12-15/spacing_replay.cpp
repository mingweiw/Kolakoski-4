// Read the high-hit coordinates from spacing_boxes. Rebuild a whole
// guarded word and pass through it backwards, starting in color 1.
// No search tables or code from the box sweep are used.
#include "sum_index.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#ifdef NDEBUG
#error Assertions required
#endif
namespace {
using namespace kola;
using Word=std::basic_string<unsigned char>;

Word padded(int h,u32 f,int s,bool longest,int& mark) {
    Word u;
    if (s) u+=s-1;
    mark=0;
    for (int j=1;j<=h;++j) {
        unsigned c=(f>>j)&1;
        c^=mark%2;
        bool left=longest || u.empty() || !u.front();
        bool right=longest || u.empty() || !u.back();
        Word v;
        if (left) v+=1-c;
        int n=int(u.size()),m=0;
        for (int k=0;k<n;++k) {
            if (k==mark) m=int(v.size());
            v.append(1+u[k],c);
            c^=1;
        }
        if (mark==n) m=int(v.size());
        if (right) v+=c;
        mark=m;
        v.swap(u);
    }
    return u;
}

void replay(const Decoder& dec,std::string line) {
    assert(std::count(line.begin(),line.end(),',')==6);
    std::replace(line.begin(),line.end(),',',' ');
    std::istringstream in(line);
    int d,h,s,x,H;
    u32 f;
    in>>d>>h>>f>>s>>x>>H;
    assert(in && d>=2 && d%2==0 && h>=1 && h<30 && s>=0 && s<=2 &&
           !(f&1) && f<(2u<<h) && H>=24 && H<48);
    int g,G;
    Word t=padded(h,f,s,false,g);
    Word v=padded(h,f,s,true,G);
    int a=G-g, m=int(t.size());
    assert(0<=x && x<=a && x+d>=a+m-1 && x+d<int(v.size()));
    assert(v.substr(a,m)==t && v[x] && v[x+d]);
    // The expansions start at the right. Matching phases through H
    // make these reversed expansions of the direct word through H.
    for (int h=24;h<=H;++h) {
        u64 phase=0,z=0,y;
        for (int i=x+d-1;i>=x;--i) {
            auto t=dec.step(h,phase|v[i]);
            phase=t.second;
            z+=t.first;
        }
        in>>y;
        // The parity of the last length falsifies the next equality.
        assert(in && phase==0 && z==y && (z%2)==(h==H));
    }
    assert(!(in>>line));
}
}

int main(int argc,char **argv) {
    if (argc!=3) return 2;
    const int d=std::stoi(argv[1]);
    if (d<12 || d>24) return 2;
    Decoder dec(d);
    std::ifstream in(argv[2]);
    std::string line;
    std::getline(in,line);
    assert(line=="lag,height,phase,seed,offset,through,distances");
    u64 n=0;
    while (std::getline(in,line)) {
        replay(dec,line);
        ++n;
        if (!(n%1024)) std::fprintf(stderr,"%lu replays\n",n);
    }
    assert(in.eof());
    std::cout<<n<<" reversed drivers verified\n";
}
