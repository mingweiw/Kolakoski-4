// Independent evaluation of the mean increment by prepending trits.
// c++ -std=c++17 -O3 -Wall -Wextra walk_columns.cpp -o walk_columns
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <map>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

#include "walk_bits.hpp"
using Col=std::array<unsigned,6>;
using Counts=std::map<Col,U>;

Counts extend(const Counts &q) {
    Counts a;
    for(auto &it:q) {
        auto [w,x,y,z,j,k]=it.first;
        for(Col v:{Col{w+x,y,x,k,0,y+j},Col{w+y,x,y+z,j,z,x+k},Col{w,0,w+y,x,y+z,0}}) {
            unsigned d=v[0];
            for(int i=1;i<6;i++) d=std::gcd(d,v[i]);
            if(d>1) for(unsigned &u:v) u/=d;
            a[v]+=it.second;
        }
    }
    return a;
}

struct Sums {
    // Separate the two positive logs and twice the negative log.
    std::vector<U> pos,neg;
    U count=0;
    void init(int width) {
        pos.resize(width);
        neg.resize(width);
    }
    void add(unsigned x,unsigned y,unsigned z,U n) {
        assert(x>0 && x+std::max(y,z)<pos.size());
        pos[x+y]+=n;
        pos[x+z]+=n;
        neg[x]+=2*n;
        count+=n;
    }
    Band total() {
        W a=0,b=0,c=0,d=0;
        for(U i=1;i<pos.size();i++) if(pos[i]|neg[i]) {
            Band k=binary_log(i);
            a+=W(k.l)*pos[i];
            b+=W(k.u)*pos[i];
            c+=W(k.l)*neg[i];
            d+=W(k.u)*neg[i];
        }
        return {a>d?U((a-d)/(3*count)):0,U((b-c+3*count-1)/(3*count))};
    }
};
Sums H[25];

void visit(const Col &v,int n,int last,U mult) {
    const auto [a,b,c,d,e,f]=v;
    H[n].add(a,b,c,mult);
    if(n==last) return;
    visit({a+b,c,b,f,0,c+e},n+1,last,mult);
    visit({a+c,b,c+d,e,d,b+f},n+1,last,mult);
    visit({a,0,a+c,b,c+d,0},n+1,last,mult);
}

int main(int argc,char **argv) {
    if(argc!=2) return 2;
    const int last=std::stoi(argv[1]);
    if(last<1||last>22) return 2;
    int a=1,b=2;
    for(int i=0;i<=last;i++) {
        H[i].init(b+1);
        int c=a+b;a=b;b=c;
    }
    const int at=std::min(last,14);
    Counts q={{{1,0,0,0,0,0},1}};
    std::puts("length,strings,classes,lower_bits,upper_bits");
    U size[25]={};
    for(int i=0;i<=at;i++) {
        size[i]=q.size();
        for(auto &it:q) visit(it.first,i,i==at?last:i,it.second);
        if(i<at) q=extend(q);
    }
    U count=1;
    for(int i=0;i<=last;i++) {
        assert(H[i].count==count);
        const auto [l,h]=H[i].total();
        std::printf("%d,%lu,%lu,%lu,%lu\n",i,count,size[i],l,h);
        count*=3;
    }
    std::fprintf(stderr,"CPU %.3f\n",double(std::clock())/CLOCKS_PER_SEC);
}
