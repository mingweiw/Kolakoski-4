// Independent traversal of an odd circle in reverse order. Record all
// missing keys at its selected even level and project to nearby levels.
// tree_missing J R LOW missing.csv [fold] > census.csv
#include "tile.hpp"
#include "table_memory.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#ifdef NDEBUG
#error Assertions are required
#endif
namespace {
using namespace kola;
using Byte=unsigned char;
using Bytes=LargeTable<Byte>;
using Wide=__uint128_t;
std::string decimal(Wide x) {
    std::string s;
    do { s.push_back(char('0'+x%10)); x/=10; } while (x);
    std::reverse(s.begin(),s.end());
    return s;
}

// At h>=2 the final two bits pass directly to the output. All digits
// are encoded as bit values. The input letter occupies bit zero.
struct Action {
    int h=1;
    u32 boundary=1;
    LargeTable<u32> next{2,2};
    u32 apply(u32 x) const {
        return next[x&boundary]^(x&~boundary);
    }
    void grow() {
        const u32 n=1u<<h;
        LargeTable<u32> b(n);
        for (u32 key=0;key<n;key+=2) {
            const u32 c=key>>1;
            u32 end=apply(c);
            b[key]=(end<<1)|((~key)&2);
            end=apply(end|(c&1));
            b[key+1]=(end<<1)|((~key)&2);
        }
        ++h;
        boundary=n-1;
        b.swap(next);
    }
    explicit Action(int H=1) {
        assert(H>=1 && H<=30);
        while (h<H) grow();
    }
};

Bytes driver(int j) {
    Bytes a{0};
    for (int i=0;i<2*j;++i) {
        Bytes z;
        int c=0;
        for (int k=0;k<1+(i%2==0);++k) for (auto x:a) {
            z.push_back(c);
            if (x) z.push_back(c);
            c^=1;
        }
        assert(!c);
        z.swap(a);
    }
    std::reverse(a.begin(),a.end());
    return a;
}

constexpr int lanes=48;
Bytes measure(const Bytes& v,int r,bool paired) {
    Action action;
    std::vector<u32> cuts(1,0);
    for (int t=1;t<=r;++t) {
        int h=t+t;
        while (action.h<h) action.grow();
        const u32 mask=(2u<<h)-2,hi=3u<<(h-1);
        const int half=1<<(t-1);
        std::vector<u32> ends(half);
        // Reverse all the copies, with a provisional choice of the final pair.
        for (int i=0;i<half;i+=lanes) {
            int n=std::min(lanes,half-i);
            u32 u[lanes];
            for (int k=0;k<n;++k) u[k]=cuts[i+k]^mask;
            for (auto digit:v)
                for (int k=0;k<n;++k) u[k]=action.apply(u[k]|digit);
            for (int k=0;k<n;++k) ends[i+k]=u[k]^mask;
        }
        // Correct that pair by prefix xor. Check the starting phase of
        // every reverse traversal against the preceding horizon.
        u32 phase=0;
        cuts.resize(2*half);
        for (int i=0;i<half;++i) {
            assert((phase&~hi)==cuts[i]);
            cuts[i]=phase;
            cuts[i+half]=phase^hi;
            phase=ends[i]^(phase&hi);
        }
        assert(phase==hi);
    }
    cuts.push_back(0);
    const u32 top=1u<<(2*r), hi=top|(top>>1), mask=2*top-2;
    const int m=1<<(r-int(paired));
    Bytes count(paired?top:2*top);
    for (int i=0;i<m;i+=lanes) {
        int n=std::min(lanes,m-i);
        u32 u[lanes];
        for (int k=0;k<n;++k) u[k]=cuts[i+k]^mask;
        for (auto digit:v) for (int k=0;k<n;++k) {
            u[k]=action.apply(u[k]|digit);
            u32 key=(u[k]^mask)|digit;
            if (paired && (key&top)) key^=hi;
            assert(count[key]<255);
            ++count[key];
        }
        for (int k=0;k<n;++k) assert((u[k]^mask)==cuts[i+k+1]);
        if (!(i%(lanes*32))) std::fprintf(stderr,"%d/%d copies, CPU %.3f\n",
                                      i,m,double(std::clock())/CLOCKS_PER_SEC);
    }
    return count;
}

// For each child key, the third possible parent comes from a second
// child. Compute it by moving the entering colors BACK over one digit.
Bytes project(const Bytes& a,int h,bool paired) {
    assert(h>=3);
    Action t(h-1);
    Bytes b(a.size()/2);
    const u32 mask=(1u<<h)-2,top=1u<<(h-1),hi=top|(top>>1);
    for (u32 k=0;k<b.size();++k) {
        u32 other=t.apply(k^mask)^mask;
        other|=k&1;
        if (paired && (other&top)) other^=hi;
        const int val=a[2*k]+a[2*k+1]+a[2*other+1];
        assert(val<=255);
        b[k]=val;
    }
    return b;
}

void report(const Bytes& a,int j,int h,bool paired,std::ofstream& f) {
    const int m=paired?2:1;
    const u32 hi=3u<<(h-1);
    assert(m*a.size()==(2u<<h));
    // Representatives fixed by reflection or reflection after a half turn.
    auto value=[&](u32 k)->u32 {
        if (!paired) assert(a[k]==a[k^hi]);
        return a[k];
    };
    assert(value(0)%2 && !(value(1u<<(h-1))%2));
    if (h>=3) {
        std::fprintf(stderr,"axes,%d,%d,%u,%u",j,h,value(0),value(1u<<(h-1)));
        for (u32 i=1;i<8;i+=2)
            std::fprintf(stderr,",%u",value(i<<(h-3)));
        std::fputc('\n',stderr);
        assert(!(value(1u<<(h-3))%2) && !(value(5u<<(h-3))%2));
        assert((value(3u<<(h-3))^value(7u<<(h-3)))&1);
    }
    Wide sumsq=0;
    u64 n[2]={},seen=0;
    u32 low=0,high=0;
    for (u32 k=0;k<a.size();++k) {
        u32 z=a[k];
        sumsq+=z*z;
        n[k&1]+=z;
        if (z) ++seen;
        else {
            f<<j<<','<<h<<','<<k<<'\n';
            if (paired) f<<j<<','<<h<<','<<(k^hi)<<'\n';
        }
        if (z<a[low]) low=k;
        if (z>a[high]) high=k;
    }
    std::cout<<j<<','<<h<<','<<m*a.size()<<','<<m*(n[0]+n[1])<<','<<m*n[0]<<','
             <<m*n[1]<<','<<m*seen<<','<<u32(a[low])<<','<<low<<','
             <<u32(a[high])<<','<<high<<','<<decimal(sumsq*m)<<std::endl;
}
}
int main(int argc,char** argv) {
    if (argc!=5 && argc!=6) return 2;
    int j=std::stoi(argv[1]),r=std::stoi(argv[2]),low=std::stoi(argv[3]);
    bool fold=argc==6;
    if (r<1 || r>15 || j<r || j-r>12 || low<2 || low>r+r ||
        (fold && std::string(argv[5])!="fold")) return 2;
    std::ofstream missing(argv[4]);
    missing.exceptions(std::ios::failbit|std::ios::badbit);
    missing<<"j,height,key\n";
    std::cout<<"j,h,keys,cuts,ones,twos,seen,min_count,min_key,max_count,max_key,squares\n";
    auto a=measure(driver(j-r),r,fold);
    for (int h=r+r;h>=low;--h) {
        report(a,j,h,fold,missing);
        if (h>low) a=project(a,h,fold);
    }
    missing.close();
}
