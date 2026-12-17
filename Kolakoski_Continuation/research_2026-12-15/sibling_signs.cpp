// For two consecutive seed-2 tiles, start requiring a common strict
// sign at height t.  At each subsequent lift at most one color works.
// sibling_signs FIRST_T LAST_T TABLE_DEPTH STOP_HEIGHT
#include "sum_index.hpp"
#include <array>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;

struct Layer {
    u64 tried=0,tie=0,opposite=0,both=0;
    u64 peak=0,length=1,key=0;
    bool consider(u64 k, const Part& left, const Part& right, int side, int h,
                  u64& chosen) {
        ++tried;
        auto excess=[](const Part& u)->std::int64_t{
            assert(u.length>0 && u.length<(1ull<<60));
            assert(u.length<=u.sum && u.sum<=2*u.length);
            return std::int64_t(2*u.sum)-std::int64_t(3*u.length);
        };
        auto x=excess(left),y=excess(right);
        if (!x || !y) {++tie;return false;}
        if ((x<0)!=(y<0)) {++opposite;return false;}
        ++both;
        chosen=k|(u64((x<0)==(side>0))<<h);
        u64 n=std::abs(x),d=left.length,m=std::abs(y);
        if (__uint128_t(n)*right.length>__uint128_t(m)*d) {
            n=m;d=right.length;
        }
        auto a=__uint128_t(n)*length,b=__uint128_t(peak)*d;
        if (a>b || (a==b && chosen<key)) {
            peak=n;length=d;key=chosen;
        }
        return true;
    }
};

void scan(const Decoder& dec, int start, int stop) {
    std::array<std::array<Layer,63>,2> layer{};
    for (u64 raw=0;raw<(1ull<<(start-1));++raw){
        const u64 first=2*raw+1;
        const Part a=dec.whole(start,first),b=dec.whole(start,a.next|1);
        for (int i=0;i<2;++i) {
            int side=i?1:-1;
            u64 key=first;
            for (int h=start;h<=stop;++h) {
                assert((key>>h)==0);
                Part x=h==start?a:dec.whole(h,key);
                Part y=h==start?b:dec.whole(h,x.next|1);
                if(!layer[i][h].consider(key,x,y,side,h,key)) break;
            }
        }
    }
    for (int i=0;i<2;++i) {
        u64 num=u64(1)<<(start-1);
        for (int h=start;h<=stop && num;++h) {
            const auto& v=layer[i][h];
            assert(num==v.tried && num==v.tie+v.opposite+v.both);
            std::cout<<start<<','<<(i?1:-1)<<','<<h<<','<<num<<','<<v.tie<<','
                     <<v.opposite<<','<<v.both<<','<<v.peak<<','<<v.length<<','<<v.key<<'\n';
            num=v.both;
        }
    }
    std::cout.flush();
    std::cerr<<"first height "<<start<<" CPU "<<double(std::clock())/CLOCKS_PER_SEC<<'\n';
}
}
int main(int argc,char** argv) {
    if (argc!=5) {
        std::cerr<<"sibling_signs FIRST_T LAST_T TABLE_DEPTH STOP_HEIGHT\n";
        return 2;
    }
    int a=std::stoi(argv[1]),b=std::stoi(argv[2]),d=std::stoi(argv[3]),h=std::stoi(argv[4]);
    assert(1<=a && a<=b && b<=34 && b<=h && h<=61 && d>=1 && d<=25);
    Decoder dec(d);
    std::cout<<"start,sign,height,tried,ties,opposite,both,peak,length,key\n";
    for (int t=a;t<=b;++t) scan(dec,t,h);
}
