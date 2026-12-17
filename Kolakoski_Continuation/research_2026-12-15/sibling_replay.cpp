// Replay the extremal witnesses of sibling_signs.csv, including their
// reversals and first continuation. Build a short table by expanding
// literal one-digit strings. Does not use tile.hpp or sum_index.hpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using U=uint64_t;
using I=int64_t;
using Big=__uint128_t;
using Word=std::vector<uint8_t>;
using Counts=std::array<U,64>;
constexpr int MaxD=17;
struct Record {
    int t,side,h;
    U tried,ties,opp,both,num,den,key;
};
struct Entry { uint32_t next; uint16_t n[MaxD]; };

void apply(Word& w,Word& scratch,int& color) {
    scratch.clear();
    for (auto digit:w) {
        scratch.push_back(color);
        if (digit==2) scratch.push_back(color);
        color=3-color;
    }
    w.swap(scratch);
}

std::vector<Entry> dictionary(int d) {
    Word w,scratch;
    std::vector<Entry> dict(2u<<d);
    for (unsigned key=0;key<dict.size();++key) {
        auto& e=dict[key];
        e.next=0;
        w.assign(1,uint8_t(1+(key&1)));
        for (int i=0;i<d;++i) {
            int color=1+((key>>(i+1))&1);
            apply(w,scratch,color);
            assert(w.size()<=65535);
            e.n[i]=uint16_t(w.size());
            e.next|=unsigned(color-1)<<i;
        }
    }
    return dict;
}

struct TilePair {
    Counts x{},y{};
    TilePair(U key,int h,int d,const std::vector<Entry>& dict) {
        assert(key&1);
        const int top=std::max(0,h+2-d);
        Word a{2},b{2},scratch;
        x[0]=y[0]=1;
        for (int i=1;i<=top;++i) {
            int color=1+((key>>i)&1);
            apply(a,scratch,color);
            apply(b,scratch,color);
            x[i]=a.size(); y[i]=b.size();
        }
        unsigned phase=unsigned(key>>(1+top));
        assert(phase<(1u<<d));
        const int last=std::min(d,h+2);
        auto read=[&](Counts& out,const Word& word) {
            for (unsigned digit:word) {
                const auto& e=dict[2*phase+digit-1];
                for (int j=0;j<last;++j) out[top+j+1]+=e.n[j];
                phase=e.next;
            }
        };
        read(x,a);
        read(y,b);
    }
    U reverse(U k,int h) const {
        for (int i=1;i<=h;++i)
            if ((x[i-1]+y[i-1])%2==0) k^=U(1)<<i;
        return k;
    }
    static I excess(const Counts& l,int i) {
        assert(l[i] && l[i]<U(1)<<60 && l[i]<=l[i+1] && l[i+1]<=2*l[i]);
        return 2*I(l[i+1])-3*I(l[i]);
    }
    std::pair<U,U> ratio(int i) const {
        U a=std::abs(excess(x,i)), b=std::abs(excess(y,i));
        if (Big(a)*y[i]<=Big(b)*x[i]) return {a,x[i]};
        return {b,y[i]};
    }
};
}
int main(int argc,char** argv) {
    if (argc!=2) {
        std::cerr<<"sibling_replay DEPTH <sibling_signs.csv\n";
        return 2;
    }
    int d=std::stoi(argv[1]);
    assert(1<=d && d<=MaxD);
    std::string line;
    std::getline(std::cin,line);
    assert(line=="start,sign,height,tried,ties,opposite,both,peak,length,key");
    std::vector<Record> rec;
    int height=0;
    while (std::getline(std::cin,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream s(line);
        Record r{};
        assert(s>>r.t>>r.side>>r.h>>r.tried>>r.ties>>r.opp>>r.both>>r.num>>r.den>>r.key);
        assert((s>>std::ws).eof() && 1<=r.t && r.t<=r.h && r.h<=61);
        assert(r.side==1 || r.side==-1);
        assert(r.tried==r.ties+r.opp+r.both && r.key<(U(2)<<r.h));
        if (r.both) height=std::max(height,r.h);
        rec.push_back(r);
    }
    assert(!rec.empty() && height<=d+44);
    auto dict=dictionary(d);
    U replay=0,checks=0,terminal=0;
    for (size_t i=0;i<rec.size();++i) {
        auto r=rec[i];
        if (!r.both) {
            assert(r.num==0 && r.den==1 && r.key==0);
            continue;
        }
        assert(i+1<rec.size());
        auto v=rec[i+1];
        assert(r.side==v.side && r.t==v.t && r.h+1==v.h && r.both==v.tried);
        const TilePair p(r.key,r.h,d,dict);
        const U rev=p.reverse(r.key,r.h);
        assert(rev>r.key && !(r.both&1));
        const TilePair b(rev,r.h,d,dict);
        for (int j=0;j<=r.h+1;++j) assert(p.x[j]==b.y[j] && p.y[j]==b.x[j]);
        for (int j=r.t;j<=r.h;++j) {
            assert(r.side*p.excess(p.x,j)>0 && r.side*p.excess(p.y,j)>0);
            ++checks;
        }
        auto [num,den]=p.ratio(r.h);
        assert(num==r.num && den==r.den);
        const I u=p.excess(p.x,v.h),w=p.excess(p.y,v.h);
        if (!u || !w) assert(v.ties>=2);
        else if ((u<0)!=(w<0)) assert(v.opp>=2);
        else {
            assert(v.both>=2);
            auto [a,c]=p.ratio(v.h);
            U chosen=r.key|(U((u>0)!=(r.side>0))<<v.h);
            U other=p.reverse(chosen,v.h);
            assert(Big(a)*v.den<=Big(c)*v.num);
            if (Big(a)*v.den==Big(c)*v.num)
                assert(v.key<=std::min(chosen,other));
        }
        terminal+=(!v.both && r.both==2);
        ++replay;
    }
    std::cout<<replay<<" maximal keys and their reversals, "<<checks<<" paired signs, "
             <<terminal<<" final two-branch eliminations, through height "<<height<<".\n";
}
