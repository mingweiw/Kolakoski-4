// A state records a smooth period root and two cuts on its expanded copy.
// Its current maximal match is the suffix from a to p followed by the prefix ending at b.
// The expansion is anchored at the original (unshifted) period boundary.
#include "tile.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <string>
#include <vector>
using namespace kola;
using Wide = __uint128_t;
#ifdef NDEBUG
#error Assertions must be enabled
#endif
struct State {
    u64 p,a,b,path;
    unsigned root;
    u64 score() const {return p-a+b;}
};
struct Tables {
    std::vector<Table> t;
    struct Tile { u32 length, next, sum; };
    std::vector<Tile> lower;
    int D;
    explicit Tables(int d):D(d) {
        for(int j=0;j<=D+1;j++) t.emplace_back(j);
        lower.resize(2u<<D);
        for(u32 key=0; key<lower.size(); ++key) {
            auto z=t[D].lookup(key);
            lower[key]={z.length,z.next,t[D+1].lookup(key).length};
        }
    }

    // Sum the first n digits of a complete j-tile. key specifies
    // the seed and j colors. An extra higher bit changes no sum.
    u64 partial(int j,u32 key,u64 n) const {
        if(n==0) return 0;
        if(j==0) { assert(n==1); return 1+(key&1); }
        u32 a=key>>1;
        auto z=t[j-1].lookup(a);
        if(n<=z.length) return partial(j-1,a,n);
        assert(key&1);
        return t[j].lookup(a).length+partial(j-1,z.next|(a&1),n-z.length);
    }
};

struct Walker {
    const Tables& tab;
    State s;
    int d,top;
    u64 pos=0,total=0;
    u64 A=0,B=0;
    u32 phase,initial;
    u64 colors;
    Walker(const Tables& t,const State& old,int h):
        tab(t),s(old),d(std::min(t.D,h)),top(h-d),
        phase(u32(s.path>>top)<<1),initial(phase),colors(s.path) {}
    void leaf(u32 digit) {
        u32 key=phase|digit;
        Tables::Tile l;
        if(d==tab.D) l=tab.lower[key];
        else {
            const auto e=tab.t[d].lookup(key);
            l={e.length,e.next,tab.t[d+1].lookup(key).length};
        }
        const u64 end=pos+l.length;
        if (pos<s.a && s.a<=end)
            A=total+tab.partial(d,key,s.a-pos);
        if (pos<s.b && s.b<=end)
            B=total+tab.partial(d,key,s.b-pos);
        pos=end;
        total+=l.sum;
        phase=l.next;
    }
    void emit(u32 digit,int j) {
        if(j==top) {leaf(digit);return;}
        u32 c=(colors>>j)&1;
        colors^=u64(1)<<j;
        emit(c,j+1);
        if(digit) emit(c,j+1);
    }
    State child(const std::string& root) {
        assert(!(s.p&1) && s.a>s.b && s.b>0 && s.a<=s.p);
        for(char c:root) emit(c-'1',0);
        assert(colors==s.path && pos==s.p && initial==phase && B && A>B+2 && A<=total);
        State next{total,A-1,B+1,s.path,s.root};
        return next;
    }
};

int main(int argc,char** argv) {
    if(argc!=3) {
        std::fprintf(stderr,"guarded HEIGHT TABLE_DEPTH < seeds.txt > states.csv\n");
        return 2;
    }
    int stop=std::stoi(argv[1]),D=std::stoi(argv[2]);
    assert(0<=stop && stop<=62 && D>=1 && D<=25);
    Tables t(D);
    std::vector<std::string> roots;
    std::vector<State> v,nxt;
    std::string w;
    int n;
    while(std::cin>>w>>n) {
        assert(n>0 && n<int(w.size()) && !(w.size()%2));
        assert(154<=w.size() && w.size()<=256 && w.find_first_not_of("12")==std::string::npos);
        assert(25*(n+6)>7*int(w.size()));
        unsigned r=roots.size();
        roots.push_back(w);
        v.push_back({w.size(),w.size(),u64(n),0,r});
    }
    assert(std::cin.eof() && !v.empty());
    std::puts("level,root,colors,lag,a,b,match");
    for(int h=0;!v.empty() && h<=stop;h++) {
        State high=v.front(),last{};
        u64 greatest=0,least=~0ull,count=0,continuing=0;
        nxt.clear();
        for(const auto& s:v) {
            const auto f=s.score();
            if(Wide(f)*high.p>Wide(high.score())*s.p) high=s;
            if(3*f>=s.p) {
                if(s.p>last.p)last=s;
                ++count;
            }
            greatest=std::max(greatest,s.p);
            least=std::min(least,s.p);
            std::printf("%d,%u,%lu,%lu,%lu,%lu,%lu\n",h,s.root,s.path,s.p,s.a,s.b,f);
            if(s.p%2 || 25*(f+6)<=7*s.p) continue;
            ++continuing;
            if(h<stop) {
                Walker g(t,s,h);
                State z=g.child(roots[s.root]);
                nxt.push_back(z);
                z.path+=u64(1)<<h;
                nxt.push_back(z);
            }
        }
        std::fprintf(stderr,"%d,%zu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%.4f\n",h,v.size(),least,greatest,high.p,high.score(),count,last.p,last.score(),continuing,double(clock())/CLOCKS_PER_SEC);
        std::fflush(stdout);
        v.swap(nxt);
    }
    return std::fflush(stdout)?1:0;
}
