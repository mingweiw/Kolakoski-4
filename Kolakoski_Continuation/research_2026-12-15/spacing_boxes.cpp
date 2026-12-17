// All pairs of closest initial keys. Meet inside each height rectangle.
// See spacing_rectangles.md. Binary letters 0 and 1 denote 1 and 2.
#include "sum_index.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
using Bits=std::uint16_t;
using Word=std::basic_string<Byte>;
constexpr int small=16, large=21, recorded=24, limit=48;
constexpr u32 low=(1u<<(small-2))-1, low2=(1u<<(large-2))-1;
constexpr u32 full=(1u<<small)-1, full2=(1u<<large)-1;
constexpr int block=12;

struct Box {
    Word v;
    int a,b,m;    // shortest word v[a:b], cut m, longest word v
    Box(int h,u32 phase,int seed):a(0),b(seed!=0),m(0) {
        if (seed) v+=Byte(seed-1);
        Word next;
        for (int j=1;j<=h;++j) {
            int c=((phase>>j)^m)&1;
            int left=a==b || v[a]==0, right=a==b || v[b-1]==0;
            next.clear();
            next+=Byte(1-c);
            int x=0,y=0,z=0;
            for (int i=0;;++i) {
                if (a==i) x=int(next.size())-left;
                if (b==i) y=int(next.size())+right;
                if (m==i) z=int(next.size());
                if (i==int(v.size())) break;
                next+=Byte(c);
                if (v[i]) next+=Byte(c);
                c^=1;
            }
            next+=Byte(c);
            a=x; b=y; m=z;
            v.swap(next);
            assert(0<=a && a<=m && m<b && b<=int(v.size()));
        }
    }
};

struct Starts {
    std::vector<int> offset;
    std::vector<Bits> phase;
    // Lists are in increasing order from the outer end of this block.
    void build(const Word& v,bool backward,const Table& tab) {
        for (int j=0;j<int(v.size());++j) {
            int i=backward?int(v.size())-1-j:j;
            if (!v[i]) continue;
            u32 p=backward?0:full;
            int k=i;
            if (backward) {
                while (k) p=tab.lookup(2*p+v[--k]).next>>1;
                p^=full;
            } else {
                while (k<int(v.size())) p=tab.lookup(2*p+v[k++]).next>>1;
            }
            offset.push_back(i);
            phase.push_back(Bits(p));
        }
    }
};

struct Packet {
    Word v;
    u32 next=0;
    int left=0,right=0; // obligatory extra lengths
    Starts start[2];
    std::vector<Bits> effect;
    const Bits *inv=nullptr;
    void ends(const Table& tab) {
        start[0].build(v,false,tab);
        start[1].build(v,true,tab);
    }
    void compute(const Table& tab) {
        effect.resize(low+1);
        for (u32 p=0;p<=low;++p) {
            u32 q=p;
            for (auto c:v) q=tab.lookup(2*q+c).next>>1;
            effect[p]=Bits(q^p);
        }
    }
};

struct Part {
    const Packet *pack;
    int base;
};

struct Candidates {
    std::vector<Bits> phase;
    std::vector<int> site;
    int n=0;
    void init(int cap) {
        n=0;
        phase.resize(cap);
        site.resize(cap);
    }
    void consume(const Part& item,int reach,bool right) {
        const Packet& pack=*item.pack;
        // No earlier entries on the two outer padding packets.
        if (n) {
            const Bits *tab=right?pack.inv:pack.effect.data();
            assert(tab);
            for (int j=0;j<n;++j) {
                u32 q=phase[j];
                phase[j]^=tab[q&low];
            }
        }
        const Starts& s=pack.start[right];
        for (int j=0;j<int(s.offset.size());++j) {
            const int p=item.base+s.offset[j];
            if (right?p<reach:p>reach) break;
            site[n]=p;
            phase[n++]=s.phase[j];
        }
    }
};

struct Middle {
    std::vector<Packet> packets;
    std::vector<Packet> front,back;
    int d;
    explicit Middle(int depth,const Decoder& dec):d(depth) {
        packets.resize(2<<d);
        front.resize(1<<d);
        back.resize(1<<d);
        const Table& tab=dec.levels[small];
        const u32 mask=(2u<<d)-2;
        for (u32 key=0;key<(2u<<d);++key) {
            auto& p=packets[key];
            Box b(d,key,1+(key&1));
            const auto a=dec.levels[d].lookup(key);
            p.next=a.next;
            p.v=b.v.substr(b.m,a.length);
            p.left=b.m-b.a;
            p.right=b.b-b.m-int(a.length);
            assert(p.left>=0 && p.right>=0 && p.v.size()==a.length);
            if (!(key&1)) {
                auto& x=front[key>>1];
                auto& y=back[p.next>>1];
                x.v=b.v.substr(0,b.m);
                y.v=b.v.substr(b.m+a.length);
                x.start[0].build(x.v,false,tab);
                y.start[1].build(y.v,true,tab);
            }
            p.ends(tab);
            p.compute(tab);
        }
        for (u32 key=0;key<(2u<<d);++key) {
            auto& p=packets[key];
            auto& r=packets[(key&1)|(p.next^mask)];
            assert(Word(p.v.rbegin(),p.v.rend())==r.v);
            // The inverse is complement, reverse-word action, complement.
            // Reverse the low address of its table once when preparing it.
            for (u32 i=0;i<=low;++i) {
                u32 u=i^p.effect[i];
                assert((u^r.effect[(u^low)&low])==i);
            }
        }
        // Store every table twice so the inner loops in both directions
        // have exactly the same instruction sequence.
        for (auto& p:packets) {
            p.effect.resize(2*(low+1));
            for (u32 i=0;i<=low;++i)
                p.effect[low+1+i]=p.effect[low-i];
        }
        for (u32 key=0;key<(2u<<d);++key) {
            auto& p=packets[key];
            auto& r=packets[(key&1)|(p.next^mask)];
            p.inv=&r.effect[low+1];
        }
    }
};

// Count by driver lag and keep coordinates of every long match.
struct Totals {
    u64 pass[recorded+1]{};
    int maximum=0;
    u64 ties=0;
    void add(int h) {
        assert(h>=small && h<limit);
        ++pass[std::min(h,recorded)];
        if (h>maximum) {maximum=h; ties=0;}
        if (h==maximum) ++ties;
    }
};

struct Search {
    // Mode 0 walks one letter at a time in the second pass. Modes 1
    // and 2 use 12-letter blocks, with a larger final dictionary in 2.
    int last,base,d;
    Decoder dec;
    Middle mid;
    Candidates left,right;
    std::vector<Part> parts;
    std::vector<long long> diff;
    std::vector<Totals> totals;
    std::vector<int> chain;
    int head[full+1]{};
    std::array<std::vector<u32>,1<<block> fat;
    Word raw;
    std::ofstream hits;
    u64 boxes=0,candidates=0;
    int level=0;
    u32 key=0;
    int terminal=0;
    Search(int n,int depth,int first,const char *file):
        last(n),base(first),d(depth),dec(first==2 ? 22 : large-1),mid(d,dec),
        diff(n+2),totals(n+1),hits(file) {
        assert(hits);
        hits<<"lag,height,phase,seed,offset,through,distances\n";
    }

    u32 fast(const Byte *p,u32 q) {
        u32 code=0;
        for (int j=0;j<block;++j) code=2*code+p[j];
        auto& e=fat[code];
        if (e.empty()) {
            e.resize(low2+1);
            for (u32 i=0;i<=low2;++i) {
                u32 x=i;
                for (int j=0;j<block;++j)
                    x=dec.levels[large].lookup(2*x+p[j]).next>>1;
                e[i]=x^i;
            }
        }
        return q^e[q&low2];
    }

    void inspect(int i,int j) {
        if (raw.empty())
            for (auto a:parts) {
                assert(a.base==int(raw.size()));
                raw+=a.pack->v;
            }
        const int lag=j-i;
        assert(i>=0 && i<j && j<int(raw.size()) && raw[i] && raw[j]);
        assert(lag<=last && lag%2==0);
        ++candidates;
        int k=i;
        u32 p=full2;
        if (base) {
            for (;k+block<=j;k+=block) p=fast(&raw[k],p);
        }
        for (;k<j;++k)
            p=dec.levels[large].lookup(2*p+raw[k]).next>>1;
        assert((p&full)==full);
        int h=large;
        std::string lengths;
        if (p!=full2) h=__builtin_ctz(p^full2);
        else {
            // Advance directly to the reporting threshold. If it succeeds,
            // compute every physical length through the first failure.
            for (int r=recorded;;++r) {
                assert(r<=limit);
                const u64 mask=(2ull<<r)-2;
                u64 x=mask,z=0;
                for (int k=i;k<j;++k) {
                    auto t=dec.step(r,x|raw[k]);
                    z+=t.first;
                    x=t.second;
                }
                if (x!=mask) {
                    h=__builtin_ctzll(x^mask)-1;
                    assert(h>=large && (r==recorded || h==r-1));
                    break;
                }
                if (!lengths.empty()) lengths+=' ';
                lengths+=std::to_string(z);
            }
        }
        if (h>=recorded)
            hits<<lag<<','<<level<<','<<key<<','<<terminal<<','<<i<<','
                <<h<<','<<lengths<<'\n';
        totals[lag].add(h);
    }

    void rectangle(int A,int B,int split,int n) {
        // A left places, B is the first end index (exclusive).
        const int width=B-A;
        assert(0<=A && A<B && B<=n && split>0 && split<int(parts.size()));
        if (width>last+1) return;
        ++boxes;
        // The triangular/trapezoidal count as a function of the lag.
        const int r=width-1;
        const int a=A+1,b=n-B+1;
        ++diff[r];
        if (r+a<=last) --diff[r+a];
        if (r+b<=last) --diff[r+b];
        if (r+a+b<=last) ++diff[r+a+b];
        raw.clear();
        left.init(n);
        right.init(n);
        for (int j=0;j<split;++j) left.consume(parts[j],A,false);
        for (int j=int(parts.size())-1;j>=split;--j) right.consume(parts[j],B-1,true);
        chain.resize(left.n+1);
        for (int i=0;i<left.n;++i) {
            int& v=head[left.phase[i]];
            chain[i+1]=v;
            v=i+1;
        }
        for (int i=0;i<right.n;++i) {
            for (int k=head[right.phase[i]];k;k=chain[k]) {
                const int u=left.site[k-1],v=right.site[i];
                if (v-u<=last) inspect(u,v);
            }
        }
        for (int i=0;i<left.n;++i) head[left.phase[i]]=0;
    }
    void process(int h,u32 f,int s) {
        parts.clear();
        level=h; key=f; terminal=s;
        if (h<=d) {
            // For a small rectangle split anywhere between the endpoints.
            // The case of a one-letter word is handled separately.
            Box b(h,f,s);
            assert(b.a+1<b.b);
            Packet x,y;
            x.v=b.v.substr(0,b.a+1);
            y.v=b.v.substr(b.a+1);
            x.start[0].build(x.v,false,dec.levels[small]);
            y.start[1].build(y.v,true,dec.levels[small]);
            parts.push_back({&x,0});
            parts.push_back({&y,b.a+1});
            rectangle(b.a,b.b,1,int(b.v.size()));
            return;
        }
        const int t=h-d;
        Box b(t,f,s);
        u32 mask=(2u<<d)-2;
        u32 p=(f>>t)&mask;
        auto& tab=dec.levels[d];
        for (int j=b.m-1;j>=0;--j)
            p=tab.lookup((p^mask)|b.v[j]).next^mask;
        int size=0;
        auto append=[&](const Packet& a) {
            parts.push_back({&a,size});
            size+=int(a.v.size());
        };
        append(mid.front[p>>1]);
        int A=-1,B=-1;
        for (int j=0;j<int(b.v.size());++j) {
            if (j==b.m) assert(p==((f>>t)&mask));
            auto& a=mid.packets[p|b.v[j]];
            if (j==b.a) A=size-a.left;
            append(a);
            if (j+1==b.b) B=size+a.right;
            p=a.next;
        }
        append(mid.back[p>>1]);
        rectangle(A,B,1+b.m,size);
    }
    void run(int top) {
        // The two singletons have lag zero.
        diff[0]+=2; diff[1]-=4; diff[2]+=2;
        for (int h=1;h<=top;++h) {
            for (u32 f=0;f<(2u<<h);f+=2)
                for (int s=0;s<=2;++s) process(h,f,s);
            std::fprintf(stderr,"height %d, %llu boxes, %llu candidates, CPU %.3f\n",
                h,(unsigned long long)boxes,(unsigned long long)candidates,
                double(clock())/CLOCKS_PER_SEC);
            hits.flush();
        }
        hits.close();
        assert(hits);
        std::cout<<"lag,words";
        for (int h=small;h<=recorded;++h) std::cout<<",h"<<h;
        std::cout<<",max_h,ties\n";
        long long x=0,y=0;
        for (int j=0;j<=last;++j) {
            x+=diff[j]; y+=x;
            if (j%2) continue;
            std::cout<<j<<','<<y;
            auto& r=totals[j];
            for (int h=recorded-1;h>=small;--h) r.pass[h]+=r.pass[h+1];
            for (int h=small;h<=recorded;++h) std::cout<<','<<r.pass[h];
            std::cout<<','<<r.maximum<<','<<r.ties<<'\n';
        }
    }
};
}
int main(int argc,char **argv) {
    if (argc!=6) {
        std::cerr<<"usage: spacing_boxes LAG TOP_HEIGHT TILE_DEPTH USE_BLOCKS HITS\n";
        return 2;
    }
    int n=std::stoi(argv[1]),h=std::stoi(argv[2]),d=std::stoi(argv[3]);
    int b=std::stoi(argv[4]);
    if (n<2 || n%2 || n>65536 || h<1 || h>26 || d<1 || d>13 ||
        (b<0 || b>2)) return 2;
    std::make_unique<Search>(n,d,b,argv[5])->run(h);
}
