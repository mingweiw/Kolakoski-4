// At the first D_N starts of W stop at min(n, |C_N|) for several n.
// The histogram classifies cells by canonical mass, then multiplicity.
// One pass through top shifted tiles. Lower counts use exact projection.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>

#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using namespace kola;
using Cell=std::uint16_t;
constexpr unsigned levels=7, queries=6;
constexpr unsigned maxbin=65536;
struct Counts {
    Cell equal=0, unequal=0;
    u32 total() const { return equal+u32(unequal); }
};
Cell checked(u32 x) {
    assert(x<maxbin);
    return Cell(x);
}

struct Cuts {
    int j=0;
    std::vector<Entry> e{{1,0},{1,0}};
    std::vector<u32> lengths{1};
    Entry step(u32 k) const {
        if(j==0)return e[k];
        const u32 bit=1u<<j;
        Entry v=e[k&(bit-1)];
        v.next^=k&bit;
        return v;
    }
    // R=Q^j(i+1)-P^j(i) depends only on the shifted entering phases.
    u32 stop(u32 k) const { return lengths[(k>>1)&(lengths.size()-1)]; }
    void grow() {
        const u32 high=2u<<j;
        std::vector<Entry> out(high);
        std::vector<u32> ends(high/2);
        u64 sum=0;
        for(u32 x=0;x<high/2;++x) {
            const u32 c=x&1;
            Entry a=step(x^1);
            Entry b=step(a.next|c);
            out[2*x]={a.length,(a.next<<1)|((1-c)<<1)};
            out[2*x+1]={a.length+b.length,(b.next<<1)|((1-c)<<1)};
            ends[x]=a.length+b.length+stop(b.next);
            sum+=u64(a.length)*2+b.length;
        }
        ++j;
        assert(2*sum==size_at(j));
        e.swap(out);
        lengths.swap(ends);
    }
    explicit Cuts(int h) { while(j<h)grow(); }
};

struct Band {
    u32 n=0;
    std::vector<u64> hist[2];
    void set(u32 width,bool full) {
        n=width;
        hist[0].assign(maxbin,0);
        if(!full) hist[1].assign(maxbin,0);
    }
    u64 emit(int N,int scale,int j) {
        u64 count=0;
        for(unsigned k=0;k<2;++k) {
            auto& h=hist[k];
            for(unsigned v=0;v<h.size();++v)if(h[v]) {
                std::printf("%d,%d,%u,%d,%u,%u,%lu\n",N,scale,n,j,k,v,h[v]);
                count+=h[v]*v;
            }
        }
        return count;
    }
    inline void put(u32 A,u32 B,u32 C,u32 a,u32 b,u32 m,u32 diff,bool full) {
        // With offset o the three thresholds are A-o, B-o and C-o.
        if(n+a>=C && !full)return;
        if(n+b<=A)return;
        const u32 i=std::clamp(A,n+a,n+b);
        if(full) {
            hist[0][m]+=n+b-i;
            return;
        }
        const u32 k=std::clamp(B,n+a,n+b);
        const u32 l=std::clamp(C,n+a,n+b);
        hist[0][m]+=k-i;
        hist[1][diff]+=l-k;
    }
};

struct Census {
    int N;
    const u64 D;
    u32 head=0,tail=0,rem=0,branch=0;
    std::vector<Counts> actual;
    std::array<u64,queries> total{},expected{};
    explicit Census(int n):N(n),D(size_at(n)),actual(2u<<n) {}

    void scan(const Cuts& top) {
        Driver w;
        u32 phase=0;
        u64 left=D-1;
        for(u64 i=1;;++i) {
            const u32 k=phase|w[i];
            const Entry a=top.step(k);
            if(left<a.length) {
                tail=k;
                rem=u32(left);
                break;
            }
            actual[k].equal=checked(actual[k].equal+1u);
            left-=a.length;
            phase=a.next;
        }
        for(u32 k=1;k<actual.size();k+=2)if(top.step(k).next==0) {
            assert(!head);
            head=k;
        }
        assert(head!=0);
    }

    void descend(const Cuts& low) {
        // First children precede an unequal digit. The optional second
        // child has the same digit as the following first child.
        std::vector<Counts> smaller(actual.size()/2);
        for(u32 x=0;x<smaller.size();++x) {
            const u32 a=x^1, b=low.step(a).next|(x&1);
            const u32 twice=actual[2*x+1].total();
            smaller[a].unequal=checked(actual[2*x].total()+twice);
            smaller[b].equal=checked(twice);
        }
        // Initial site remains the last offset of its tile.
        assert(head&1);
        const u32 v=head>>1;
        head=low.step(v^1).next|(v&1);
        assert(head&1);
        u32 start=(tail>>1)^1;
        const Entry f=low.step(start);
        if(rem>=f.length) {
            assert(tail&1);
            smaller[start].unequal=checked(smaller[start].unequal+1u);
            rem-=f.length;
            start=f.next|((tail>>1)&1);
            branch=0;
        } else branch=1;
        tail=start;
        assert(rem<low.step(tail).length);
        actual.swap(smaller);
    }

    void measure(const Cuts& t) {
        const int j=t.j;
        const bool full=j==N;
        Band band[queries];
        for(unsigned i=0;i<queries;++i)
            band[i].set(u32(((i+1)*D)>>(N+1)),full);
        u64 mass=0,carrier=0;
        for(u32 x=0;x<actual.size();++x) {
            Entry l=t.step(x);
            const u32 L=l.length;
            const u32 A=t.stop(x);
            const u32 B=L+t.stop(l.next);
            Entry z=t.step(l.next|((x&1)^1));
            const u32 C=L+z.length+t.stop(z.next);
            assert(L<=A && A<B && B<C);
            const unsigned m=actual[x].total(),d=actual[x].unequal;
            auto add=[&](u32 a,u32 b,u32 mul,u32 diff) {
                assert(mul<maxbin && diff<=mul && a<=b && b<=L);
                if(a==b)return;
                mass+=u64(b-a)*mul;
                carrier+=b-a;
                for(auto &r:band)r.put(A,B,C,a,b,mul,diff,full);
            };
            if(x!=head && x!=tail)add(0,L,m,d);
            else {
                const u32 begin=x==tail?rem:0,end=L-(x==head);
                assert(begin<=end);
                add(0,begin,m+1,d+branch);
                add(begin,end,m,d);
                add(end,L,m+1,d);
            }
        }
        assert(mass==D && carrier==size_at(j));
        for(unsigned i=0;i<queries;++i) {
            u64 factor=size_at(N-j)/2;
            for(int k=0;k<2;++k) {
                u64 count=0;
                for(auto u:band[i].hist[k])count+=u;
                if(k)expected[i]+=count*(factor/3)*2;
                else expected[i]+=count*factor;
            }
            total[i]+=band[i].emit(N,i+1,j);
            assert(total[i]<=D && expected[i]<=D);
        }
        std::fflush(stdout);
        std::fprintf(stderr,"N %d level %d left %lu CPU %.2f\n",N,j,D-total[0],
                     double(std::clock())/CLOCKS_PER_SEC);
    }

    void run() {
        for(int j=N;j>=std::max(0,N-int(levels));--j) {
            Cuts t(j);
            if(j==N)scan(t);
            else descend(t);
            measure(t);
            if(std::all_of(expected.begin(),expected.end(),[&](u64 v){return v==D;}))break;
        }
        for(unsigned i=0;i<queries;++i)assert(total[i]==D && expected[i]==D);
    }
};
}

int main(int argc,char** argv) {
    if(argc!=3)return 2;
    const int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]);
    if(lo<0||lo>hi||hi>29)return 2;
    std::puts("N,scale,n,j,split,multiplicity,words");
    for(int n=lo;n<=hi;++n)Census(n).run();
    return std::fflush(stdout)?1:0;
}
