// Harmonic credit at short heights, by counts of whole driver groups.
// harmonic_groups N G H computes heights 1..H at prefix indices N-2..N.
// The production calculation uses 25 17 5. See harmonic_caps.md.
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep all assertions enabled.
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
constexpr int bands=3;
using Vec=std::array<u64,bands>;
struct Counts {
    u32 earliest=~u32(0); // quotient of the physical group start by D_H
    std::array<Byte,bands> hits{};
};
static_assert(sizeof(Counts)==8);
struct Aggregate {
    Vec weight{};
    u64 first=~u64(0);
};
struct Fringe { u32 phase=0; u64 first=0; int length=0; };
struct Window {
    std::vector<int> freq;
    std::array<int,128> site{};
    int used=0,twice=0,peak=0;
    explicit Window(int d):freq(d) {}
    void add(int key) {
        int x=++freq[key];
        assert(x<int(site.size()));
        used+=x==1;
        twice+=x<=2;
        site[x-1]-=x-1;
        site[x]+=x;
        peak=std::max(peak,x);
    }
    void drop(int key) {
        int x=freq[key]--;
        assert(x>0);
        used-=x==1;
        twice-=x<=2;
        site[x]-=x;
        site[x-1]+=x-1;
    }
};
struct Total {
    u64 blocks=0,sum=0,cap2=0,low=~u64(0),index=0,high=0,half=0;
    std::array<u64,128> mass{};
    void include(const Window& w,int D,u64 mult,u64 j) {
        if (!mult) return;
        u64 x=w.used;
        if (x<low || (x==low && j<index)) {low=x;index=j;}
        high=std::max(high,x);
        blocks+=mult;
        sum+=mult*x;
        cap2+=mult*w.twice;
        half+=mult*(2*x<unsigned(D));
        for (int i=1;i<=w.peak;++i) mass[i]+=mult*w.site[i];
    }
    void emit(char name,int n,int h) const {
        u64 L=size_at(n),sites=0,d=0,c=0;
        int peak=0;
        for (int i=1;i<int(mass.size());++i) if (mass[i]) {
            peak=i;
            assert(mass[i]%i==0);
            sites+=mass[i];
            d+=mass[i]/i;
            c+=mass[i]/i*std::min(2,i);
        }
        assert(sites==L && d==sum && c==cap2 && L==blocks*size_at(h));
        assert(low<=high && high<=size_at(h) && index<blocks);
        std::printf("%c,%d,%d,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,",name,n,h,
                    L,blocks,sum,cap2,low,index,high,half);
        for (int i=1;i<=peak;++i) std::printf("%s%lu",i==1?"":" ",mass[i]);
        std::puts("");
    }
};
struct Layer {
    Table t;
    int d;
    std::vector<int> rank;
    std::array<Total,bands> W,K;
    explicit Layer(int h):t(h),d(size_at(h)),rank(2<<h) {
        int x=0;
        for (u32 j=0;j<rank.size();++j) {
            rank[j]=x;
            x+=t.lookup(j).length;
        }
        assert(x==d && rank[0]==0);
    }
    std::vector<int> labels(const std::vector<Byte>& s,u32 phase) const {
        // Rank trit addresses by full key and then offset in its image.
        std::vector<int> out;
        out.reserve(d*2+4*s.size());
        for (auto a:s) {
            auto v=t.lookup(phase|a);
            int x=rank[phase|a];
            for (u32 j=0;j<v.length;++j) out.push_back(x+j);
            phase=v.next;
        }
        return out;
    }
    void initial(const std::vector<int>& s) {
        Window v(d);
        v.add(0); // initial 1 in K has the all-zero key
        for (int i=0;i<d-1;++i) v.add(s[i]);
        for (auto& a:K) a.include(v,d,1,0);
        v.drop(0);
        v.add(s[d-1]);
        for (auto& a:W) a.include(v,d,1,0);
    }
    void apply(const std::vector<int>& s,int len,const std::vector<Aggregate>& a) {
        // Block i>0 begins at i*d-1 in W coordinates for K, and one
        // digit later for W. Attribute it to the group covering i*d-1.
        assert(len>0 && int(s.size())>=len+d);
        Window v(d);
        for (int i=0;i<d;++i) v.add(s[i]);
        int residue=d-1;
        for (int t=0;t<len;++t) {
            const Aggregate& f=a[residue];
            if (f.first!=~u64(0)) {
                const u64 at=f.first+t+1;
                assert(at%d==0);
                const u64 j=at/d;
                for (int k=0;k<bands;++k) K[k].include(v,d,f.weight[k],j);
                v.drop(s[t]);
                v.add(s[t+d]);
                for (int k=0;k<bands;++k) W[k].include(v,d,f.weight[k],j);
            } else {
                v.drop(s[t]);
                v.add(s[t+d]);
            }
            if (--residue<0) residue=d-1;
        }
    }
};
struct Group { u32 length,next; };

// First digit is 2, followed by a ones, then the next group's 2.
struct Study {
    int n,g,h,first,D;
    Table table;
    std::vector<Layer> layers;
    std::vector<Group> transitions;
    explicit Study(int N,int G,int H):n(N),g(G),h(H),first(N-bands+1),D(size_at(h)),
           table(g),transitions(3<<g) {
        assert(first>=h && g>=h && size_at(n)/D<~u32(0));
        for (int i=1;i<=h;++i) layers.emplace_back(i);
        for (int p=0;p<(1<<g);++p) {
            Entry v=table.lookup(2*p+1);
            assert(int(v.length)>=D);
            for (int a=0;a<3;++a) {
                transitions[3*p+a]={v.length,v.next>>1};
                Entry z=table.lookup(v.next);
                v.length+=z.length;
                v.next=z.next;
            }
        }
    }
    void evaluate(int p,int a,int len,const std::vector<Aggregate>& hist,bool origin=false) {
        // Only the leading 2 of the next group is needed, since its
        // image alone covers an entire D_H block at every phase.
        std::vector<Byte> s{1};
        for (int i=0;i<a;++i) s.push_back(0);
        s.push_back(1);
        for (int level=0;level<g;++level) {
            if (level>=g-h) {
                Layer& f=layers[g-level-1];
                auto labels=f.labels(s,(p>>level)*2);
                if (origin) {
                    f.initial(labels);
                } else {
                    std::vector<Aggregate> z(f.d);
                    int r=0;
                    for (const auto& v:hist) {
                        z[r].first=std::min(z[r].first,v.first);
                        for (int k=0;k<bands;++k) z[r].weight[k]+=v.weight[k];
                        if (++r==f.d) r=0;
                    }
                    f.apply(labels,len,z);
                }
            }
            if (level+1==g) break;
            std::vector<Byte> y;
            y.reserve(2*s.size());
            int b=(p>>level)&1;
            for (Byte x:s) {
                y.push_back(b);
                if (x) y.push_back(b);
                b^=1;
            }
            s.swap(y);
        }
    }
    void run(int gap) {
        std::vector<Counts> raw((size_t(1)<<g)*D);
        std::array<Fringe,bands> partial{};
        std::array<u64,bands> limit{};
        for (int k=0;k<bands;++k) limit[k]=size_at(first+k)-1;
        ByteStream W;
        u64 bits=0,pulled=0;
        int available=0;
        auto digit=[&]() {
            if (!available) {
                bits=W.chunk(pulled);
                pulled+=64;
                available=64;
            }
            --available;
            int x=bits&1;
            bits>>=1;
            return x;
        };
        int p=(1<<g)-1,next=0;
        u64 start=0;
        assert(digit()==1);
        while (start<limit.back()) {
            int a=0;
            while (digit()==0) ++a;
            assert(a<=2);
            auto [len,out]=transitions[3*p+a];
            u64 end=start+len;
            // Full groups enter exactly once, then count for every larger
            // cutoff. A cut through a group contributes a separate fringe.
            while (next<bands && end>limit[next]) {
                if (a==gap && start<limit[next])
                    partial[next]={u32(p),start,int(limit[next]-start)};
                ++next;
            }
            if (a==gap && next<bands) {
                Counts& c=raw[size_t(p)*D+(start%D)];
                if (c.earliest==~u32(0)) c.earliest=start/D;
                assert(c.hits[next]<255);
                ++c.hits[next];
            }
            p=out;
            start=end;
        }
        std::fprintf(stderr,"gap %d counted CPU %.3f\n",gap,double(std::clock())/CLOCKS_PER_SEC);
        std::vector<Aggregate> hist(D);
        for (int j=0;j<(1<<g);++j) {
            bool live=false;
            for (int i=0;i<D;++i) {
                auto& a=hist[i];
                a=Aggregate{};
                const Counts& c=raw[size_t(j)*D+i];
                if (c.earliest==~u32(0)) continue;
                live=true;
                a.first=u64(c.earliest)*D+i;
                u64 sum=0;
                for (int k=0;k<bands;++k) a.weight[k]=(sum+=c.hits[k]);
                assert(sum>0);
            }
            if (live) evaluate(j,gap,transitions[3*j+gap].length,hist);
        }
        for (int k=0;k<bands;++k) {
            auto [phase,pos,width]=partial[k];
            if (!width) continue;
            hist.assign(D,Aggregate{});
            hist[pos%D].weight[k]=1;
            hist[pos%D].first=pos;
            evaluate(phase,gap,width,hist);
        }
        std::fprintf(stderr,"gap %d processed CPU %.3f\n",gap,double(std::clock())/CLOCKS_PER_SEC);
    }
    void solve() {
        // W begins 22, so the first group has no intervening 1.
        evaluate((1<<g)-1,0,0,{},true);
        for (int i=0;i<3;++i) run(i);
        std::puts("word,N,h,sites,blocks,distinct,cap2,min_distinct,argmin,max_distinct,"
                  "below_half,site_histogram");
        for (int j=0;j<h;++j) for (int k=0;k<bands;++k) {
            layers[j].W[k].emit('W',first+k,j+1);
            layers[j].K[k].emit('K',first+k,j+1);
        }
    }
};
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    int N=std::stoi(argv[1]), G=std::stoi(argv[2]), H=std::stoi(argv[3]);
    if (H<1 || H>5 || G<H || G>17 || N<H+2 || N>25) return 2;
    Study test(N,G,H);
    test.solve();
    return std::fflush(stdout)?1:0;
}
