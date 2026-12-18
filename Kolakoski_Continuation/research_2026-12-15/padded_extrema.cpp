// Exact extrema for padded integrations. Exclude branches only
// by certified interval inequalities, independent of their colors.
#include "packed.hpp"
#include <cstdlib>
#include <string>
#include <vector>
#include <ctime>
#ifdef NDEBUG
#error Keep assertions on
#endif

using Word=std::vector<unsigned char>;

// For a word of length a, bound the next padded length b using
// 2(b-2)=3a+discrepancy. See smooth_bound.md and slope_summary.csv.
u64 bound(u64 a,int sign) {
    const u64 d=std::min((a+23971)/240,(a+25151710)/8192);
    if (sign==1) return (3*a+d)/2+2;
    return a+2+(a-std::min(a,d)+1)/2;
}
u64 greedy(u64 a,int sign) {
    return (3*a+(sign==1))/2+2;
}
u64 many(u64 a,int n,int sign,bool safe) {
    while(n-->0) a=safe ? bound(a,sign) : greedy(a,sign);
    return a;
}
// Keep equality as well. The threshold protects ties at every height.
u64 cutoff(u64 best,int n,int sign) {
    const u64 target=many(best,n,sign,false);
    u64 l=0,r=best*2+1;
    if (sign==-1) while (many(r,n,sign,true)<=target) r*=2;
    while (l<r) {
        u64 a=(l+r)/2,x=many(a,n,sign,true);
        if (sign==1 ? x>=target : x>target) r=a;
        else l=a+1;
    }
    assert(sign==1 ? l<=best : l>best);
    return sign==1 ? l : l-1;
}

struct Column {
    Packed table;
    std::vector<u32> guard{0};
    void grow() {
        std::vector<u32> v(1u<<table.h);
        for (u32 a=0;a<v.size();++a) {
            const auto item=table.get(a);
            const u64 j=item.length+guard[(item.next>>1)&(guard.size()-1)];
            assert(j<=UINT32_MAX);
            v[a]=u32(j);
        }
        guard.swap(v);
        table.grow();
    }
    u32 expand(const Word& word,u32 f) const {
        const u32 mask=guard.size()-1;
        assert(f<=mask);
        u64 total=guard[f^mask];
        u32 p=f<<1;
        for (unsigned a:word) {
            const auto z=table.get(p|a);
            total+=z.length;
            p=z.next;
        }
        total+=guard[(p>>1)&mask];
        assert(total<=UINT32_MAX);
        return u32(total);
    }
};

// The low bit gives either the starting letter or the orientation of
// a starting pair. The next 'direct' bits give successive run colors
// at the left letter of the current padded word.
Word start(u32 code,int direct,bool pair) {
    Word v{static_cast<unsigned char>(code&1)};
    if (pair) v.push_back(1-v[0]);
    for (int i=0;i<direct;++i) {
        unsigned char c=(code>>(i+1))&1;
        Word w(2*v.size()+2);
        size_t n=0;
        w[n++]=1-c;
        for (unsigned a:v) {
            w[n++]=c;
            if (a==1) w[n++]=c;
            c=1-c;
        }
        w[n++]=c;
        w.resize(n);
        v.swap(w);
    }
    return v;
}

struct Branch { u32 top,phase,n; };
void scan(int direct,int goal,int sign,bool pair) {
    Column col;
    std::vector<Word> words;
    std::vector<Branch> layer;
    std::puts("pair,sign,direct,goal,h,examined,best,ties,cutoff,kept,first_top,first_phase");
    for (u32 s=0;s<(1u<<(direct+1));++s) {
        words.push_back(start(s,direct,pair));
        layer.push_back({s,0,u32(words.back().size())});
    }
    for (int h=direct;h<=goal;++h) {
        assert(!layer.empty());
        u32 best=layer.front().n;
        for (const auto& a:layer) best=sign==1 ? std::max(best,a.n) : std::min(best,a.n);
        const u64 limit=cutoff(best,goal-h,sign);
        u64 hits=0,seen=layer.size(),first=UINT64_MAX;
        size_t end=0;
        for (auto a:layer) {
            if (a.n==best) {
                first=std::min<u64>(first,(u64(a.phase)<<(direct+1))|a.top);
                ++hits;
            }
            if (sign==1 ? a.n>=limit : a.n<=limit) layer[end++]=a;
        }
        layer.resize(end);
        assert(end>=hits && hits);
        u64 mult=h==direct ? 1 : 2;
        std::printf("%d,%d,%d,%d,%d,%llu,%u,%llu,%llu,%llu,%u,%u\n",
            int(pair),sign,direct,goal,h,(unsigned long long)(seen*mult),best,
            (unsigned long long)(hits*mult),(unsigned long long)limit,
            (unsigned long long)(end*mult),u32(first)&((1u<<(direct+1))-1),
            u32(first>>(direct+1)));
        std::fflush(stdout);
        std::fprintf(stderr,"h=%d first=%llu CPU %.3f s\n",h,(unsigned long long)first,
                     double(std::clock())/CLOCKS_PER_SEC);
        if (h==goal) break;
        col.grow();
        // The newest ordinary color affects only orientation, not
        // length. Branch over its two values one generation later.
        std::vector<Branch> next;
        next.reserve(end*mult);
        for (const auto& a:layer) for (u32 b=0;b<mult;++b) {
            const u32 f=a.phase+b*(col.guard.size()/2);
            next.push_back({a.top,f,col.expand(words[a.top],f)});
        }
        layer.swap(next);
    }
}

int main(int argc,char** argv) {
    if (argc!=5) return 2;
    int direct=std::atoi(argv[1]),goal=std::atoi(argv[2]);
    std::string mode=argv[3],kind=argv[4];
    if (direct<2 || direct>16 || goal<direct || goal-direct>29 || goal>44 ||
        (mode!="max" && mode!="min") || (kind!="single" && kind!="pair")) return 2;
    scan(direct,goal,mode=="max" ? 1 : -1,kind=="pair");
}
